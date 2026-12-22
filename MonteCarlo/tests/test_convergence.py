"""Exercise both checks, including failed jobs and the retained ROOT draws."""
import argparse
import csv
from pathlib import Path
import tempfile

import arviz as az
import numpy as np
import uproot

from test_pt_integration import model_config, run


def settling_layout(retained, cap):
    # Only the discarded settling window can be subsampled after the MCMC lag.
    stride = -(-retained // cap)
    return stride, retained // stride


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--analysis', required=True)
    parser.add_argument('--mpiexec', default='mpirun')
    parser.add_argument('--mpi-flags', default='')
    parser.add_argument('--legacy-settling', action='store_true')
    args = parser.parse_args()
    command = [args.mpiexec, '-n', '3', *filter(None, args.mpi_flags.split(';')),
               str(Path(args.analysis).resolve()), 'model.conf', 'mc.conf', '--rootfile', 'check']
    common = '''NChains 4
PrerunMaxIter 1000
NIterationsUpdateMax 100
PreRunPolicy staged
SettlingSweeps 12101
MCMCLag 2
ConvergenceESSPerChain 100
MultivariateProposal false
Seed 35421
WriteChain false
FindModeWithMinuit false
CalculateNormalization false
PrintAllMarginalized false
PrintCorrelationMatrix false
PrintKnowledgeUpdatePlots false
PrintParameterPlot false
PrintTrianglePlot false
HistogramBufferSize 0
'''
    with tempfile.TemporaryDirectory(prefix='hepfit-rank-') as tmp:
        # All 5001 production draws must agree across the saved, in-memory and
        # temporary-file paths. The cap of 1000 gives settling a stride of six.
        reference = None
        for case, window, production, cap in [
                ('pass', 12000, 10003, None), ('capped', 12000, 10003, 1000),
                ('no_chain', 12000, 10003, None), ('capped_no_chain', 12000, 10003, 1000),
                ('above_default', 12000, 20003, None),
                ('short_prod', 12000, 16, None), ('short_no_chain', 12000, 16, None),
                ('short_settling', 16, 10003, None), ('short_settling_no_chain', 16, 10003, None)]:
            work = Path(tmp)/case
            work.mkdir()
            (work/'model.conf').write_text(model_config())
            extra = f'ConvergenceMaxDrawsPerChain {cap}\n' if cap else ''
            if case == 'short_prod':
                # BAT writes PT and transport diagnostics when production ends, before
                # HEPfit rejects the fit: a failed run must keep them for diagnosis.
                extra += 'ParallelTempering true\nPTTemperatures 1:2\nPTSwapInterval 5\n'
            no_chain = case.endswith('no_chain')
            # PT must retain cold chains even with WriteChain false.
            conf = common if no_chain or case == 'short_prod' else common.replace('WriteChain false', 'WriteChain true')
            (work/'mc.conf').write_text(conf + extra + f'ConvergenceWindow {window}\nIterations {production}\n')
            if case == 'short_settling':
                (work/'check.root').write_bytes(b'previous production output')
            passed = not case.startswith('short_')
            job = run(command, work, passed)
            status = rows(work/'check_warmup_status.csv')[0]
            tests = rows(work/'check_convergence.csv')
            stride, kept = settling_layout(window//2, cap or 10000)
            assert tests[0]['phase'] == 'settling' and int(tests[0]['draws_per_chain']) == kept
            assert int(tests[0]['stride']) == stride == (6 if cap else 1)
            assert status['settling_check_assessed'] == '1'
            if case.startswith('short_settling'):
                assert len(tests) == 1 and status['stop_reason'] == 'settling_check_failed'
                assert status['posterior_convergence_assessed'] == '0'
                assert 'Run Metropolis MCMC for model' not in (work/'log.txt').read_text()
                if no_chain:
                    assert not (work/'check.root').exists()
                else:
                    assert (work/'check.root').read_bytes() == b'previous production output'
                if args.legacy_settling:
                    assert 'cannot save failed settling draws' in job.stdout
                    continue
                with uproot.open(work/'check_failed_settling.root') as root:
                    assert root['fit_status'].member('fTitle') == 'settling_check_failed'
                    assert 'StandardModel_mcmc' not in root
                    arr = root['failed_settling'].arrays(library='np')
                    np.testing.assert_array_equal(arr['Iteration'], np.repeat(np.arange(12087, 12102, 2), 4))
                    np.testing.assert_array_equal(arr['Chain'], np.tile(np.arange(4), 8))
                    hist = root['mtop']
                    np.testing.assert_array_equal(hist.values(), np.histogram(arr['mtop'], hist.axis().edges())[0])
                    assert hist.values().sum() == 4*kept
                continue
            assert not (work/'check_failed_settling.root').exists()
            assert status['settling_check_passed'] == '1' and tests[0]['passed'] == '1'
            assert status['posterior_convergence_assessed'] == '1'
            assert len(tests) == 2 and tests[1]['phase'] == 'production'
            assert int(tests[1]['draws_per_chain']) == production//2
            assert int(tests[1]['lag']) == 2 and int(tests[1]['stride']) == 1
            assert tests[1]['passed'] == status['posterior_convergence_passed'] == str(int(passed))
            result = (work/'MonteCarlo_results.txt').read_text()
            assert 'Posterior convergence (production): ' + ('passed' if passed else 'FAILED') in result
            actual = [float(tests[1][k]) for k in ('rhat', 'ess_bulk', 'ess_tail')]
            if not passed:
                assert not (work/'Observables/Statistics.txt').exists()
                assert 'do not use this fit for inference' in job.stdout
                assert 'Allowed (positional) options' not in job.stdout
                assert 'failed_production/' in job.stdout
                with uproot.open(work/'check.root') as root:
                    assert root['fit_status'].member('fTitle') == 'production_check_failed'
                    for name in ('h1_StandardModel_parameter_mtop', 'MwPrediction', 'LogLikelihood'):
                        assert name not in root
                        assert root['failed_production'][name].values(flow=True).sum() == 4*(production//2)
            if no_chain:
                with uproot.open(work/'check.root') as root:
                    assert 'StandardModel_mcmc' not in root or root['StandardModel_mcmc'].num_entries == 0
                if passed:
                    np.testing.assert_allclose(actual, reference, rtol=1e-8)
                else:
                    assert 'Set WriteChain true' in job.stdout
                continue
            with uproot.open(work/'check.root') as root:
                arr = root['StandardModel_mcmc'].arrays(['mtop', 'Chain', 'Phase'], library='np')
                assert np.all(arr['Phase'] == 1)
                x = np.stack([arr['mtop'][arr['Chain'] == c] for c in range(4)])
            assert x.shape == (4, production//2)
            if passed:
                # Compare the complete retained ROOT chain, including the draws
                # the former fixed-stride production check would have skipped.
                expected = [az.rhat(x), az.ess(x, method='bulk'),
                            az.ess(x, method='tail', prob=(0.05, 0.95))]
                np.testing.assert_allclose(actual, expected, rtol=1e-8)
                if case == 'pass':
                    reference = expected
                elif case == 'capped':
                    np.testing.assert_allclose(actual, reference, rtol=1e-8)
            if case == 'pass':
                # The previous verdict belongs to the previous ROOT tree. A bad
                # restart must preserve both, and an unchecked replacement must
                # not inherit that verdict.
                prior = {p: p.read_bytes() for p in (work/'check.root', work/'check_convergence.csv')}
                with (work/'mc.conf').open('a') as f:
                    f.write('LoadProposal missing.txt\nResumeProposalAdaptation true\n')
                rejected = run(command, work, False)
                assert 'Cannot load proposal' in rejected.stdout
                assert all(p.read_bytes() == data for p, data in prior.items())
                unchecked = common.replace('ConvergenceESSPerChain 100\n', '').replace(
                    'PreRunPolicy staged\nSettlingSweeps 12101\n', 'PreRunPolicy legacy\n')
                (work/'mc.conf').write_text(unchecked + 'Iterations 1000\n')
                run(command, work)
                assert not (work/'check_convergence.csv').exists()
                summary = (work/'MonteCarlo_results.txt').read_text()
                assert 'Posterior convergence (production): not assessed' in summary
                assert 'Convergence reached:' not in summary
            elif not passed:
                assert 'ROOT chain is kept for diagnosis' in job.stdout
                assert all((work/f'check_{name}.csv').is_file()
                           for name in ('pt_swaps', 'pt_swaps_by_ladder', 'pt_roundtrips'))


if __name__ == '__main__':
    main()
