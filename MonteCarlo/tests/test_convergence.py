"""Exercise both checks, including failed jobs and the retained ROOT draws."""
import argparse
import csv
from pathlib import Path
import tempfile

import arviz as az
import numpy as np
import uproot

from test_pt_integration import model_config, run


def layout(retained, cap):
    # BAT keeps every stride-th retained draw, aligned so the last one is included.
    stride = -(-retained // cap)
    kept = retained // stride
    return stride, kept, retained - kept*stride


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--analysis', required=True)
    parser.add_argument('--mpiexec', default='mpirun')
    parser.add_argument('--mpi-flags', default='')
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
        # A cap of 1000 thins both phases (stride 6), with 3 leading production draws skipped.
        # no_chain keeps WriteChain false: the checks run from their own buffer.
        for case, window, production, cap in [('pass', 12000, 10003, None), ('capped', 12000, 10003, 1000),
                                               ('no_chain', 12000, 10003, None),
                                               ('short_prod', 12000, 16, None), ('short_settling', 16, 10003, None)]:
            work = Path(tmp)/case
            work.mkdir()
            (work/'model.conf').write_text(model_config())
            extra = f'ConvergenceMaxDrawsPerChain {cap}\n' if cap else ''
            if case == 'short_prod':
                # BAT writes PT and transport diagnostics when production ends, before
                # HEPfit rejects the fit: a failed run must keep them for diagnosis.
                extra += 'ParallelTempering true\nPTTemperatures 1:2\nPTSwapInterval 5\n'
            conf = common if case == 'no_chain' else common.replace('WriteChain false', 'WriteChain true')
            (work/'mc.conf').write_text(conf + extra + f'ConvergenceWindow {window}\nIterations {production}\n')
            passed = case in ('pass', 'capped', 'no_chain')
            job = run(command, work, passed)
            status = rows(work/'check_warmup_status.csv')[0]
            tests = rows(work/'check_convergence.csv')
            stride, kept, _ = layout(window//2, cap or 10000)
            assert tests[0]['phase'] == 'settling' and int(tests[0]['draws_per_chain']) == kept
            assert int(tests[0]['stride']) == stride == (6 if cap else 1)
            assert status['settling_check_assessed'] == '1'
            if case == 'short_settling':
                assert len(tests) == 1 and status['stop_reason'] == 'settling_check_failed'
                assert status['posterior_convergence_assessed'] == '0'
                assert 'Run Metropolis MCMC for model' not in (work/'log.txt').read_text()
                continue
            assert status['settling_check_passed'] == '1' and tests[0]['passed'] == '1'
            assert status['posterior_convergence_assessed'] == '1'
            assert len(tests) == 2 and tests[1]['phase'] == 'production'
            stride, kept, offset = layout(production//2, cap or 10000)
            assert int(tests[1]['draws_per_chain']) == kept and int(tests[1]['stride']) == stride
            assert tests[1]['passed'] == status['posterior_convergence_passed'] == str(int(passed))
            result = (work/'MonteCarlo_results.txt').read_text()
            assert 'Posterior convergence (production): ' + ('passed' if passed else 'FAILED') in result
            if case == 'no_chain':
                with uproot.open(work/'check.root') as root:
                    assert 'StandardModel_mcmc' not in root or root['StandardModel_mcmc'].num_entries == 0
                continue
            with uproot.open(work/'check.root') as root:
                arr = root['StandardModel_mcmc'].arrays(['mtop', 'Chain', 'Phase'], library='np')
                assert np.all(arr['Phase'] == 1)
                x = np.stack([arr['mtop'][arr['Chain'] == c] for c in range(4)])
            # Thinning affects only the diagnostic buffer: the ROOT tree keeps every retained draw.
            assert x.shape == (4, production//2)
            if passed:
                diagnosed = x[:, offset + stride - 1::stride]
                assert diagnosed.shape == (4, kept)
                # BAT's tail ESS uses the 5% and 95% quantiles. Pass them explicitly:
                # ArviZ 1.x has no default.
                expected = [az.rhat(diagnosed), az.ess(diagnosed, method='bulk'),
                            az.ess(diagnosed, method='tail', prob=(0.05, 0.95))]
                actual = [float(tests[1][k]) for k in ('rhat', 'ess_bulk', 'ess_tail')]
                np.testing.assert_allclose(actual, expected, rtol=1e-8)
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
                assert not (work/'Observables/Statistics.txt').exists()
                # A failed fit is not a command-line mistake: no usage text.
                assert 'do not use this fit for inference' in job.stdout
                assert 'Allowed (positional) options' not in job.stdout
                assert all((work/f'check_{name}.csv').is_file()
                           for name in ('pt_swaps', 'pt_swaps_by_ladder', 'pt_roundtrips'))


if __name__ == '__main__':
    main()
