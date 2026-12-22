"""Run a real HEPfit likelihood across a production checkpoint under MPI."""
import argparse
import csv
from pathlib import Path
import tempfile
import sys

import arviz as az
import numpy as np
import uproot

from test_pt_integration import model_config, run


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
ConvergenceWindow 12000
ConvergenceTarget mtop
ConvergenceIntervalTolerance 0.30
ConvergenceScaleTolerance 0.05
NBinsHistogram1D 20
MCMCLag 2
MultivariateProposal false
Seed 35421
WriteChain true
FindModeWithMinuit false
CalculateNormalization false
PrintAllMarginalized false
PrintCorrelationMatrix false
PrintKnowledgeUpdatePlots false
PrintParameterPlot false
PrintTrianglePlot false
HistogramBufferSize 4096
'''
    extension = 'Iterations 401\nConvergenceCheckInterval 10000\nConvergenceMaxIterations 10003\n'
    baseline = 'Iterations 10003\n'
    with tempfile.TemporaryDirectory(prefix='hepfit-target-') as tmp:
        reference = None
        for case in ('baseline', 'extension', 'no_chain', 'advisory', 'exhausted',
                     'clip', 'empty_axis', 'typo', 'no_smeft'):
            work = Path(tmp)/case
            work.mkdir()
            axis = {'clip': '162.8 163.2', 'empty_axis': '1 2'}.get(case, '1 -1')
            (work/'model.conf').write_text(model_config() + f'Observable mtop mtop mtop {axis} noMCMC noweight\n')
            config = common + (extension if case in ('extension', 'no_chain', 'exhausted') else baseline)
            if case in ('exhausted', 'advisory'):
                config += 'ConvergenceESSPerChain 100000\n'
            else:
                config += 'ConvergenceESSPerChain 500\n'
            if case == 'advisory':
                config = config.replace('ConvergenceScaleTolerance 0.05\n', '')
                config += 'ConvergenceESSPolicy advisory\n'
            if case == 'no_chain':
                config = config.replace('WriteChain true', 'WriteChain false')
                config += 'ConvergenceMaxDrawsPerChain 1000\n'
            if case in ('typo', 'no_smeft'):
                config = config.replace('Target mtop', 'Target ' + ('misspelled' if case == 'typo' else 'SMEFT'))
            (work/'mc.conf').write_text(config)
            passed = case not in ('exhausted', 'clip', 'empty_axis', 'typo', 'no_smeft')
            job = run(command, work, passed)
            if case in ('typo', 'no_smeft'):
                assert 'ConvergenceTarget' in job.stdout and not (work/'check.root').exists()
                continue
            status, = rows(work/'check_warmup_status.csv')
            settling, production = rows(work/'check_convergence.csv')
            assert settling['phase'] == 'settling' and settling['target'] == '1'
            assert None not in settling and None not in production
            assert None not in settling.values() and None not in production.values()
            assert production['partitions'] == production['failed_partitions'] == '0'
            assert production['nuisance_confirmation'] == 'none'
            if case == 'advisory':
                assert float(production['scale_gap']) == 0.
            if case == 'extension':
                log = (work/'log.txt').read_text()
                assert 'Check 1 took' in log and 'Check 2 took' in log
            assert not (work/'check_failed_settling.root').exists()
            if not passed:
                assert status['production_accepted'] == '0'
                with uproot.open(work/'check.root') as root:
                    assert 'mtop' not in root and 'Mw' not in root
                    assert root['fit_status'].member('fTitle') == 'production_check_failed'
                    diagnostic = root['failed_production']
                    assert diagnostic['production_decision'].member('fTitle') == status['production_decision']
                    hist = diagnostic['mtop']
                    assert hist.values(flow=True).sum() == root['StandardModel_mcmc'].num_entries
                    if case == 'exhausted':
                        np.testing.assert_array_equal(hist.axis().edges(), original_edges)
                        np.testing.assert_array_equal(hist.values(flow=True), counts)
                    if case == 'empty_axis':
                        assert hist.values().sum() == 0  # all draws in overflow
            if case in ('clip', 'empty_axis'):
                assert production['clipped'] == '1' and status['production_decision'] == 'review_range'
                assert not (work/'Observables/Statistics.txt').exists()
                continue
            assert production['target'] == production['stable'] == '1'
            assert production['phase'] == 'production' and production['draws_per_chain'] == '5001'
            assert status['targeted'] == status['posterior_convergence_assessed'] == '1'
            assert status['production_sweeps'] == '10003'
            assert status['production_checks'] == ('2' if extension in config else '1')
            assert (status['production_accepted'] == '1') == passed
            assert status['posterior_convergence_passed'] == ('0' if case in ('exhausted', 'advisory') else '1')
            decision = dict(exhausted='limit_reached', advisory='accepted_with_warnings').get(case, 'accepted')
            assert status['production_decision'] == production['decision'] == decision
            assert (work/'Observables/Statistics.txt').exists() == passed
            actual = [float(production[k]) for k in ('rhat','ess_bulk','ess_tail')]
            if passed:
                # Automatic ROOT limits come from a buffer larger than the first
                # checkpoint. Looking at it must leave the final histogram intact.
                with uproot.open(work/'check.root') as root:
                    assert 'fit_status' not in root and 'failed_production' not in root
                    hist = root['mtop']
                    edges = hist.axis().edges()
                    assert len(edges) == int(production['axis_bins']) + 1
                    np.testing.assert_allclose(edges[[0, -1]], [float(production['axis_min']),
                                                               float(production['axis_max'])])
                    if case == 'baseline':
                        original_edges, counts = edges, hist.values(flow=True)
                    np.testing.assert_array_equal(edges, original_edges)
                    np.testing.assert_array_equal(hist.values(flow=True), counts)
            if case == 'no_chain':
                np.testing.assert_allclose(actual, expected, rtol=1e-8)
                continue
            with uproot.open(work/'check.root') as root:
                arr = root['StandardModel_mcmc'].arrays(['mtop', 'Chain', 'Phase', 'Iteration'], library='np')
                assert np.all(arr['Phase'] == 1)
                x = np.stack([arr['mtop'][arr['Chain'] == c] for c in range(4)])
                assert x.shape == (4, 5001)
                assert np.all(arr['Iteration'].reshape(-1,4) == np.arange(2,10004,2)[:,None])
            if reference is None:
                reference = x
                expected = [az.rhat(x), az.ess(x, method='bulk'), az.ess(x, method='tail', prob=(.05,.95))]
            np.testing.assert_array_equal(x, reference)
            np.testing.assert_allclose(actual, expected, rtol=1e-8)

        # The launcher must run each retry in a fresh directory. A deliberately
        # tiny settling window triggers retuning without using any production data.
        script = Path(__file__).resolve().parents[1]/'tools'/'run_target_fit.py'
        mc = Path(tmp)/'runner.conf'
        launch = [sys.executable, str(script), '--model', str(Path(tmp)/'baseline'/'model.conf'),
                  '--mc', str(mc), '--retunes', '1', '--retune-sweeps', '1200']
        for case in ('success', 'retune', 'production_retune', 'limit'):
            output = Path(tmp)/('wrapper-'+case)
            config = common + baseline
            if case == 'retune':
                config = config.replace('ConvergenceWindow 12000', 'ConvergenceWindow 16')
            if case == 'production_retune':
                config = config.replace('Iterations 10003', 'Iterations 16')
            if case != 'success':
                config += 'ConvergenceESSPerChain 100000\n'
            mc.write_text(config)
            launch_args = launch + ['--output', str(output), '--', *command[:-4]]
            run(launch_args, tmp, case == 'success')
            original = output/'attempt-00'
            retry = output/'attempt-01'
            status, = rows(original/'MCout_warmup_status.csv')
            assert (output/'accepted').exists() == (case == 'success')
            assert retry.exists() == (case in ('retune', 'production_retune'))
            if retry.exists():
                assert status['production_decision'] == 'retune'
                assert (original/'fit_proposal.txt').is_file()
                assert not (original/'Observables/Statistics.txt').exists()
                again, = rows(retry/'MCout_warmup_status.csv')
                assert again['proposal_loaded'] == '1' and again['adaptation_sweeps'] == '1200'
                assert (retry/'fit_proposal.txt').is_file()
                if case == 'retune' and not args.legacy_settling:
                    assert not (original/'MCout.root').exists()
                    with uproot.open(original/'MCout_failed_settling.root') as root:
                        assert root['failed_settling'].num_entries == 4*8
                if case == 'production_retune':
                    for directory in (original, retry):
                        with uproot.open(directory/'MCout.root') as root:
                            tree = root['StandardModel_mcmc']
                            assert tree.num_entries == 4*8
                            assert tree['Iteration'].array(library='np').max() == 16
                            # The run is shorter than ROOT's axis buffer.
                            assert root['failed_production/mtop'].values().sum() == 4*8
            if case == 'success':
                assert (output/'accepted'/'Observables/Statistics.txt').is_file()
                run(launch_args, tmp, False)  # refuses to overwrite an existing result

if __name__ == '__main__':
    main()
