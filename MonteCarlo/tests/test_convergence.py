"""Exercise both checks, including failed jobs and the retained ROOT draws."""
import argparse
import csv
from pathlib import Path
import tempfile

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
        for case, window, production in [('pass', 12000, 10003), ('short_prod', 12000, 16),
                                          ('short_settling', 16, 10003)]:
            work = Path(tmp)/case
            work.mkdir()
            (work/'model.conf').write_text(model_config())
            (work/'mc.conf').write_text(common + f'ConvergenceWindow {window}\nIterations {production}\n')
            run(command, work, case == 'pass')
            status = rows(work/'check_warmup_status.csv')[0]
            tests = rows(work/'check_convergence.csv')
            assert tests[0]['phase'] == 'settling' and int(tests[0]['draws_per_chain']) == window//2
            assert status['settling_check_assessed'] == '1'
            if case == 'short_settling':
                assert len(tests) == 1 and status['stop_reason'] == 'settling_check_failed'
                assert status['posterior_convergence_assessed'] == '0'
                assert 'Run Metropolis MCMC for model' not in (work/'log.txt').read_text()
                continue
            assert status['settling_check_passed'] == '1' and tests[0]['passed'] == '1'
            assert status['posterior_convergence_assessed'] == '1'
            assert len(tests) == 2 and tests[1]['phase'] == 'production'
            assert int(tests[1]['draws_per_chain']) == production//2
            assert tests[1]['passed'] == status['posterior_convergence_passed'] == str(int(case == 'pass'))
            result = (work/'MonteCarlo_results.txt').read_text()
            assert 'Posterior convergence (production): ' + ('passed' if case == 'pass' else 'FAILED') in result
            with uproot.open(work/'check.root') as root:
                arr = root['StandardModel_mcmc'].arrays(['mtop', 'Chain', 'Phase'], library='np')
                assert np.all(arr['Phase'] == 1)
                x = np.stack([arr['mtop'][arr['Chain'] == c] for c in range(4)])
            assert x.shape == (4, production//2)
            if case == 'pass':
                expected = [az.rhat(x), az.ess(x, method='bulk'), az.ess(x, method='tail')]
                actual = [float(tests[1][k]) for k in ('rhat', 'ess_bulk', 'ess_tail')]
                np.testing.assert_allclose(actual, expected, rtol=1e-8)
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
            else:
                assert not (work/'Observables/Statistics.txt').exists()


if __name__ == '__main__':
    main()
