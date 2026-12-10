#!/usr/bin/env python3
"""Sample a HEPfit parameter with two separated flat intervals in one MPI fit."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
import uproot

from test_pt_integration import model_config, run


def check_samples(mass):
    left = (mass >= 161) & (mass <= 163.5)
    right = (mass >= 165) & (mass <= 167)
    assert np.all(left | right), mass[~(left | right)]
    assert np.any(left) and np.any(right), 'Both intervals should be visited'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--analysis', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--mpi-flags', default='')
    args = parser.parse_args()
    analysis = str(Path(args.analysis).resolve())
    flags = [flag for flag in args.mpi_flags.split(';') if flag]

    with tempfile.TemporaryDirectory(prefix='hepfit-disjoint-') as directory:
        work = Path(directory)
        # mtop is the only varied parameter. The envelope midpoint lies in the gap.
        (work / 'model.conf').write_text(model_config(mtop_prior='flat_intervals 161 163.5 165 167'))
        settings = '''NChains 2
PrerunMaxIter 100
NIterationsUpdateMax 50
Iterations 400
Seed 9876
MCMCInitialPosition Center
WriteChain true
FindModeWithMinuit false
CalculateNormalization false
PrintAllMarginalized false
PrintCorrelationMatrix false
PrintKnowledgeUpdatePlots false
PrintParameterPlot false
PrintTrianglePlot false
'''
        (work / 'mc.conf').write_text('ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n' + settings)
        command = [args.mpiexec, '-n', '3', *flags, analysis, 'model.conf', 'mc.conf']
        # Only an older bat_MPI, which cannot step across the gaps, prints this.
        warning = 'cannot step across the gaps'
        result = run(command, work)
        assert warning not in result.stdout, result.stdout
        with uproot.open(work / 'MCout.root') as output:
            samples = output['StandardModel_mcmc'].arrays(library='np')
        assert set(samples['Phase']) == {1}
        np.testing.assert_allclose(samples['LogPrior'], -np.log(4.5))
        for chain in range(2):
            mass = samples['mtop'][samples['Chain'] == chain]
            assert len(mass) == 400
            check_samples(mass)

        result = run([analysis, 'model.conf', '--noMC', '--it=50', '--output_folder', 'events'], work)
        assert warning not in result.stdout, result.stdout
        events = np.loadtxt(work / 'GeneratedEvents/events/Parameters/mtop.txt')
        assert len(events) == 51 and events[0] == 163
        check_samples(events[1:])

        model = work / 'model.conf'
        model.write_text(model.read_text().replace('ModelParameter mHl 125.09 0 0',
            'ModelParameter mHl 125.09 flat_intervals 124 126 127 128'))
        # Without parallel tempering, proposals in the gap-free coordinate still
        # carry every chain across both gaps, and nothing warns.
        for option in ('ParallelTempering false\n', ''):
            (work / 'mc.conf').write_text(option + settings)
            result = run(command, work)
            assert warning not in result.stdout, result.stdout
            assert warning not in (work / 'log.txt').read_text()
            with uproot.open(work / 'MCout.root') as output:
                samples = output['StandardModel_mcmc'].arrays(library='np')
            for chain in range(2):
                check_samples(samples['mtop'][samples['Chain'] == chain])
                higgs = samples['mHl'][samples['Chain'] == chain]
                assert np.any((higgs >= 124) & (higgs <= 126)) and np.any((higgs >= 127) & (higgs <= 128)), \
                    'Both mHl intervals should be visited without parallel tempering'

        # Every chain starts from the configured central values (mtop 163, mHl 125.09).
        (work / 'mc.conf').write_text('ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n'
                                      + settings.replace('MCMCInitialPosition Center',
                                                         'MCMCInitialPosition CentralValues'))
        result = run(command, work)
        assert 'start from the configured central values' in result.stdout, result.stdout
        with uproot.open(work / 'MCout.root') as output:
            samples = output['StandardModel_mcmc'].arrays(library='np')
        check_samples(samples['mtop'])
        higgs = samples['mHl']
        assert np.all(((higgs >= 124) & (higgs <= 126)) | ((higgs >= 127) & (higgs <= 128))), higgs

        # The cold chains visit both mtop intervals, so the Laplace normalization is skipped.
        # 'true' is the older spelling of 'LME'.
        for method in ('LME', 'true'):
            (work / 'mc.conf').write_text('ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n'
                                          + settings.replace('CalculateNormalization false',
                                                             'CalculateNormalization ' + method))
            run(command, work)
            statistics = ''.join(path.read_text() for path in work.rglob('Statistics*.txt'))
            assert '(LME) not computed' in statistics, (method, statistics)

        # An unknown method is rejected when the configuration is read.
        (work / 'mc.conf').write_text(settings.replace('CalculateNormalization false',
                                                       'CalculateNormalization Laplace'))
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert "can only be 'false', 'LME', 'MC'" in result.stdout, result.stdout

        # Minuit alone stays in the interval of the central value and says so.
        (work / 'mc.conf').write_text(settings + 'RunMinuitOnly true\n')
        run(command, work)
        log = (work / 'MinuitMinimizationResults.txt').read_text()
        assert 'cannot cross the gaps of disjoint flat priors' in log, log

        (work / 'model.conf').write_text(model_config())
        result = run(command, work)
        assert warning not in result.stdout, result.stdout


if __name__ == '__main__':
    main()
