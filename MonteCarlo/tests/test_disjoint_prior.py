#!/usr/bin/env python3
"""Sample a HEPfit parameter with two separated flat intervals in one MPI fit."""
import argparse
import csv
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
    parser.add_argument('--expect-interval-jumps', action='store_true')
    parser.add_argument('--expect-gap-fill', action='store_true')
    parser.add_argument('--expect-proposal-transforms', action='store_true')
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

        if args.expect_interval_jumps:
            check_interval_jumps(analysis, command, work, settings)
        if args.expect_gap_fill:
            check_gap_fill(analysis, command, work, settings)
        if args.expect_proposal_transforms:
            check_proposal_transforms(analysis, command, work, settings)

        (work / 'model.conf').write_text(model_config())
        result = run(command, work)
        assert warning not in result.stdout, result.stdout


def jump_rows(path):
    with open(path, newline='') as handle:
        return [row for row in csv.DictReader(handle) if row['parameter'] == 'mtop']


def check_interval_jumps(analysis, command, work, settings):
    """IntervalJump moves mtop between equal-width intervals, with and without PT."""
    previous = (work / 'mc.conf').read_text()  # restored for the caller's next run
    (work / 'model.conf').write_text(model_config(mtop_prior='flat_intervals 161 163 165 167'))
    jumps = 'IntervalJump true\nIntervalJumpProbability 0.5\nIntervalJumpMap translate\n'
    pt = 'ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n'
    # One statistics file per ROOT prefix, with and without PT: <prefix>_pt_interval_jumps.csv.
    name = 'MCout_pt_interval_jumps.csv'
    quiet = pt + 'PTDiagnostics false\n'  # PT without diagnostics: BAT does not clear the file

    def jump_files():
        return {path.name for path in work.glob('MCout*interval_jumps.csv')}

    for tempered, slots in ((True, 3), (False, 1)):
        (work / 'mc.conf').write_text((pt if tempered else '') + jumps + settings)
        run(command, work)
        assert jump_files() == {name}, list(work.iterdir())
        rows = jump_rows(work / name)
        production = [row for row in rows if row['phase'] == 'production']
        assert sorted(int(row['temperature_index']) for row in production) == list(range(slots)), rows
        assert {row['phase'] for row in rows} == {'prerun', 'production'}, rows
        for row in production:
            assert int(row['attempts']) > 100 and int(row['invalid_proposals']) == 0, row
        assert int(production[0]['accepted']) > 0, production[0]
        with uproot.open(work / 'MCout.root') as output:
            mass = output['StandardModel_mcmc'].arrays(library='np')['mtop']
        assert np.all(((mass >= 161) & (mass <= 163)) | ((mass >= 165) & (mass <= 167))), mass
        assert np.any(mass < 164) and np.any(mass > 164), 'Both intervals should be visited'

    for tempered in (True, False):
        mode = quiet if tempered else ''
        (work / 'mc.conf').write_text(mode + jumps + settings)
        run(command, work)
        kept = {path: path.read_bytes() for path in (work / 'MCout.root', work / name)}
        # A rerun rejected late in the configuration leaves the previous fit untouched.
        (work / 'mc.conf').write_text(mode + settings + 'MinimumEfficiency 0.6\nMaximumEfficiency 0.5\n')
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert 'MaximumEfficiency (default 0.5) must be greater' in result.stdout, result.stdout
        assert all(path.exists() and path.read_bytes() == data for path, data in kept.items()), \
            'a rejected run changed or removed the previous fit'
        # A successful rerun without jumps removes the previous run's statistics.
        (work / 'mc.conf').write_text(mode + settings)
        run(command, work)
        assert not jump_files(), list(work.iterdir())

    # Job tags: an ordinary run tagged _pt (MCout_pt.root) and an untagged PT run (MCout.root)
    # keep separate statistics, in both orders, whatever the second run does.
    tagged = [*command, '--job_tag', '_pt']
    tagged_name = 'MCout_pt_pt_interval_jumps.csv'
    (work / 'mc.conf').write_text(jumps + settings)
    run(tagged, work)
    assert jump_files() == {tagged_name}, list(work.iterdir())
    kept = (work / tagged_name).read_bytes()
    for second in (settings, pt + settings, pt + jumps + settings):  # BAT clears its own file in the second
        (work / 'mc.conf').write_text(second)
        run(command, work)
        assert (work / tagged_name).read_bytes() == kept, 'an untagged run changed the statistics of MCout_pt.root'
    assert jump_files() == {tagged_name, name}, list(work.iterdir())
    kept = (work / name).read_bytes()
    for second in (settings, jumps + settings):
        (work / 'mc.conf').write_text(second)
        run(tagged, work)
        assert (work / name).read_bytes() == kept, 'a run tagged _pt changed the statistics of MCout.root'

    # The optimizer-only modes never sample, so they reject a jump request.
    for mode in ('RunMinuitOnly true\n', 'ComputeHessianOnly true\n'):
        (work / 'mc.conf').write_text(jumps + mode + settings)
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert 'IntervalJump cannot be combined with RunMinuitOnly or ComputeHessianOnly' in result.stdout, result.stdout

    # Unequal widths are rejected when the run is configured, and nothing runs.
    (work / 'model.conf').write_text(model_config(mtop_prior='flat_intervals 161 163.5 165 167'))
    (work / 'mc.conf').write_text(jumps + settings)
    result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
    assert 'IntervalJump: Interval jumps need intervals of equal width' in result.stdout, result.stdout
    (work / 'mc.conf').write_text('IntervalJumpMaxBlock 2\n' + settings)
    result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
    assert 'require IntervalJump true' in result.stdout, result.stdout
    (work / 'mc.conf').write_text(previous)


def check_gap_fill(analysis, command, work, settings):
    """PTGapFillWeights lets hot replicas sample inside the mtop gap; the cold chains never do."""
    previous = (work / 'mc.conf').read_text()  # restored for the caller's next run
    model = model_config(mtop_prior='flat_intervals 161 163.5 165 167')  # unequal widths are fine
    (work / 'model.conf').write_text(model)
    pt = 'ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n'
    fill = 'PTGapFillWeights 0:0.5:1\nPTGapFillParameters mtop\n'
    name = work / 'MCout_pt_gap_fill.csv'  # one name per ROOT prefix, with or without PT diagnostics
    for diagnostics in ('', 'PTDiagnostics false\n'):
        (work / 'mc.conf').write_text(pt + diagnostics + fill + settings)
        run(command, work)  # three ranks: the workers evaluate gap points (code 6)
        with open(name, newline='') as handle:
            rows = list(csv.DictReader(handle))
        assert {row['phase'] for row in rows} == {'prerun', 'production'}, rows
        production = {int(row['temperature_index']): row for row in rows if row['phase'] == 'production'}
        assert sorted(production) == [0, 1, 2], rows
        assert [float(production[t]['weight']) for t in range(3)] == [0., 0.5, 1.], rows
        assert int(production[0]['sweeps_in_gap']) == 0, production[0]
        # Nearly flat in mtop at T = 4, so about a quarter of the hot sweeps lie in the gap.
        assert float(production[2]['fraction_in_gap']) > 0.05, production[2]
        with uproot.open(work / 'MCout.root') as output:
            samples = output['StandardModel_mcmc'].arrays(library='np')
        check_samples(samples['mtop'])  # cold chains: inside the intervals, both visited
        np.testing.assert_allclose(samples['LogPrior'], -np.log(4.5))

    # A successful rerun without gap filling removes the previous run's statistics. HEPfit
    # does that itself: test it without PT diagnostics, whose prefix makes BAT clear the
    # file too, and without PT (a stale file stands in for the statistics there).
    for rerun in (pt + 'PTDiagnostics false\n', ''):
        if not name.exists():
            name.write_text('stale\n')
        (work / 'mc.conf').write_text(rerun + settings)
        run(command, work)
        assert not name.exists(), (rerun, list(work.iterdir()))

    for mc, message in ((fill + settings, 'PTGapFillWeights requires ParallelTempering true'),
                        (pt + 'PTGapFillWeights 0:1\n' + settings,
                         'PTGapFillWeights needs one weight per PTTemperatures entry'),
                        (pt + 'PTGapFillWeights 0:0.5:1\nPTGapFillParameters top\n' + settings,
                         "PTGapFill: Gap filling: no parameter named 'top'")):
        (work / 'mc.conf').write_text(mc)
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert message in result.stdout, result.stdout
    (work / 'model.conf').write_text(model_config())  # mtop Gaussian: nothing to fill
    (work / 'mc.conf').write_text(pt + fill + settings)
    result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
    assert "PTGapFill: Gap filling: parameter 'mtop' is not a parameter with a disjoint flat prior" in result.stdout, \
        result.stdout
    (work / 'model.conf').write_text(model)
    (work / 'mc.conf').write_text(previous)


def check_proposal_transforms(analysis, command, work, settings):
    """ProposalTransform reaches BAT: the moves of mtop step in logit or log mtop."""
    previous = (work / 'mc.conf').read_text()  # restored for the caller's next run
    model = model_config(mtop_prior='0 2.0')  # flat on [161, 165]
    (work / 'model.conf').write_text(model)
    pt = 'ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n'
    for option, kind in ((pt + 'MultivariateProposal true\n', 'logit'), ('MultivariateProposal false\n', 'log')):
        (work / 'mc.conf').write_text(option + f'ProposalTransform {kind} mtop\nSaveProposal tuned.txt\n' + settings)
        result = run(command, work)
        assert f'Proposals of mtop step in {kind}(mtop).' in result.stdout, result.stdout
        # The cache records the transform of mtop, the first parameter BAT varies.
        cache = (work / 'tuned.txt').read_text()
        assert cache.startswith('BAT_MPI_PROPOSAL 5\n') and f'\nTRANSFORMS 1 0 {kind}\n' in cache, cache[:300]
        with uproot.open(work / 'MCout.root') as output:
            samples = output['StandardModel_mcmc'].arrays(library='np')
        mass = samples['mtop']
        assert len(mass) == 2 * 400 and np.all((mass > 161) & (mass < 165)), mass
        assert np.ptp(mass) > 2., 'the chains do not move across the range'
        # A rejected cache must leave the previous chain and any diagnostics intact.
        gap = work / 'MCout_pt_gap_fill.csv'
        jumps = work / 'MCout_pt_interval_jumps.csv'
        gap.write_bytes(b'previous gap statistics\n')
        jumps.write_bytes(b'previous jump statistics\n')
        kept = {path: path.read_bytes() for path in (work / 'MCout.root', gap, jumps)}
        (work / 'mc.conf').write_text(option + 'LoadProposal tuned.txt\n' + settings)
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert f"parameter 'mtop' was proposed in the {kind} coordinate, this run proposes it in the linear one" in \
            result.stdout, result.stdout
        for path, data in kept.items():
            assert path.exists() and path.read_bytes() == data, f'a rejected cache changed or removed {path.name}'

    for mode in ('RunMinuitOnly', 'ComputeHessianOnly'):
        (work / 'mc.conf').write_text(f'ProposalTransform logit mtop\n{mode} true\n' + settings)
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert 'ProposalTransform cannot be combined with RunMinuitOnly or ComputeHessianOnly' in \
            result.stdout, result.stdout

    # Every point in this narrow prior rounds to the lower bound at six significant
    # digits. A logit restart needs the saved mode strictly inside the interval.
    narrow = model.replace('ModelParameter mtop 163.0 0 2.0', 'ModelParameter mtop 163.0001 0 0.0001')
    (work / 'model.conf').write_text(narrow)
    factorized = ('ProposalTransform logit mtop\nMultivariateProposal false\n'
                  + settings.replace('NChains 2', 'NChains 1'))
    (work / 'mc.conf').write_text(factorized + 'WritePreRunData true\n')
    run([analysis, 'model.conf', 'mc.conf'], work)
    parameter, start, scale = (work / 'PreRun.txt').read_text().split()
    assert parameter == 'mtop' and 163 < float(start) < 163.0002 and float(scale) > 0, (parameter, start, scale)
    (work / 'mc.conf').write_text(factorized + 'ReadPreRunData PreRun.txt\n')
    run([analysis, 'model.conf', 'mc.conf'], work)

    # Check that a two-chain restart really uses the file, even when the value
    # is invalid. Falling back to the configured centre would silently succeed.
    saved = (work / 'MCout.root').read_bytes()
    (work / 'PreRun.txt').write_text(f'mtop 163 {scale}\n')
    (work / 'mc.conf').write_text('ProposalTransform logit mtop\nReadPreRunData PreRun.txt\n' + settings)
    result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
    assert 'on a bound of its logit proposal coordinate' in result.stdout, result.stdout
    assert (work / 'MCout.root').read_bytes() == saved

    # A joint move has one scale even when several parameters vary. Keep both
    # rows in the legacy format and broadcast their positions to both chains.
    (work / 'model.conf').write_text(model.replace('ModelParameter mHl 125.09 0 0',
                                                 'ModelParameter mHl 125.09 0 2'))
    joint = 'MultivariateProposal true\nProposalTransform logit mtop mHl\n' + settings
    (work / 'mc.conf').write_text(joint + 'WritePreRunData true\n')
    run(command, work)
    rows = [line.split() for line in (work / 'PreRun.txt').read_text().splitlines()]
    assert {row[0] for row in rows} == {'mtop', 'mHl'} and rows[0][2] == rows[1][2], rows
    (work / 'mc.conf').write_text(joint + 'ReadPreRunData PreRun.txt\n')
    run(command, work)

    # The input trees installed by --loadRun must not replace the new run's trees.
    (work / 'mc.conf').write_text(joint)
    saved = (work / 'MCout.root').read_bytes()
    run([*command, '--loadRun', '--inFile', 'MCout', '--rootfile', 'restarted'], work)
    assert (work / 'MCout.root').read_bytes() == saved
    with uproot.open(work / 'restarted.root') as output:
        assert output['StandardModel_mcmc'].num_entries == 2 * 400

    for mc, message, model_text in (
            ('ProposalTransform logit nosuch\n', 'ProposalTransform: nosuch is not a varied model parameter.', model),
            ('ProposalTransform sqrt mtop\n', 'ProposalTransform must be followed by log or logit', model),
            ('ProposalTransform logit mtop mtop\n', 'ProposalTransform lists parameter mtop twice.', model),
            ('ProposalTransform log delMw\n', 'ProposalTransform: log needs a lower limit >= 0, and delMw',
             model.replace('ModelParameter delMw 0 0 0', 'ModelParameter delMw 0 0 0.01')),
            ('ProposalTransform logit mtop\n', 'ProposalTransform: mtop has a flat_intervals prior',
             model_config(mtop_prior='flat_intervals 161 163.5 165 167'))):
        (work / 'model.conf').write_text(model_text)
        (work / 'mc.conf').write_text(mc + settings)
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert message in result.stdout, (message, result.stdout)
    (work / 'model.conf').write_text(model)
    (work / 'mc.conf').write_text(previous)


if __name__ == '__main__':
    main()
