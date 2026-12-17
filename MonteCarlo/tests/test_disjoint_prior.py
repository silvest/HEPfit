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
    parser.add_argument('--expect-mode-jumps', action='store_true')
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

        check_hessian_points(analysis, command, work, settings)
        if args.expect_interval_jumps:
            check_interval_jumps(analysis, command, work, settings)
        if args.expect_gap_fill:
            check_gap_fill(analysis, command, work, settings)
        if args.expect_mode_jumps:
            check_mode_jumps(analysis, command, work, settings)
        if args.expect_proposal_transforms:
            check_proposal_transforms(analysis, command, work, settings)

        (work / 'model.conf').write_text(model_config())
        result = run(command, work)
        assert warning not in result.stdout, result.stdout


def read_hessians(path):
    """Parse HessianPointsResults.txt: parameters (name, lower, upper, kind, intervals) and points."""
    lines = iter(path.read_text().splitlines())
    assert next(lines) == 'HEPFIT_HESSIANS 1'
    count = int(next(lines).split()[1])
    parameters = []
    for _ in range(count):
        line = next(lines)
        name, rest = line[1:].split('" ', 1)
        fields = rest.split()
        intervals = [float(v) for v in fields[4:]] if fields[2] == 'INTERVALS' else []
        if intervals:
            assert int(fields[3]) * 2 == len(intervals), line
        parameters.append((name, float(fields[0]), float(fields[1]), fields[2], intervals))
    header = next(lines).split()
    assert header[0] == 'POINTS'
    points = []
    for _ in range(int(header[1])):
        line = next(lines)
        assert line.startswith('POINT "'), line
        label, value = line[len('POINT "'):].rsplit('" ', 1)
        rows = [np.array([float(v) for v in next(lines).split()]) for _ in range(3)]
        status = [int(v) for v in next(lines).split()]
        hessian = np.array([[float(v) for v in next(lines).split()] for _ in range(count)])
        points.append(dict(label=label, logpost=float(value), x=rows[0], gradient=rows[1], step=rows[2],
                           status=status, hessian=hessian))
    assert next(lines) == 'END'
    return parameters, points


def check_hessian_points(analysis, command, work, settings):
    """HessianPoints computes the Hessian, gradient and log posterior at listed points."""
    previous_model, previous = (work / 'model.conf').read_text(), (work / 'mc.conf').read_text()
    model = model_config(mtop_prior='flat_intervals 161 163.5 165 167')
    model = model.replace('ModelParameter mHl 125.09 0 0', 'ModelParameter mHl 125.09 0.5 0')
    model = model.replace('ModelParameter AlsMz 0.1185 0 0', 'ModelParameter AlsMz 0.1185 0 0.002')
    assert 'mHl 125.09 0.5 0' in model and 'AlsMz 0.1185 0 0.002' in model, model
    (work / 'model.conf').write_text(model)
    # Columns in any order; b differs from a by 0.1 in mHl only.
    (work / 'points.csv').write_text('label,mHl,AlsMz,mtop\na,125.09,0.1185,162\nb,125.19,0.1185,162\n'
                                     'right,125.0,0.1180,166\n')
    hessian_settings = 'ComputeHessianOnly true\nHessianPoints points.csv\n' + settings
    (work / 'mc.conf').write_text(hessian_settings)
    run(command, work)
    parameters, points = read_hessians(work / 'HessianPointsResults.txt')
    kinds = {name: (kind, intervals) for name, _, _, kind, intervals in parameters}
    assert kinds == {'mtop': ('INTERVALS', [161, 163.5, 165, 167]), 'mHl': ('OTHER', []), 'AlsMz': ('FLAT', [])}, kinds
    names = [p[0] for p in parameters]
    assert [p['label'] for p in points] == ['a', 'b', 'right'], points
    expected = {'a': dict(mHl=125.09, AlsMz=0.1185, mtop=162), 'b': dict(mHl=125.19, AlsMz=0.1185, mtop=162),
                'right': dict(mHl=125.0, AlsMz=0.1180, mtop=166)}
    for point in points:
        np.testing.assert_allclose(point['x'], [expected[point['label']][n] for n in names])
        assert np.isfinite(point['logpost']) and np.all(np.isfinite(point['gradient'])), point
        assert np.all(np.isfinite(point['hessian'])) and np.allclose(point['hessian'], point['hessian'].T), point
        assert np.all(point['step'] > 0) and set(point['status']) <= {1, 2}, point
        # The step along mtop keeps the stencil inside the interval of the point.
        i = names.index('mtop')
        x = point['x'][i]
        low, high = (161, 163.5) if x < 164 else (165, 167)
        assert low <= x - 2 * point['step'][i] and x + 2 * point['step'][i] <= high, point
    # The log posterior at b agrees with the quadratic expansion around a, whose
    # Gaussian prior on mHl alone has curvature 1 / 0.5^2.
    a, b = points[0], points[1]
    dx = b['x'] - a['x']
    taylor = a['logpost'] + a['gradient'] @ dx - 0.5 * dx @ a['hessian'] @ dx
    assert abs(b['logpost'] - taylor) < 1e-4, (b['logpost'], taylor)
    j = names.index('mHl')
    assert a['hessian'][j, j] > 0.5 * 4., a['hessian']

    for csv_text, message in (('label,mHl,AlsMz,mtop\ngap,125.09,0.1185,164\n', 'inside a gap of its prior'),
                              ('label,mHl,mtop\na,125.09,162\n', 'no column for parameter AlsMz'),
                              ('label,mHl,AlsMz,mtop,top\na,125.09,0.1185,162,1\n', 'unknown or fixed parameter top'),
                              ('label,mHl,AlsMz,mtop\na,125.09,0.1185\n', 'has 3 fields, the header 4'),
                              ('label,mHl,AlsMz,mtop\na,125.09,0.1185,162\na,125.1,0.1185,162\n',
                               'point labels must be nonempty and distinct')):
        (work / 'points.csv').write_text(csv_text)
        result = run(command, work, expect_success=False)
        assert message in result.stdout, (message, result.stdout[-3000:])
    (work / 'mc.conf').write_text('HessianPoints points.csv\n' + settings)
    result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
    assert 'HessianPoints requires ComputeHessianOnly' in result.stdout, result.stdout
    (work / 'model.conf').write_text(previous_model)
    (work / 'mc.conf').write_text(previous)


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


def check_mode_jumps(analysis, command, work, settings):
    """ModeJumpLibrary moves chains between library modes in the two mtop intervals."""
    previous = (work / 'mc.conf').read_text()  # restored for the caller's next run
    model = model_config(mtop_prior='flat_intervals 161 163.5 165 167')
    (work / 'model.conf').write_text(model)
    # One parameter, two modes: the centers of the intervals, darts of half-width 0.9.
    (work / 'modes.txt').write_text('BAT_MODE_JUMPS 1\nPARAMETERS 1\n"mtop"\nRADIUS 1.8\nMODES 2\n'
                                    'MODE "left"\n162.25\n0.5\nMODE "right"\n166\n0.5\nEND\n')
    pt = 'ParallelTempering true\nPTTemperatures 1:2:4\nPTSwapInterval 5\n'
    jumps, occupancy = work / 'MCout_pt_mode_jumps.csv', work / 'MCout_pt_mode_occupancy.csv'
    for option in (pt, pt + 'PTDiagnostics false\n', ''):  # one name per ROOT prefix, with or without PT
        (work / 'mc.conf').write_text(option + 'ModeJumpLibrary modes.txt\nModeJumpProbability 0.3\n' + settings)
        result = run(command, work)
        assert 'Mode jumps: probability 0.3 per sweep and replica, 2 modes over 1 parameters' in \
            (work / 'log.txt').read_text(), option
        with open(jumps, newline='') as handle:
            rows = list(csv.DictReader(handle))
        assert {row['phase'] for row in rows} == {'prerun', 'production'}, rows
        cold = [row for row in rows if row['phase'] == 'production' and row['temperature_index'] == '0']
        assert sorted((row['from_label'], row['to_label']) for row in cold) == [('left', 'right'), ('right', 'left')], cold
        for row in cold:  # nearly flat in mtop: jumps both ways succeed
            assert int(row['attempts']) > 20 and int(row['accepted']) > 0, row
            assert int(row['invalid_proposals']) == 0 and int(row['nonfinite_evaluations']) == 0, row
        with open(occupancy, newline='') as handle:
            rows = [row for row in csv.DictReader(handle)
                    if row['phase'] == 'production' and row['temperature_index'] == '0']
        assert [row['label'] for row in rows] == ['left', 'right', 'none', 'several'], rows
        assert sum(int(row['replica_sweeps']) for row in rows) == 2 * 400, rows
        assert int(rows[3]['replica_sweeps']) == 0, rows
        with uproot.open(work / 'MCout.root') as output:
            samples = output['StandardModel_mcmc'].arrays(library='np')
        check_samples(samples['mtop'])

    # Nearest regions: the log says so, and jumps still go both ways.
    (work / 'mc.conf').write_text(pt + 'ModeJumpLibrary modes.txt\nModeJumpRegions nearest\n' + settings)
    run(command, work)
    assert 'dart radius 1.8, nearest regions' in (work / 'log.txt').read_text()
    with open(jumps, newline='') as handle:
        cold = [row for row in csv.DictReader(handle)
                if row['phase'] == 'production' and row['temperature_index'] == '0']
    assert all(int(row['accepted']) > 0 for row in cold), cold

    # A successful rerun without mode jumps removes the previous run's statistics.
    (work / 'mc.conf').write_text(settings)
    run(command, work)
    assert not jumps.exists() and not occupancy.exists(), list(work.iterdir())

    (work / 'bad.txt').write_text((work / 'modes.txt').read_text().replace('"mtop"', '"top"'))
    for mc, message in (('ModeJumpProbability 0.3\n' + settings,
                         'ModeJumpProbability and ModeJumpRegions require ModeJumpLibrary'),
                        ('ModeJumpLibrary modes.txt\nModeJumpRegions all\n' + settings,
                         'ModeJumpRegions must be exclusive or nearest'),
                        ('ModeJumpLibrary missing.txt\n' + settings,
                         'ModeJump: Cannot open mode-jump library: missing.txt'),
                        ('ModeJumpLibrary bad.txt\n' + settings, 'ModeJump: Mode jumps: unknown parameter top'),
                        ('ModeJumpLibrary modes.txt\nRunMinuitOnly true\n' + settings,
                         'ModeJumpLibrary cannot be combined with RunMinuitOnly')):
        (work / 'mc.conf').write_text(mc)
        result = run([analysis, 'model.conf', 'mc.conf'], work, expect_success=False)
        assert message in result.stdout, (message, result.stdout)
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
