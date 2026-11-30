#!/usr/bin/env python3
"""Round-trip HEPfit proposal caches through MonteCarlo.conf and real MPI fits."""
import argparse
import csv
import json
from pathlib import Path
import re
import shlex
import sys
import tempfile
from typing import NamedTuple

import numpy as np
import uproot

from test_pt_integration import model_config, run


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


class RValueHistory(NamedTuple):
    samples: int
    corrected: bool
    means: np.ndarray
    m2: np.ndarray


def read_proposal(path):
    """Read the cached kernel and cold-chain R-value moments independently of BAT."""
    tokens = iter(shlex.split(path.read_text()))
    assert next(tokens) == 'BAT_MPI_PROPOSAL'
    version = next(tokens)
    assert version in ('1', '2', '3', '4')
    n, dimension, chains, joint = [int(next(tokens)) for _ in range(4)]
    dof, updates = next(tokens), next(tokens)
    history = (0, 0)
    optimized = version == '2'
    if version in ('3', '4'):
        assert next(tokens) == 'ADAPTATION'
        history = (int(next(tokens)), int(next(tokens)))
        optimized = bool(int(next(tokens)))
    ladder = None
    if optimized:
        assert next(tokens) == 'PT_LADDER'
        ladders, count = int(next(tokens)), int(next(tokens))
        ladder = (ladders, tuple(next(tokens) for _ in range(count)))
    parameters = [tuple(next(tokens) for _ in range(5)) for _ in range(n)]
    replicas = []
    for _ in range(chains):
        temperature, size = next(tokens), int(next(tokens))
        scales = [next(tokens) for _ in range(size)]
        matrices = [next(tokens) for _ in range(2 * dimension * dimension)] if joint else []
        positions = [next(tokens) for _ in range(n)]
        assert len(positions) == n
        replicas.append((temperature, scales, matrices))
    moments = None
    if version == '4':
        assert next(tokens) == 'RVALUE_HISTORY'
        cold, samples, corrected = (int(next(tokens)) for _ in range(3))
        assert cold == sum(float(replica[0]) == 1. for replica in replicas)
        assert samples > 0 and corrected in (0, 1)
        values = np.empty((cold, n, 2))
        for slot in range(cold):
            assert next(tokens) == 'RVALUE_MOMENTS' and int(next(tokens)) == slot
            values[slot] = np.array([float(next(tokens)) for _ in range(2*n)]).reshape(n, 2)
        moments = RValueHistory(samples, bool(corrected), values[:, :, 0], values[:, :, 1])
    assert next(tokens) == 'END' and next(tokens, None) is None
    return (n, dimension, chains, joint, dof, updates, parameters, replicas, history, ladder), moments


def kernel(path):
    return read_proposal(path)[0]


def output_checks(work, prefix):
    with uproot.open(work / (prefix + '.root')) as root:
        trees = {key: root[f'StandardModel_{key}'].arrays(library='np')
                 for key in ('mcmc', 'Observables', 'Parameters')}
        for key, arrays in trees.items():
            assert len(arrays['Chain']) == 18, (prefix, key, len(arrays['Chain']))
            assert set(arrays['Phase']) == {1} and set(arrays['Chain']) == {0, 1}
            for metadata in ('Chain', 'Iteration', 'Replica'):
                np.testing.assert_array_equal(arrays[metadata], trees['mcmc'][metadata])
        np.testing.assert_allclose(trees['Parameters']['mtop'], trees['mcmc']['mtop'])
        np.testing.assert_allclose(trees['Observables']['LogLikelihood'], trees['mcmc']['LogLikelihood'])
        histograms = [root[k] for k in root.keys() if root[k].classname.startswith('TH1')
                      and any(n in k for n in ('Mw', 'LogLikelihood'))]
        assert len(histograms) >= 3 and all(h.member('fEntries') == 18 for h in histograms)


def check_rvalue_history(work, common, command):
    work.mkdir()
    # Two free parameters exercise covariance adaptation and per-parameter R values.
    (work / 'model.conf').write_text(model_config().replace('mHl 125.09 0 0', 'mHl 125.09 3.0 0'))
    settings = common.replace('NIterationsPreRunFactorized 3', 'NIterationsPreRunFactorized 0')
    settings += 'MultivariateProposal true\nPreRunPolicy staged\nSmoothAdaptation true\nSettlingSweeps 3\n'

    def fit(prefix, sweeps, options, success=True):
        (work / 'mc.conf').write_text(settings.replace('PrerunMaxIter 12', f'PrerunMaxIter {sweeps}') +
                                     f'SaveProposal {prefix}.txt\n' + options)
        return run([*command, '--rootfile', prefix], work, success).stdout

    fit('trained', 50, '')
    restart = 'LoadProposal trained.txt\nResumeProposalAdaptation true\n'
    default_log = fit('current', 20, restart)
    combined_log = fit('combined', 20, restart + 'ResumeRValueHistory true\n')
    trained_kernel, trained = read_proposal(work / 'trained.txt')
    current_kernel, current = read_proposal(work / 'current.txt')
    combined_kernel, combined = read_proposal(work / 'combined.txt')
    assert (trained.samples, current.samples, combined.samples) == (50, 20, 70)
    assert not (trained.corrected or current.corrected or combined.corrected)
    assert trained.means.shape == (2, 2)
    assert combined_kernel == current_kernel and combined_kernel != trained_kernel
    # The first four matrix entries are the learned 2x2 covariance.
    assert all(float(replica[2][1]) != 0. for replica in combined_kernel[7])
    acceptance = r'^Detail\s*:\s*(\d+)\s*:\s*([\d.]+) %\s*$'
    rates = re.findall(acceptance, default_log, re.MULTILINE)
    assert len(rates) == 2 and rates == re.findall(acceptance, combined_log, re.MULTILINE)
    with uproot.open(work / 'current.root') as current_file, uproot.open(work / 'combined.root') as combined_file:
        for field in ('Chain', 'Iteration', 'mtop', 'mHl', 'LogLikelihood'):
            np.testing.assert_array_equal(current_file['StandardModel_mcmc'][field].array(library='np'),
                                          combined_file['StandardModel_mcmc'][field].array(library='np'))

    delta = current.means - trained.means
    expected_mean = trained.means + delta * current.samples / combined.samples
    expected_m2 = trained.m2 + current.m2 + delta**2 * trained.samples * current.samples / combined.samples
    np.testing.assert_allclose(combined.means, expected_mean, rtol=1.e-13)
    np.testing.assert_allclose(combined.m2, expected_m2, rtol=1.e-12, atol=1.e-12)
    # BAT's default uncorrected R is sqrt(variance of all draws / mean within-chain variance).
    names = [parameter[0] for parameter in trained_kernel[6]]
    for label, history in [('Previous', trained), ('Combined', combined)]:
        pooled_m2 = history.m2.sum(axis=0) + history.samples * (
            (history.means - history.means.mean(axis=0))**2).sum(axis=0)
        variance = pooled_m2 / (len(history.means) * history.samples - 1)
        within = history.m2.mean(axis=0) / (history.samples - 1)
        pattern = rf'{label} pre-run R for (\S+): ([\d.eE+-]+)'
        logged = dict(re.findall(pattern, combined_log))
        np.testing.assert_allclose([float(logged[p]) for p in names], np.sqrt(variance / within), rtol=6.e-6)
        if label == 'Previous':
            assert dict(re.findall(pattern, default_log)) == logged
    assert 'Combined pre-run R:' not in default_log
    assert '50 saved + 5 current = 55 sweeps per cold chain' in combined_log

    # v3 has the same kernel and lacks the saved cold-chain moments.
    v4 = (work / 'trained.txt').read_text()
    (work / 'older.txt').write_text(v4.split('RVALUE_HISTORY ', 1)[0].replace(
        'BAT_MPI_PROPOSAL 4', 'BAT_MPI_PROPOSAL 3', 1) + 'END\n')
    older = restart.replace('trained.txt', 'older.txt')
    old_log = fit('old', 20, older)
    assert 'Previous pre-run R unavailable' in old_log
    assert kernel(work / 'old.txt') == current_kernel
    fail_log = fit('missing', 20, older + 'ResumeRValueHistory true\n', False)
    assert 'ResumeRValueHistory requires saved cold-chain R-value moments' in fail_log, fail_log


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--analysis', required=True)
    parser.add_argument('--bat-source', required=True)
    parser.add_argument('--mpiexec', default='mpirun')
    parser.add_argument('--mpi-flags', default='')
    parser.add_argument('--expect-streaming', action='store_true')
    parser.add_argument('--expect-resume', action='store_true')
    parser.add_argument('--expect-rvalue-history', action='store_true')
    args = parser.parse_args()
    flags = [f for f in args.mpi_flags.split(';') if f]
    command = [args.mpiexec, '-n', '3', *flags, str(Path(args.analysis).resolve()), 'model.conf', 'mc.conf']
    diagnostic = Path(args.bat_source).resolve() / 'diagnostics/analyze_mcmc.py'
    common = '''NChains 2
PrerunMaxIter 12
NIterationsUpdateMax 5
NIterationsPreRunFactorized 3
Iterations 9
Seed 9876
WriteChain true
WriteLogLikelihoodChain true
WriteParametersChains true
FindModeWithMinuit false
CalculateNormalization false
PrintAllMarginalized false
PrintCorrelationMatrix false
PrintKnowledgeUpdatePlots false
PrintParameterPlot false
PrintTrianglePlot false
HistogramBufferSize 0
'''
    pt_options = 'ParallelTempering true\nPTTemperatures 1:2\nPTSwapInterval 2\n'
    with tempfile.TemporaryDirectory(prefix='hepfit-proposal-') as temporary:
        base = Path(temporary)
        if args.expect_rvalue_history:
            check_rvalue_history(base / 'rvalue_history', common, command)
        for pt in (False, True):
            for joint in (False, True):
                work = base / f'pt{pt}_joint{joint}'
                work.mkdir()
                (work / 'model.conf').write_text(model_config())
                settings = common + f'MultivariateProposal {str(joint).lower()}\n' + (pt_options if pt else '')
                original = work / 'tuned proposal.txt'
                # Cache requests precede the remaining options: parsing is order independent.
                (work / 'mc.conf').write_text('SaveProposal "tuned proposal.txt"\n' + settings +
                    'PreRunPolicy staged\nSettlingSweeps 7\nSmoothAdaptation true\n')
                run([*command, '--rootfile', 'fresh'], work)
                expected = kernel(original)
                assert expected[2] == (4 if pt else 2) and bool(expected[3]) == joint
                status = rows(work / 'fresh_warmup_status.csv')[0]
                assert status['proposal_loaded'] == '0' and status['adaptation_sweeps'] == '12'
                output_checks(work, 'fresh')
                for sweeps in (0, 7):
                    prefix = f'loaded{sweeps}'
                    # Leave a factorized budget that would prevent fresh joint adaptation:
                    # a reload must bypass both adaptation and the coordinate-to-joint switch.
                    loaded = settings.replace('PrerunMaxIter 12', 'PrerunMaxIter 1')
                    (work / 'mc.conf').write_text(f'ProposalWarmup {sweeps}\nLoadProposal "tuned proposal.txt"\n'
                        f'SaveProposal reexport{sweeps}.txt\n' + loaded.rstrip('\n'))
                    case_command = command.copy()
                    if sweeps == 0: case_command[2] = '1'  # Worker count may differ from the saved replica layout.
                    run([*case_command, '--rootfile', prefix], work)
                    assert kernel(work / f'reexport{sweeps}.txt') == expected
                    status = rows(work / f'{prefix}_warmup_status.csv')[0]
                    assert status['proposal_loaded'] == '1' and status['adaptation_sweeps'] == '0'
                    assert int(status['settling_sweeps']) == sweeps and status['stop_reason'] == 'loaded_proposal'
                    assert status['stage'] == 'complete' and status['settling_complete'] == '1'
                    assert status['factorized_scale_updates'] == status['joint_scale_updates'] == '0'
                    output_checks(work, prefix)
                    if pt and args.expect_streaming:
                        assert not (work / f'{prefix}_pt_progress_prerun.csv').exists()
                        production = rows(work / f'{prefix}_pt_progress_production.csv')[-1]
                        assert production['completed'] == '1' and production['last_sweep'] == '9'
                        if sweeps:
                            warmup = rows(work / f'{prefix}_pt_progress_warmup.csv')[-1]
                            assert warmup['completed'] == '1' and int(warmup['last_sweep']) == sweeps
                            run([sys.executable, str(diagnostic), '--pt-only', '--transport-prefix', prefix + '_',
                                 '--output', prefix + '_report', '--no-plots'], work)
                            report = json.loads((work / f'{prefix}_report/summary.json').read_text())
                            assert report['streaming_pt']['runs'][0]['warmup_status']['proposal_loaded']
                    if not pt: assert not list(work.glob('*pt_*.csv'))
                if args.expect_resume:
                    # The cached joint kernel is ready even when the configured
                    # initial coordinate phase would exhaust the new budget.
                    adaptive = settings.replace('NIterationsPreRunFactorized 3', 'NIterationsPreRunFactorized 100')
                    (work / 'mc.conf').write_text('ResumeProposalAdaptation true\nLoadProposal "tuned proposal.txt"\n'
                        'SaveProposal continued.txt\nPreRunPolicy staged\nSmoothAdaptation true\nSettlingSweeps 3\n' + adaptive)
                    run([*command, '--rootfile', 'continued'], work)
                    status = rows(work / 'continued_warmup_status.csv')[0]
                    assert status['proposal_loaded'] == '1' and status['adaptation_sweeps'] == '12'
                    assert status['settling_sweeps'] == '3' and status['stage'] == 'complete'
                    coordinate_updates = int(status['factorized_scale_updates'])
                    joint_updates = int(status['joint_scale_updates'])
                    if joint:
                        assert coordinate_updates == 0 and joint_updates > 0
                    else:
                        assert coordinate_updates > 0 and joint_updates == 0
                    continued = kernel(work / 'continued.txt')
                    prior_coordinate, prior_joint = expected[-2]
                    assert continued[-2] == (prior_coordinate + coordinate_updates, prior_joint + joint_updates)
                    assert [r[0] for r in continued[7]] == [r[0] for r in expected[7]]
                    assert [r[1] for r in continued[7]] != [r[1] for r in expected[7]]
                    output_checks(work, 'continued')
                    if pt and args.expect_streaming:
                        for phase, sweeps in [('prerun', 12), ('warmup', 3), ('production', 9)]:
                            progress = rows(work / f'continued_pt_progress_{phase}.csv')[-1]
                            assert progress['completed'] == '1' and int(progress['last_sweep']) == sweeps
                print(f'PT={pt}, joint={joint}: saved/restored kernel, MPI/serial reload and discarded warmup passed')

        # Saving also works with the original prerun stopping and scale updates.
        (work / 'mc.conf').write_text(settings.replace(pt_options, '') + 'SaveProposal legacy-proposal.txt\n')
        run([*command, '--rootfile', 'legacy'], work)
        assert kernel(work / 'legacy-proposal.txt')[2] == 2
        status = rows(work / 'legacy_warmup_status.csv')[0]
        assert status['policy'] == status['scale_adaptation'] == 'legacy'
        assert status['proposal_loaded'] == '0' and int(status['adaptation_sweeps']) > 0
        output_checks(work, 'legacy')
        print('Ordinary legacy warmup exports a full proposal cache')
        if args.expect_resume:
            (work / 'mc.conf').write_text(settings.replace(pt_options, '') +
                'LoadProposal legacy-proposal.txt\nResumeProposalAdaptation true\nMCMCInitialPosition Center\n')
            result = run([*command, '--rootfile', 'legacy_resumed'], work)
            assert 'MCMCInitialPosition is ignored with LoadProposal' in result.stdout, result.stdout
            status = rows(work / 'legacy_resumed_warmup_status.csv')[0]
            assert status['policy'] == 'legacy' and status['proposal_loaded'] == '1'
            assert int(status['adaptation_sweeps']) > 0
            output_checks(work, 'legacy_resumed')

        # Current work directory contains a valid PT joint cache; all errors must terminate workers.
        for options, message in [
            ('ProposalWarmup 1', 'requires LoadProposal'),
            ('LoadProposal "tuned proposal.txt"\nProposalWarmup -1', 'ProposalWarmup'),
            ('LoadProposal "tuned proposal.txt"\nPreRunPolicy staged', 'skips adaptation'),
            ('LoadProposal "tuned proposal.txt"\nSmoothAdaptation true', 'skips adaptation'),
            ('LoadProposal "tuned proposal.txt"\nReadPreRunData unused', 'ReadPreRunData'),
            ('SaveProposal unused.txt\nRunMinuitOnly true', 'require MCMC'),
            ('LoadProposal "tuned proposal.txt"\nComputeHessianOnly true', 'require MCMC'),
            ('LoadProposal missing.txt', 'missing file or unsupported format/version'),
            ('LoadProposal "tuned proposal.txt"\nNChains 3', 'replica counts'),
            ('LoadProposal "tuned proposal.txt"\nPTTemperatures 1:3', 'temperature ladder'),
            ('LoadProposal "tuned proposal.txt"\nMultivariateProposal false', 'proposal type'),
            ('SaveProposal missing-directory/tuned.txt', 'ERROR'),
        ]:
            (work / 'mc.conf').write_text(settings + options + '\n')
            result = run(command, work, False)
            assert message in result.stdout, result.stdout
        if args.expect_resume:
            expanded = model_config().replace('mbottom 4.18 0 0', 'mbottom 4.18 0.04 0')
            substituted = expanded.replace('mtop 163.0 2.0 0', 'mtop 163.0 0 0')
            (work / 'mc.conf').write_text(settings + 'LoadProposal "tuned proposal.txt"\nResumeProposalAdaptation true\n')
            for changed_model, diagnostic in [
                (expanded, 'parameter count mismatch: cache has 1 (1 free), model has 2 (2 free)'),
                (substituted, "parameter name mismatch at index 0: cache has 'mtop', model expects 'mbottom'"),
            ]:
                (work / 'model.conf').write_text(changed_model)
                result = run(command, work, False)
                assert diagnostic in result.stdout, result.stdout
        # Bounds, malformed caches and legacy ROOT loading must also be rejected.
        (work / 'model.conf').write_text(model_config().replace('mtop 163.0 2.0 0', 'mtop 163.0 3.0 0'))
        (work / 'mc.conf').write_text(settings + 'LoadProposal "tuned proposal.txt"\n')
        result = run(command, work, False)
        assert 'bounds or fixed value differ' in result.stdout, result.stdout
        (work / 'model.conf').write_text(model_config())
        (work / 'broken.txt').write_text('BAT_MPI_PROPOSAL 1\n')
        (work / 'mc.conf').write_text(settings + 'LoadProposal broken.txt\n')
        result = run(command, work, False)
        assert 'invalid header' in result.stdout, result.stdout
        (work / 'mc.conf').write_text(settings + 'LoadProposal "tuned proposal.txt"\n')
        result = run([*command, '--loadRun', '--inFile', 'unused'], work, False)
        assert '--loadRun or ReadPreRunData' in result.stdout, result.stdout
        print('Invalid proposal configurations and cache mismatches terminate MPI workers correctly')


if __name__ == '__main__':
    main()
