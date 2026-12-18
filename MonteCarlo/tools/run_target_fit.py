#!/usr/bin/env python3
"""Run target checks in HEPfit and optionally retune in a fresh MPI job step."""
import argparse
import csv
from pathlib import Path
import secrets
import shlex
import subprocess
import sys


def key(line):
    tokens = line.partition("#")[0].split()
    return tokens[0] if tokens else ""


def configure(lines, proposal, retune_sweeps, seed):
    # Paths in LoadProposal are relative to the launching directory. HEPfit
    # will run in an isolated attempt directory, with its own SaveProposal.
    replace = {"SaveProposal"}
    if proposal is not None:
        replace.update({"LoadProposal", "ResumeProposalAdaptation", "ResumeRValueHistory",
                        "PreRunPolicy", "PrerunMaxIter", "ProposalWarmup", "Seed"})
    config = []
    for line in lines:
        if key(line) in replace:
            continue
        if key(line) == "LoadProposal":
            _, source = shlex.split(line, comments=True)
            line = 'LoadProposal "' + str(Path(source).resolve(strict=True)) + '"'
        config.append(line)
    if proposal is not None:
        config.extend([f'LoadProposal "{proposal}"', 'ResumeProposalAdaptation true',
                       'PreRunPolicy staged', f'PrerunMaxIter {retune_sweeps}', f'Seed {seed}'])
    config.append('SaveProposal fit_proposal.txt')
    return "\n".join(config) + "\n"


def decision(directory, code):
    """Only explicit sampler failures are eligible for another attempt."""
    status = directory/'MCout_warmup_status.csv'
    if not status.is_file():
        return 'error'
    with status.open(newline='') as stream:
        entries = list(csv.DictReader(stream))
    if len(entries) != 1 or entries[0].get('targeted') != '1':
        return 'error'
    s = entries[0]
    verdict = s.get('production_decision')
    assessed = s.get('posterior_convergence_assessed') == '1'
    if (code == 0 and assessed and s.get('production_accepted') == '1'
            and verdict in ('accepted', 'accepted_with_warnings')):
        return verdict
    if (code > 0 and verdict == 'retune' and s.get('production_accepted') == '0'
            and (assessed or s.get('stop_reason') == 'settling_check_failed')
            and (directory/'fit_proposal.txt').is_file()):
        return 'retune'
    if code > 0 and verdict in ('invalid', 'limit_reached', 'review_range'):
        return verdict
    return 'error'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model', type=Path, required=True)
    parser.add_argument('--mc', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True, help='New directory for all attempts')
    parser.add_argument('--retunes', type=int, default=0, help='Maximum additional attempts')
    parser.add_argument('--retune-sweeps', type=int, help='New adaptation budget per retry')
    parser.add_argument('command', nargs=argparse.REMAINDER, help='-- mpiexec -n 10 /absolute/path/to/analysis')
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ['--'] else args.command
    if not command:
        parser.error('Supply the launcher and analysis executable after --')
    if args.retunes < 0 or (args.retunes and not 0 < (args.retune_sweeps or 0) <= 2147483647):
        parser.error('Retuning requires a positive --retune-sweeps and non-negative --retunes')
    model = args.model.resolve(strict=True)
    lines = args.mc.read_text().splitlines()
    fields = {key(line) for line in lines}
    if not {'ConvergenceWindow', 'ConvergenceTarget'} <= fields:
        parser.error('Specify ConvergenceWindow and ConvergenceTarget in the MC configuration')
    if args.retunes and 'SettlingSweeps' not in fields:
        parser.error('Specify SettlingSweeps for fresh production after retuning')
    root = args.output.resolve()
    if root.exists():
        parser.error('Choose a new --output directory to preserve previous attempts')
    root.mkdir(parents=True)
    proposal = None
    for attempt in range(args.retunes + 1):
        where = root/f'attempt-{attempt:02d}'
        where.mkdir()
        config = configure(lines, proposal, args.retune_sweeps, 1 + secrets.randbelow(2147483646))
        (where/'mc.conf').write_text(config)
        print(f'Running {where}', flush=True)
        job = subprocess.run([*command, str(model), 'mc.conf', '--rootfile', 'MCout'], cwd=where)
        verdict = decision(where, job.returncode)
        print(f'{where.name}  {verdict}  (exit {job.returncode})', flush=True)
        if verdict in ('accepted', 'accepted_with_warnings'):
            (root/'accepted').symlink_to(where.name, target_is_directory=True)
            return 0
        if verdict != 'retune' or attempt == args.retunes:
            if verdict == 'retune':
                print('Retuning budget exhausted. Inspect chain separation and consider reparameterization or tempering.', file=sys.stderr)
            if verdict == 'limit_reached':
                print('Production cap reached. Review interval stability and ESS before allocating more sweeps.', file=sys.stderr)
            if verdict == 'review_range':
                print('A target HPD region extends beyond its observable range. Widen the histogram before retrying.', file=sys.stderr)
            return 1
        proposal = where/'fit_proposal.txt'
    return 1


if __name__ == '__main__':
    sys.exit(main())
