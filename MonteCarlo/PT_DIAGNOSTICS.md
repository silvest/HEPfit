# Parallel Tempering and MCMC diagnostics in HEPfit

HEPfit uses the Parallel Tempering (PT) implementation in the external `bat_MPI`
repository. Configure HEPfit against the upgraded library; its bundled legacy BAT
MPI patch does not contain PT. Ordinary MCMC remains supported with legacy BAT.
The statistical analyzer remains in `bat_MPI/diagnostics/analyze_mcmc.py`;
HEPfit-specific region definitions belong in your HEPfit analysis directory.

## Build

Build and install `bat_MPI` to a dedicated prefix, then build HEPfit against it:

```sh
cmake -S /path/to/bat_MPI -B /path/to/bat_MPI/build-pt \
  -DCMAKE_BUILD_TYPE=Release
cmake --build /path/to/bat_MPI/build-pt -j 4
cmake --install /path/to/bat_MPI/build-pt --prefix /path/to/bat-pt
cmake -S /path/to/HEPfit -B /path/to/HEPfit/build-pt \
  -DMPIBAT=ON -DBAT_INSTALL=OFF -DBAT_INSTALL_DIR=/path/to/bat-pt \
  -DRGESOLVER_CONFIG_DIR=/path/to/RGESolver/bin
cmake --build /path/to/HEPfit/build-pt --target analysis -j 4
```

HEPfit prefers the exported BAT CMake package when found in BAT_INSTALL_DIR.
It links BAT::BAT so ROOT and MPI dependencies follow the selected installation.
Legacy installations without a CMake package remain supported for ordinary runs.

Use your usual ROOT, GSL, Boost and compiler settings. The configuration must
report `BAT supports Parallel Tempering and transport diagnostics`. An explicit
`BAT_INSTALL_DIR` takes precedence over environment search paths. Keep
`BAT_INSTALL=OFF` to prevent the legacy BAT download from replacing the upgraded
library. The optional `BATmodels` library is not needed by the analysis executable.

## Configure and run

Start with `Analysis/MonteCarlo_PT.conf`. The new options are:

| Option | Meaning |
| --- | --- |
| `ParallelTempering true` | Enable likelihood tempering; default is false. |
| `PTTemperatures 1:2:4:8:16:32` | Strictly increasing finite temperatures starting at 1; at least two. Commas or whitespace also work. |
| `PTSwapInterval 10` | Attempt exchanges every 10 sampler sweeps; positive integer, default 10. |
| `PTDiagnostics true` | Export production swap and replica round-trip CSV files; default true. |
| `PTReseed true` | Prerun only: reseed hot replicas cut off from the cold end (see below); default false. |
| `PTReseedThreshold 10` | Reseed slot k when logL(k-1) - logL(k) > threshold * T_k * sqrt(free parameters); finite, positive. |
| `PTReseedMinSwaps 20` | Rejected exchanges with slot k-1 needed before judging slot k; positive integer. |
| `IntervalJump true` | Jumps between equal-width `flat_intervals` (sign flips), every phase and replica; also without PT (see below); default false. |
| `IntervalJumpProbability 0.1` | Jump attempts per sweep and replica, in (0,1). |
| `IntervalJumpMaxBlock 1` | A jump moves 1..n eligible parameters at once (size drawn uniformly); positive integer. |
| `IntervalJumpMap mirror` | `mirror` (c -> -c for +-[a,b]) or `translate` (same position within the interval). |
| `PTGapFillWeights 0:0.05:0.3:1` | Hot replicas may sample inside the gaps of `flat_intervals` priors, with this relative density per temperature (see below); default off. |
| `PTGapFillParameters cHu cqq1_uu` | Parameters to fill; default every eligible one. Requires `PTGapFillWeights`. |
| `ProposalTransform logit mstar eps_d` | Local moves of these parameters step in `logit` (or `log`) of them, also without PT (see below); default off. |

With PT, `NChains` is the number of independent ladders and must be at least two.
For example, four ladders with six temperatures have 24 replicas and four cold
posterior chains. Configuration option order does not matter. MPI process count
can differ from replica count, including one process. More workers do not add
independent ladders. `NChains 0` retains the legacy meaning of MPI process count;
use an explicit ladder count for reproducible setup.

```sh
mpirun -n 8 /path/to/HEPfit/build-pt/Analysis/analysis \
  Model.conf /path/to/HEPfit/Analysis/MonteCarlo_PT.conf --rootfile fit
```

Pass the configuration filename through a cluster job script. The colon
separator also avoids the comma interpretation of `qsub -v` if you generate
configuration values from environment variables.

The sampler targets `prior(theta) * likelihood(theta)^(1/T)` at temperature T.
HEPfit's model configuration still determines the prior support. Remove any
analysis-specific prior cuts that would exclude modes you want to explore;
PT cannot cross a region excluded by the prior. Each ladder has its own cold
chain. BAT's adaptation takes place during prerun and the production proposal
is fixed. Swaps and round-trip counters reported below exclude prerun.

PT forces cold-chain storage even with `WriteChain false`, because diagnostics
need ordered samples. All marginalized parameter, observable, correlation and
log-likelihood histograms use only cold chains. HEPfit's observable and physical
parameter trees also contain only cold chains, with `Chain`, `Iteration`, `Phase`
and `Replica` branches. `Chain` identifies the fixed cold slot; `Replica` tracks
the moving walker. The physical-parameter tree requires the existing
`WriteParametersChains true` option. Unrotated BAT sampling parameters are in
`<model>_mcmc`; HEPfit's physical parameters are in `<model>_Parameters`.
Observable values are in `<model>_Observables`. Phase 1 means production.
These additional metadata branches are also written for ordinary runs.

Legacy `--loadRun` and `ReadPreRunData` are rejected for PT: they do not restore
a tempered ensemble. `RunMinuitOnly` and `ComputeHessianOnly` cannot enable PT.

## Independent warmup controls (ordinary MCMC and PT)

Both patches are opt-in and use the implementation in `bat_MPI`. Reinstall BAT
and reconfigure/rebuild HEPfit against the same installation. CMake reports
`BAT staged warmup: 1; smooth adaptation: 1` when both APIs are present. Older BAT
remains supported with the default controls; requesting an unavailable feature
produces an error before sampling.

| Option | Meaning |
| --- | --- |
| `PreRunPolicy legacy` | Default: existing acceptance/R-value prerun stopping policy. |
| `PreRunPolicy staged` | Adapt for exactly `PrerunMaxIter` sweeps, freeze the proposal, discard a separate settling phase, then start production. |
| `SettlingSweeps 1000` | Number of discarded fixed-proposal sweeps, default 1000; specifying it requires `PreRunPolicy staged`. Zero is allowed. |
| `SmoothAdaptation false` | Default: existing proposal scale updates. |
| `SmoothAdaptation true` | Second patch: bounded, diminishing log-scale updates during adaptation, independently of the stopping policy. |
| `ChainReseed true` | Prerun only: a chain (with PT, a ladder's cold slot) stuck far below the others copies another one (see "Optional prerun reseeding of whole chains"); default false. Requires `PreRunPolicy staged`, positive `SettlingSweeps` and `NChains >= 2`. |
| `ChainReseedThreshold 2` | Flag a chain when the median log likelihood of the other chains exceeds its own by more than threshold * d (free parameters); finite, positive. |
| `ChainReseedPatience 3` | Consecutive flagged checks, without the chain climbing by more than sqrt(d) per check, before it is reseeded; positive integer. |
| `ChainReseedMaxPerChain 1` | Maximum reseeds of one chain; positive integer. Later traps of that chain only produce a warning. |

The staged policy ignores the legacy minimum-prerun and early-stop gates.
Acceptance estimates and legacy R values remain available as tuning information.
Covariance and scale adaptation stop before settling. Settling samples are excluded
from production chains, histograms and posterior diagnostics. `Iterations` still counts only
production sweeps. Completion of warmup does not certify posterior convergence.

Smooth adaptation targets local acceptance 0.25, with gain 2 and decay 0.6.
At update window k, the learning rate is `2/k^0.6`; the log standard deviation
step is that rate times `(acceptance - 0.25)`, clipped to [-0.5, 0.5]. Joint
proposals apply twice this step to their variance multiplier. Configured scale
limits still apply. Coordinate and joint phases have separate update counters,
and covariance-shape adaptation is unchanged. These engineering defaults do not
guarantee better mixing for a particular fit.

For a controlled comparison, make two copies of your existing configuration.
Use identical temperatures, chains, proposal type, adaptation/production budgets
and `NIterationsUpdateMax` in both. For example, these budget values are
illustrative and require assessment for your model:

```text
# Test A: first patch, existing scale tuning
PreRunPolicy staged
PrerunMaxIter 50000
SettlingSweeps 20000
Iterations 100000
SmoothAdaptation false
```

Test B uses the same settings with `SmoothAdaptation true`. Keep each keyword
once in each file. If using multivariate proposals, both configurations need
`NIterationsPreRunFactorized < PrerunMaxIter`, so adaptation actually reaches
the joint kernel. `MultivariateProposal false` selects coordinate proposals.
Smooth tuning can also be tested with `PreRunPolicy legacy`, without
`SettlingSweeps`, to retain the original stopping policy.

Run the two jobs in separate working directories to keep HEPfit's other outputs
separate, and use distinct ROOT prefixes or job tags:

```sh
# In the Test A working directory
mpirun -n 8 /path/to/analysis Model.conf MonteCarlo_A.conf --rootfile fit_A
# In the Test B working directory
mpirun -n 8 /path/to/analysis Model.conf MonteCarlo_B.conf --rootfile fit_B
```

With the new BAT API, each fresh MCMC run writes `<prefix>_warmup_status.csv`,
including any job tag. This file is updated during warmup and records the policy,
completion and stop reason, adaptation/settling sweep counts, acceptance outliers,
zero-acceptance kernels, scale method and its settings, and separate update counts.
The adaptive R statistic only describes the pre-run. Without a convergence
window, the production verdict is `not assessed`. Use production MCSE and
regional and transport diagnostics when assessing uncertainties or multiple modes.

### Checking fixed-proposal settling and production

Install bat_MPI with `BAT_HAS_FULL_PRODUCTION_CONVERGENCE` and rebuild HEPfit
with `BAT_INSTALL=OFF` against that installation. Check for
`full-production-convergence` in `bat-config --features`. An older version
has the same four-argument API but subsamples production. HEPfit rejects a
positive `ConvergenceWindow` with that version.

```text
NChains 4
PreRunPolicy staged
PrerunMaxIter 100000
SettlingSweeps 120000
ConvergenceWindow 100000
ConvergenceESSPerChain 100
ConvergenceMaxDrawsPerChain 10000
Iterations 100000
MCMCLag 2
WriteChain true
```

A positive `ConvergenceWindow` enables both checks. The window covers the
last specified number of sweeps within `SettlingSweeps`, or within
`ProposalWarmup` on a fixed reload. It adds no sweeps. `MCMCLag` defaults to
1 and sets the spacing of samples used for both checks and for the production
ROOT trees and histograms. It also works without the checks and with older
bat_MPI versions.

In this example the first 20,000 settling sweeps fall outside the window.
The lag leaves 50,000 draws per cold chain in the window. BAT checks every
fifth draw, including the last. If settling passes, BAT discards the buffer. Production
starts with fresh counters. BAT checks **all 50,000 retained production
draws per cold chain**.

`ConvergenceMaxDrawsPerChain` caps the settling sample per cold chain. Its
default is 100 times `ConvergenceESSPerChain`. An explicit cap must be at
least 16 and at least twice `ConvergenceESSPerChain`. The settling stride is
`ceil(retained / cap)`, aligned to include the last retained draw. Subsampling
can change estimated ESS in either direction and miss periodic structure.
A settling pass applies only to the sampled window.

The settling buffer requires up to `8 × free parameters × cold chains × cap`
bytes plus workspace, about 240 MB for 150 parameters, 20 cold chains and
the default cap of 10,000. Production needs workspace for the full retained
sample of one parameter at a time. With `WriteChain true`, BAT reads it back
from the ROOT tree. PT always saves the cold chains. With `WriteChain false`
in an ordinary run, HEPfit still writes histograms. BAT keeps small samples
in memory up to the cap and uses a temporary file for larger samples. Allow
`8 × free parameters × cold chains × retained production draws per chain`
bytes of scratch space in that case. BAT closes the temporary file automatically.

Both checks require at least two cold chains and at least eight draws per
chain. For each free parameter the larger of rank-normalized and folded split
R-hat must be below 1.01. Bulk ESS and tail ESS must each reach the number of
cold chains times `ConvergenceESSPerChain` (default 100). A stuck chain or
undefined diagnostic fails. These thresholds are independent of
`RValueForConvergence`, which controls legacy adaptation.

Inspect `<prefix>_convergence.csv` for one row per free parameter and phase.
The `draws_per_chain` column counts the diagnosed draws. The `stride` column
gives the sampling interval after the lag and is always 1 for production.
In `<prefix>_warmup_status.csv`, read `settling_check_assessed` and
`settling_check_passed` separately from `posterior_convergence_assessed`
and `posterior_convergence_passed`. Both failures give a nonzero exit status
and skip standard inference products. Use a fresh directory or prefix for
each attempt. A later pass leaves previous failure files in place.

**Failed settling.** HEPfit stops before opening the production ROOT file
and preserves any requested proposal. With `failed-settling-output` in
`bat-config --features`, BAT writes `<prefix>_failed_settling.root`, including
when `WriteChain false` disables the production chain. The `fit_status` title
is `settling_check_failed`. The `failed_settling` tree contains one row per
checked draw per cold chain after lag and stride. `Chain` starts at zero.
`Iteration` counts fixed-proposal settling sweeps starting at one. Each free
BAT parameter, including nuisances, has a branch and a same-named 1D histogram
of its finite draws. No likelihood or observable is reevaluated. For
`Analysis/MonteCarlo_U2_target.conf`, this keeps sweeps 20,001 through
120,000 for each of ten cold chains. An existing `<prefix>.root` may belong
to a previous attempt.

**Rejected production.** HEPfit keeps the chain when enabled, the diagnostic
summary and any PT diagnostics. In `<prefix>.root`, the `fit_status` title is
`production_check_failed`. The `failed_production/` directory holds the BAT
marginals and HEPfit observable histograms, even for histogram-only runs.
For example, read `failed_production/Cqq1_3333r_LNP` for the coefficient
observable. Targeted fits also record `failed_production/production_decision`.
Fits accepted with warnings retain their usual output layout.

Use both kinds of failure output only for diagnosis. Exclude these draws
from reported intervals and from subsequent attempts.

PT streaming diagnostics distinguish `prerun` (adaptation), `warmup` (discarded
fixed settling) and `production`. All use the existing prefix; the current BAT
analyzer reads the status file into `summary.json` and prefers production when
available, otherwise settling, otherwise adaptation. `PTDiagnostics false` only
suppresses PT transport output; the warmup status is still written. Ordinary runs
also receive the status file, without PT tables.

The new modes reject `--loadRun`, `ReadPreRunData`, `RunMinuitOnly` and
`ComputeHessianOnly`, where adaptation would be skipped or legacy initialization
would conflict with these tests. `ReadPreRunData` is the older HEPfit position/scale
file. Use the full proposal-cache interface below to reuse a tuned kernel.

### Monitoring selected marginals during production

The checks above still apply to every free parameter by default. To base job
success on selected marginals, install bat_MPI with `target-convergence` in
`bat-config --features` and rebuild HEPfit with `BAT_INSTALL=OFF`. See
[MonteCarlo_U2_target.conf](../Analysis/MonteCarlo_U2_target.conf) for pilot
settings for individual U(2)⁵ fits. Choose the tolerances and sweep budgets
before the run based on the reporting precision and available resources.

Add these lines to a run with a positive `ConvergenceWindow` and fixed
settling. The example uses ten cold chains.

```text
ConvergenceTarget SMEFT
ConvergenceESSPerChain 100
ConvergenceESSPolicy advisory
ConvergenceIntervalTolerance 0.10
ConvergenceScaleTolerance 0.05
Iterations 100000
ConvergenceCheckInterval 100000
ConvergenceMaxIterations 500000
```

* `SMEFT` selects all free sampling parameters named `C*_LNP`. Check the
  resolved names at startup. Alternatively repeat `ConvergenceTarget` with
  one exact free parameter name per line, such as `Cqq1_3333r_LNP`. Empty
  matches, fixed parameters and duplicate names are errors.
* `Iterations` is the first checkpoint in sweeps per chain. A continuation
  keeps the proposal, random stream, lag, histograms and chains intact.
  Subsequent checks include **all** retained production draws to date.
  `ConvergenceMaxIterations` caps total production sweeps per chain for this
  attempt. Omit both extension settings for a single final check.
* A selected parameter must have rank and folded split R-hat below 1.01 in
  settling and production. Frozen chains or undefined diagnostics anywhere
  veto acceptance. In this mode settling ESS is informational. Production
  ESS for selected parameters defaults to `required`. With `advisory`, a
  low bulk or tail ESS alone raises a warning. In both cases each nuisance
  failing R-hat or ESS contributes a grouping for the effect on the targets.
* The engine compares the pooled 68.27% and 95.45% highest-density regions
  with each time half and compares the halves to one another. It repeats
  this comparison for the low and high halves of whole chains sorted by
  each flagged nuisance's chain mean. Odd splits omit the middle draw or
  chain. Repeated or reversed groupings count once. If only one grouping
  fails while the time and range checks pass, BAT checks those exact
  chain IDs again at the next checkpoint, even if the nuisance recovers
  or changes rank. Each target uses the axis of its same-name observable, including
  ROOT's automatic range. Without one it uses the observed range and
  `NBinsHistogram1D`. The observable should report the original parameter
  in the same units. The CSV records the axis used.
* The interval tolerance is the maximum difference between corresponding
  endpoints divided by the pooled outer span at that probability. Every
  component of a disconnected pooled region is checked. For a connected
  pooled region only, one missing bin in a split sample within the tolerance
  gives a warning and the outer endpoints are compared. The reported regions
  stay intact. A change in whether the 95.45% region contains zero blocks
  acceptance unless a pooled 95.45% endpoint lies within one bin of zero
  and every other region check passes. In that case the interval is usable
  but **exclusion of zero is unresolved** at the histogram resolution.
* `ConvergenceScaleTolerance` limits the largest relative change in
  `Lambda / sqrt(max |95% endpoint|)`, measured against the pooled bound.
  It defaults to 0.05 for `ConvergenceTarget SMEFT` and zero for exact
  parameter names. An explicit setting always wins. Zero disables the check.

Read `<prefix>_warmup_status.csv` for the latest decision, sweep and check
counts. `<prefix>_convergence.csv` contains settling and the latest complete
production snapshot. Intermediate rows have phase `checkpoint`. The log
records the checks in order. The per-parameter `passed` column always means
the strict R-hat and ESS tests. `stable` refers to the region checks.
The log gives elapsed seconds for each cumulative check, including the
time to read retained draws. Five equally spaced checks process three
times as many draws in total as a single check at the final cap.

* `zero95_changed` records any disagreement on inclusion of zero.
  `zero95_warning` marks the one-bin exception and `zero95_split` gives
  the first comparison with a disagreement.
* `partitions` and `failed_partitions` count distinct whole-chain comparisons
  for each target, including any recheck. `isolated_chains` gives the two
  groups of zero-based chain IDs separated by a slash.
  `nuisance_confirmation` records `pending`, `confirmed`, `cleared` or
  `unconfirmed` at the cap when no follow-up is possible. It is `none`
  when no isolated comparison needs attention.

| Decision | Action |
| --- | --- |
| `accepted` or `accepted_with_warnings` | HEPfit writes the usual products. Use `production_accepted` for the selected marginals only. Check `posterior_convergence_passed` before using other results. |
| `continue` | BAT extends fixed-proposal production within budget, including after repeated high target R-hat while the chains are moving. |
| `retune` | Settling failed, a chain froze, or a target still failed R-hat at the production cap. A new attempt can reuse the proposal. |
| `limit_reached` | Precision or region checks failed at the cap. An isolated failure first seen here remains unconfirmed and blocks acceptance. |
| `review_range` | An out-of-range bin belongs to the pooled 95.45% region. Widen the histogram range and review the chains. |
| `invalid` | Investigate undefined diagnostics or invalid samples. |

Failed attempts return a nonzero exit code and skip ordinary results. Passing
these checks cannot exclude an unvisited mode or establish that a slowly
mixing nuisance has no effect. Inspect chain separation for suspect modes.
An accepted one-dimensional marginal alone gives no assurance about joint
contours, nuisance results or derived observables.

#### Optional retry with a fresh adaptation and settling phase

Run the launcher from the HEPfit source directory. Use an absolute path for
the analysis executable. Supply a new output directory and a model whose
included inputs resolve from its own location.

```sh
python3 MonteCarlo/tools/run_target_fit.py \
    --model /path/to/Full_Fit/Cqq1_3333r_LNP/SMEFT_U2_5.conf \
    --mc Analysis/MonteCarlo_U2_target.conf --output /path/to/new-fit \
    --retunes 1 --retune-sweeps 200000 -- \
    mpiexec -n 10 /path/to/analysis
```

The launcher preserves each attempt in a separate directory, saves the
proposal and writes the actual MC configuration. The default allows zero
retries. Only an explicit `retune` and a saved proposal can trigger another
attempt. It loads the kernel, enables `ResumeProposalAdaptation`, uses a
fresh recorded seed, discards settling and starts production from scratch.
No earlier production draws enter the new attempt. Only a successful exit
and a final acceptance create the `accepted` symlink. If separation persists,
inspect the modes before trying a new parameterization or parallel tempering.

## Saving and reloading full proposals through MonteCarlo.conf

Reconfigure and rebuild HEPfit against an updated external `bat_MPI` installation.
CMake reports `BAT proposal cache: 1; resume adaptation: 1` when both reload
modes are available. They work in ordinary MCMC and PT, with coordinate or
multivariate proposals.

| Option | Meaning |
| --- | --- |
| `SaveProposal tuned_proposal.txt` | Save the tuned proposal and starting positions after warmup, before production. Optional; no cache is written unless requested. |
| `LoadProposal tuned_proposal.txt` | Restore the proposal and positions for every replica. By default the proposal stays fixed through warmup and production. |
| `ResumeProposalAdaptation true` | Continue tuning the loaded proposal during the new pre-run. Requires `LoadProposal` and a BAT build with adaptive reload support. Defaults to false. |
| `ResumeRValueHistory true` | Also report a pre-run R-value calculated across the saved and current diagnostic windows. Requires `ResumeProposalAdaptation true` and a cache with R-value history. Defaults to false. |
| `ProposalWarmup 1000` | Discard this many sweeps on a fixed reload. Defaults to 1000 and accepts values from 0 to INT_MAX. |

Paths are relative to the process's working directory, rather than the
configuration file's directory. Absolute paths are also accepted. Quote paths
containing spaces, for example `SaveProposal "cache/tuned proposal.txt"`.
The parent directory must already exist. Inline comments are allowed after a
value. Option order does not matter.

For a fresh fit with staged warmup and smooth adaptation, add:

```text
PreRunPolicy staged
PrerunMaxIter 50000
SettlingSweeps 20000
SmoothAdaptation true
SaveProposal fit_proposal.txt
Iterations 100000
```

To continue tuning in a second run, keep the same model, priors, replica layout
and proposal type. For example, this spends another 10,000 sweeps adapting the
saved proposal, settles for 2,000 sweeps, then saves the updated proposal and
starts production.

```text
LoadProposal fit_proposal.txt
ResumeProposalAdaptation true
PreRunPolicy staged
PrerunMaxIter 10000
SettlingSweeps 2000
SmoothAdaptation true
SaveProposal refined_proposal.txt
Iterations 100000
```

A resumed pre-run follows the selected stopping policy. Under the default
legacy policy, `PrerunMaxIter` is an upper bound. Under the staged policy,
it is an additional adaptation budget. A loaded multivariate proposal uses
its saved joint kernel from the first sweep and skips
`NIterationsPreRunFactorized`. For PT, BAT tunes the proposal in every cold
and hot slot. With `PTAdaptTemperatures true` it also starts the configured
temperature-tuning batches from the restored grid.

For a longer production fit using the fixed proposal, use the following options
in place of the adaptation settings.

```text
LoadProposal fit_proposal.txt
ProposalWarmup 20000
Iterations 1000000
```

Use `ProposalWarmup` only for fixed reloads. For these runs, omit
`PreRunPolicy staged`, `SettlingSweeps`, `SmoothAdaptation true` and
temperature tuning. Use a new ROOT prefix or job directory to keep both fits.
HEPfit opens the production ROOT file after warmup. If BAT rejects a proposal
cache, the previous ROOT file and its interval-jump and gap-fill statistics stay
intact. A successful run with the same prefix replaces the previous output.

The cache retains coordinate scales or the full multivariate covariance and
actual Cholesky transform, proposal distribution settings, replica temperatures,
parameter metadata and positions. Before initializing a chain, BAT compares
the total and free parameter counts, then checks each sampling parameter's
name, order, bounds and fixed status/value. Names must be unique. A count
mismatch reports both counts. A name mismatch identifies the index and both
names. Reordering parameters with identical bounds also fails this check
because it would assign the saved scales and covariance axes to different
parameters. BAT also checks the proposal type, replica count and temperature
ordering. With PT, `NChains` must describe the saved ladder layout. MPI worker
count may change. For correlated HEPfit parameter groups, the names refer to
the sampled coordinates. Use the same group definitions in both fits.

BAT reevaluates the likelihood and prior at the saved positions. Each run
starts with fresh sampling statistics, convergence checks and RNG state.
The saved positions replace any `MCMCInitialPosition`, and HEPfit warns when
one is given.
`SaveProposal` writes the kernel and positions at the end of the new pre-run,
before production. It can be combined with either reload mode. BAT replaces
the output cache atomically after a successful write.

Both reload modes report `proposal_loaded` in the warmup status. A fixed
reload reports zero adaptation sweeps and `stop_reason=loaded_proposal`. An
adaptive reload reports the new pre-run's sweep counts and stopping reason.
The covariance update count carries over, as do the diminishing-gain counters
for smooth scale tuning in caches written by the updated BAT. Older v1/v2
caches can seed either reload mode. Their smooth gain counters start at zero
because those formats stored only the covariance update count.

### Comparing pre-run R-values across runs

BAT's pre-run R-value uses the means and variances of each chain for one
parameter. With a joint proposal, BAT still reports one R-value per free
parameter. On reload the BAT log (`log<JobTag>.txt`) identifies the saved diagnostic, when available,
and gives the sample count per cold chain. The first new check can give a
much larger R because the chains have taken only one check interval's worth
of new steps.

For example, an ordinary multivariate fit can continue its proposal and
report the R-value across both runs with these settings:

```text
MultivariateProposal true
LoadProposal tuned.txt
ResumeProposalAdaptation true
ResumeRValueHistory true
```

Use this option when the likelihood, data, priors and sampling coordinates
match the training run. BAT displays the current-run R alongside the
combined R. Legacy stopping uses the current-run estimate. The proposal
learns from the current run's samples, and a staged pre-run still uses the
configured adaptation budget.

The updated BAT automatically writes version 4 when a pre-run R-value was
measured using at least two cold chains. It saves the counts, means and
within-chain sums of squared deviations from the last adaptation check.
Settling and production draws are excluded. Versions 1–3 support proposal
reuse. To obtain a version 4 cache from one of these files, resume proposal
adaptation with `SaveProposal` and leave `ResumeRValueHistory` at its
default. The next run can continue the diagnostic from that new pre-run.

Both cache options reject `--loadRun`, `ReadPreRunData`, `RunMinuitOnly` and
`ComputeHessianOnly`, avoiding mixed restoration paths or silently unused cache
requests. Legacy `WritePreRunData` output is a separate format and cannot be
passed to `LoadProposal`. Older BAT builds retain their existing behavior when
cache options are absent and reject cache requests explicitly when unsupported.

## Analyze the output

For `--rootfile fit` without a job tag, HEPfit produces `fit.root` plus:

- `fit_pt_swaps.csv`: aggregate acceptance per adjacent temperature pair.
- `fit_pt_swaps_by_ladder.csv`: attempts and acceptance for each ladder/pair.
- `fit_pt_roundtrips.csv`: cold–hot–cold round trips and endpoint visits per walker.

The prefix includes any job tag; pass that same prefix to the analyzer.
`PTDiagnostics false` suppresses the CSV export, but cold-chain storage remains
active. Python is needed only for offline diagnostics:

```sh
python3 -m venv diagnostics-venv
. diagnostics-venv/bin/activate
python -m pip install -r /path/to/bat_MPI/diagnostics/requirements.txt
python /path/to/bat_MPI/diagnostics/analyze_mcmc.py fit.root \
  --output diagnostics_parameters --transport-prefix fit_ --fail-on-warning
python /path/to/bat_MPI/diagnostics/analyze_mcmc.py fit.root \
  --tree StandardModel_Observables --var Mw \
  --output diagnostics_observables --transport-prefix fit_
```

Replace the model/tree/variable names with those in your output. Select varying
columns with repeated `--var` options when using HEPfit custom trees, which can
contain fixed physical parameters or constant predictions without BAT's fixed
parameter metadata. For physical parameters use `--tree <model>_Parameters`.
The same analyzer works on ordinary runs with saved chains, omitting
`--transport-prefix`. Existing old observable trees without `Phase` cannot be
analyzed directly; use their BAT `<model>_mcmc` tree.

The analyzer provides rank-normalized split/folded R-hat, bulk/tail ESS, mean
MCSE, trace/rank plots, per-ladder swap statistics, and round trips. Explicit
region definitions via `--regions regions.json` add mode weights by chain,
block and cumulative time, indicator ESS and mode-weight MCSE. Copy and adapt
the schema from `bat_MPI/diagnostics/regions.example.json`. Use `--angular name`
for phase variables that do not follow the `_arg` naming convention.

Assess both cold-posterior convergence and transport. Good swap acceptance
alone does not establish mixing between modes. Check round trips, agreement of
mode weights across independent ladders/time blocks, R-hat, ESS and MCSE for
parameters and scientific predictions. Reported numerical thresholds are
screening criteria, not proof that all modes have been found. Constant or
unvisited mode indicators cannot provide a reliable zero MCSE. The analyzer's
`--fail-on-warning` exits 2 for diagnostic warnings/incomplete diagnostics,
1 for invalid input and 0 when requested checks pass.

## Regression tests

BAT owns the generic sampler and statistical estimator tests. HEPfit adds
configuration validation and an MPI integration test using a one-parameter
Standard Model EW fit. Enable them with:

```sh
cmake -S /path/to/HEPfit -B /path/to/HEPfit/build-pt \
  -DHEPFIT_BUILD_PT_TESTS=ON \
  -DHEPFIT_DIAGNOSTICS_PYTHON=/path/to/diagnostics-venv/bin/python \
  -DHEPFIT_BAT_SOURCE_DIR=/path/to/bat_MPI
cmake --build /path/to/HEPfit/build-pt --target analysis HEPfitPTConfigTest HEPfitWarmupConfigTest HEPfitProposalConfigTest -j 4
ctest --test-dir /path/to/HEPfit/build-pt --output-on-failure
```

The integration test requires PT-enabled BAT and MPIBAT. It checks MPI and
single-process PT, ordinary MPI MCMC, cold-only histograms/trees, synchronized
replica identities and likelihoods, transport exports, offline parameter and
observable analysis, and termination on invalid PT configuration. Configure
`MPIEXEC_PREFLAGS` when your MPI installation needs launcher-specific flags.

`HEPfit_disjoint_prior` samples `flat_intervals` parameters; with a BAT that
has interval jumps it also runs `IntervalJump true` with and without PT, checks
the statistics CSV and that both intervals are visited, and that unequal widths
and stray `IntervalJump*` options are rejected at configuration. With a BAT that
has gap filling it runs `PTGapFillWeights` with and without PT diagnostics on
three MPI ranks (workers evaluate gap points), checks that the cold chains never
enter the gap while the hottest replicas do, the statistics CSV and its removal
by a rerun without gap filling, and the configuration errors. With a BAT that has
proposal transforms it runs `ProposalTransform logit mtop` with PT and a
multivariate proposal, and `log mtop` without PT and with a factorized proposal.
It checks sample ranges and movement, preservation of previous results on a
cache mismatch, legacy restarts near a bound and configuration errors.

With both new BAT APIs present, a second MPI integration test covers staged
warmup with legacy/smooth scales and coordinate/joint proposals, for ordinary and
PT runs, plus single-process PT, zero settling, smooth adaptation with legacy
stopping, and status output with PT exports disabled. It checks exact sweep budgets,
production-only ROOT entries and histogram counts, synchronized likelihoods and
replica metadata, independent phase exports, status ingestion by the analyzer,
termination of MPI workers on invalid warmup options, and, when BAT supports it,
the `ChainReseed` wiring for ordinary and PT runs (status columns, event
history, default off). Configuration tests
also run independently of the BAT feature set. Generic kernel-freezing, update
mathematics and posterior-moment regression tests remain in `bat_MPI`.

When the cache API is present, a proposal integration test saves/reloads real
HEPfit EW fits for ordinary/PT sampling and both proposal types. It compares
every saved kernel field on reload, checks zero/nonzero discarded warmup,
changing worker counts, production-only trees/histograms, phase/status exports,
and clean MPI termination for invalid configuration, missing/corrupt caches,
incompatible bounds, temperatures, replica counts and proposal types. The
standalone proposal configuration test also runs with legacy BAT installations.


## Periodic all-temperature diagnostics

With a newly rebuilt bat_MPI exposing `SetPTDiagnosticsOutput`, `PTDiagnostics true`
also enables periodic sampler output: exact counter windows every 1000 sweeps and
state traces every 100 sweeps. Files use the existing output prefix. Counters cover
local proposal acceptance per temperature/kernel, block swap rates, and decimated
physical replica trajectories, separately for prerun and production. HEPfit currently
provides no model-specific region classifier, so regional tables are empty; a model
can implement BAT's generic partition/classifier hooks. GoldenModes definitions
remain in its own repository. `PTDiagnostics false` disables these files too.

Rebuild HEPfit after upgrading BAT; matching headers and shared libraries are required.
CMake detects the new API separately, so older PT-enabled BAT builds retain their
existing end-of-run transport diagnostics. For new output, the BAT analyzer supports:

```sh
python /path/to/bat_MPI/diagnostics/analyze_mcmc.py --pt-only \
  --transport-prefix /path/to/output_ --output /path/to/transport-report
```

This also works before a job finishes: it reads complete committed counter windows,
marks unfinished phases, and ignores uncommitted trailing output. It does not check
cold posterior R-hat/ESS. Run the ordinary ROOT analysis for those checks. Details of
all files and diagnostic interpretation are in `bat_MPI/diagnostics/README.txt`.


## Optional prerun reseeding of stuck replicas

In high-dimensional fits started from one point (e.g. `MCMCInitialPosition Center`),
hot replicas can relax into a poor local basin while the cold ones reach the
posterior bulk. They keep accepting local moves, but no exchange across the gap
is ever accepted: the ladder is cut and production has no round trips. Lowering
the hottest temperature does not help when the trap exists at every temperature
above some threshold. Rebuild HEPfit against a `bat_MPI` that reports
`BAT PT prerun replica reseeding: 1` and add:

```text
PTReseed true
PTReseedThreshold 10
PTReseedMinSwaps 20
```

At the end of every adaptive prerun check window (`NIterationsUpdateMax`
sweeps, including each `PTAdaptInterval` checkpoint, but not the last window),
each ladder is walked up from T=1. Slot k copies slot k-1 when at least
`PTReseedMinSwaps` exchanges between them since the pair was last judged were
all rejected and the cold-side log likelihood exceeds slot k's by more than
`PTReseedThreshold * T_k * sqrt(d)`, d the number of free parameters. Slots
above a reseeded one are then judged by that gap alone, so one check repairs a
whole trapped tail. The copy includes the state and the joint proposal
covariance scaled by T_k/T_{k-1}; slot k keeps its scale factors. Cold slots
are never changed. Reseeding is never done during settling or production. All
prerun samples are discarded, so it changes only the production starting point
and proposal, not detailed balance.

It works with the legacy or staged prerun, with or without
`PTAdaptTemperatures`, and with `ResumeProposalAdaptation true`. It is
rejected with a fixed `LoadProposal`, which has no adaptive prerun.
`<root-prefix>_pt_reseeds.csv` lists each event (sweep, ladder, slot,
temperatures, replica, log likelihood before/after, gap, limit, swap counts,
cascade flag). The warmup status adds `replica_reseeding`, `replica_reseeds`
and `last_replica_reseed`. If the same hot slot is reseeded at every check,
the trap is favoured by the tempered target at that temperature, and reseeding
cannot remove it.

Replica identities now follow configurations across prerun, warmup and
production. Older `bat_MPI` versions relabelled them at each phase start, so
`*_pt_states.csv` showed spurious temperature jumps at the phase boundaries.

## Optional prerun reseeding of whole chains (ordinary MCMC and PT)

An ordinary multi-chain fit can leave one chain in a poor basin far below the
others, and with PT a whole ladder, cold slot included, can be trapped; `PTReseed`
never changes cold slots. Rebuild HEPfit against a `bat_MPI` that reports
`chain reseeding: 1` and add:

```text
PreRunPolicy staged
SettlingSweeps 2000
ChainReseed true
ChainReseedThreshold 2
ChainReseedPatience 3
ChainReseedMaxPerChain 1
```

The chains compared are all chains without PT and the T=1 slots of the
independent ladders with PT. Every `NIterationsUpdateMax` sweeps of the
adaptive prerun, chain c is flagged when the median log likelihood of the other
chains exceeds its own by more than `ChainReseedThreshold * d`. With no exchange
to show that the chain is cut off, this gate scales with d, not sqrt(d): a lower
mode can carry comparable posterior mass only if it is wider, and a gap of
threshold*d requires every width to be larger by exp(threshold), 7.4 for the
default 2. With 155 free parameters the default gap is 310. A chain is reseeded
after `ChainReseedPatience` consecutive flagged checks in which it did not climb
by more than sqrt(d) per check, so a slowly relaxing chain is left alone. A chain
is reseeded at most `ChainReseedMaxPerChain` times. Sources rotate among the
unflagged chains. Nothing is reseeded while more than half of the chains are
flagged: a basin holding most chains is not called a trap, and BAT warns that the
run may be multimodal (with `NChains 2` the lower chain may still copy the other).
The copy includes the state and the joint proposal covariance; the chain keeps
its scale factors. After a reseed the moments of all cold chains and the saved
R-value history restart, so later R-values compare equal sample counts. With PT, the hot slots of a
repaired ladder are reseeded at later checks only with `PTReseed true`.

The staged policy with positive settling is required: a copied chain starts
correlated with its source, so legacy R-value stopping would be optimistic, and
settling gives the copies time to decorrelate before production. Prerun samples
are discarded, so production detailed balance is unaffected, but between-chain
diagnostics of a run with reseeds should be read with that correlation in mind.
The events go to `<root-prefix>_reseeds.csv` (with PT, `<root-prefix>_pt_reseeds.csv`,
shared with `PTReseed`; rows have `kind` chain or ladder and also give the
number of consecutive flagged checks). The warmup status adds `chain_reseeding`,
`chain_reseeds` and `last_chain_reseed`. `ChainReseed` is rejected with a fixed
`LoadProposal`, which has no adaptive prerun.

## Optional interval jumps (sign flips) for `flat_intervals` priors

A single interval, as in `ModelParameter CepsK 1 flat_intervals -2 2`, uses
BAT's ordinary constant prior on [−2, 2] and keeps 1 as the configured central
value. It requires no disjoint-prior support and allows the usual proposal
transforms. Interval jumps and gap filling apply only to multiple intervals.

Local moves of a parameter with multiple intervals step in the gap-free coordinate, so
they cross from one interval to another only through the joint of the two
(|c| at its lower bound for a sign-gap prior `-1.5 -0.5 0.5 1.5`). When the
likelihood is small there, chains keep their sign sectors at every temperature,
since tempering flattens only the likelihood: independent PT ladders then end
in different sectors and R-hat stays large. Rebuild HEPfit against a `bat_MPI`
that reports `BAT interval jumps for disjoint flat priors: 1` and add:

```text
IntervalJump true
IntervalJumpProbability 0.1
IntervalJumpMaxBlock 1
IntervalJumpMap mirror
```

Once per sweep, after its local moves and before replica exchange, every
replica (every ladder and temperature; prerun, settling and production)
attempts a jump with probability `IntervalJumpProbability`, in (0,1): at 1 a
symmetric two-sector target would flip sign deterministically every sweep, and
an even `NLag` would keep a single sign. A jump draws a block
size m uniformly in 1..`IntervalJumpMaxBlock`, m eligible parameters uniformly,
and for each a target interval uniformly among its other intervals within the
parameter limits; all move at once, interval k = [a_k,b_k] to j = [a_j,b_j] by

- `mirror`: x -> a_j + (w - (x - a_k)), i.e. c -> -c for [-b,-a] U [a,b];
- `translate`: x -> a_j + (x - a_k),

with w the common width. Widths may differ by a relative 1e-9 (rounding in the
`flat_intervals` values): both directions then use the smallest width, and a
point beyond it is not moved, so a jump and its reverse are exact inverses.

The jump is accepted with min(1, exp[(logL' - logL)/T + log prior' - log prior])
at the replica's temperature T. A parameter is eligible when two or more of its
intervals overlap its limits, and those must all have the same width: then the
proposal is symmetric and plain Metropolis acceptance satisfies detailed
balance. Unequal widths would need a Jacobian factor and stop the run when it is
configured (`IntervalJump: Interval jumps need intervals of equal width ...`);
so does a model without eligible parameters. The other keys require
`IntervalJump true`. The move works with or without `ParallelTempering`, with
any warmup policy and with saved or loaded proposals. `RunMinuitOnly` and
`ComputeHessianOnly` reject it, since they never sample; `--loadRun` and
`ReadPreRunData` accept it, since the main run that follows makes jumps.

`mirror` keeps |c| and is the natural sign flip when the likelihood depends on
|c| at leading order. A single flip is accepted only if the rest of the state
is compatible with the new sign; if signs are correlated, allow small blocks
(`IntervalJumpMaxBlock 2` or `3`), at the price of lower acceptance for
uncorrelated parameters. Each jump costs one likelihood evaluation, so
`IntervalJumpProbability 0.1` adds about 0.1 evaluations per sweep and replica
(a joint sweep costs one, a coordinate sweep one per free parameter).

Acceptance counts per parameter go to `<root-prefix>_pt_interval_jumps.csv`,
with or without PT (one name per ROOT prefix, so that an ordinary run tagged
`_pt` and an untagged PT run cannot share a file), rewritten every 1000 sweeps
and at the end of each phase, one row per phase, temperature slot (summed over
ladders) and eligible parameter: `phase, sweeps, parameter_index, parameter,
temperature_index, temperature, attempts, accepted, acceptance_rate,
invalid_proposals, nonfinite_evaluations, block_attempts, block_accepted`.
A parameter counts an attempt for every jump that includes it; `block_*` count
jumps of more than one parameter. A parameter whose cold acceptance stays near
zero while its hot acceptance is large has sectors with very different weights,
or a sign correlated with others (try blocks). Region changes made by jumps
count as `local` in `*_pt_region_transitions.csv`. With jumps disabled, HEPfit
removes the previous jump CSV for the same ROOT prefix when it creates the
production file. BAT also clears this file at initialization for a PT run with
diagnostics enabled and jumps disabled. With jumps enabled, BAT writes the new
statistics during warmup and production.

## Optional gap filling in hot replicas for `flat_intervals` priors

Tempering flattens only the likelihood: the gaps between `flat_intervals` stay
empty at every temperature. Local moves step over a gap in the gap-free
coordinate, and interval jumps map a point to another interval, but both move a
coefficient from one sign to the other with the rest of the state fixed. When
the only good route between two modes is through the gap (a coefficient going
through zero lets other parameters, such as couplings it multiplies, rearrange),
no replica can take it. Rebuild HEPfit against a `bat_MPI` that reports `BAT PT
gap filling for disjoint flat priors: 1` and add, with `ParallelTempering true`:

```text
PTTemperatures 1:3:10:30
PTGapFillWeights 0:0.05:0.3:1
PTGapFillParameters cHu cqq1_uu   # optional: default every eligible parameter
```

At temperature index t a filled parameter has, inside each gap between two of its
intervals, `w_t` times its density on the intervals: the replicas sample
L^(1/T_t) p(fold(x)) w_t^n(x), with n(x) the filled coordinates inside a gap and
fold(x) the point with each of them moved to the nearest interval edge. `w0` must
be 0, so the cold chains sample the true posterior and never enter a gap; the
weights lie in [0,1], do not decrease and include a positive one; there is one
per `PTTemperatures` entry and it stays with its index when `PTAdaptTemperatures`
moves the temperatures. Eligible parameters are free and have two or more
intervals within their range (unequal widths are fine); an unknown, fixed or
ineligible name stops the run when it is configured (`PTGapFill: ...`).

Hot replicas propose filled parameters in the parameter itself, so they walk
into and through the gaps; cold replicas keep the gap-free coordinate. Points
inside a gap are sent to the MPI workers with code 6, answered by
`MonteCarloEngine::LogLikelihood` alone; rank 0 adds the prior. An exchange
between indices a and b includes the factor (w_a/w_b)^(n(x_b) - n(x_a)), so a
state with n coordinates in gaps moves down from weight w_hi to w_lo with
probability about (w_lo/w_hi)^n and never reaches T = 1 before it leaves the
gaps. Every temperature samples a valid target and T = 1 the posterior, so the
weights change only how states travel. Hence:

- fill only the parameters whose sectors stay disjoint across ladders (from
  `*_pt_interval_jumps.csv`, those with no accepted flips at any temperature):
  with many filled coordinates, hot states nearly always have some in a gap and
  exchanges stall. Where the tempered likelihood is nearly flat, a coordinate
  with a flat prior filled at weight w lies in its gaps a fraction wG/(wG + W) of
  the time, with G the total width of its gaps and W that of its intervals: a
  third at w = 1 for `-1.5 -0.5 0.5 1.5`, 0.82 for a gap of 1.8 in a span of
  2.2. An informative likelihood can change this substantially;
- keep the weights small just above T = 1 and grow them to 1 at the hot end.

Prerun reseeding and interval jumps work with gap filling. A saved proposal may
hold hot positions inside gaps; loaded into a run that does not fill that gap at
that slot, they start from the nearest interval edge. Occupancy per phase and
temperature index goes to `<root-prefix>_pt_gap_fill.csv`, rewritten every 1000
sweeps and at the end of each phase: `phase, sweeps, temperature_index,
temperature, weight, replica_sweeps, sweeps_in_gap, fraction_in_gap,
mean_gap_coordinates`, summed over ladders; `sweeps_in_gap` is always 0 at index
0. The log reports the fraction per index at the end of each phase. A run with
gap filling disabled clears this file as for interval jumps. In the PT
diagnostics, `log_prior` of a hot state includes the n log w term.

## Optional proposal transforms (log, logit)

Local moves of chosen parameters can step in a transformed coordinate instead of
the parameter itself, with or without parallel tempering:

```text
ProposalTransform        logit mstar eps_d   # t = log((x - min)/(max - x))
ProposalTransform        log   gstar         # t = log x; needs min >= 0
```

Both the factorized and the multivariate proposal draw a symmetric step in t, and
the acceptance includes the Jacobian dx/dt (not tempered), so the posterior is
unchanged: every sample, histogram and statistic stays in x. The multivariate
proposal learns its covariance in t. logit moves both limits to infinity, so no
step of that parameter leaves its range, and a posterior pressed against a limit
is sampled with ordinary steps; log turns a product of positive parameters into a
sum. Each parameter is listed once. Parameters with multiple intervals (which step in
their gap-free coordinate) cannot be transformed. A proposal cache written by
`SaveProposal` records the transforms (cache version 5) and is loaded only by a
run with the same ones. `RunMinuitOnly` and `ComputeHessianOnly` reject
`ProposalTransform` because neither mode makes MCMC proposals.

For ordinary MCMC, `WritePreRunData` saves the mode and scales at full
floating-point precision. `ReadPreRunData` starts each chain at that mode.
An older file may have rounded a position onto a bound. A logit start must
lie strictly between the limits and a log start must be positive. If an old
file contains such a boundary value, use an interior starting point or a
matching proposal cache.

## Optional temperature-ladder optimization

Reinstall the updated `bat_MPI` and reconfigure/rebuild HEPfit. CMake reports
`BAT PT temperature adaptation: 1`; older BAT remains supported with this
feature disabled. Add to `MonteCarlo.conf`:

```text
PreRunPolicy staged
SettlingSweeps 2000
PrerunMaxIter 50000
NIterationsUpdateMax 1000
NIterationsPreRunFactorized 10000
PTAdaptTemperatures true
PTAdaptInterval 1000
PTAdaptRounds 4
PTAdaptDamping 0.5
SaveProposal fit_proposal.txt
```

Keep `ParallelTempering true`, `NChains` and an initial `PTTemperatures` ladder
of at least three temperatures. The four doubling pilot batches update at
sweeps 1000, 3000, 7000 and 15000; proposals then adapt on the final grid for
the rest of the prerun. Both grid and proposals are fixed during discarded
settling and production. `SmoothAdaptation` remains independently selectable.
The initial batch must include an exchange round. The last temperature update
and the joint-proposal switch must leave at least one full proposal-check
window inside `PrerunMaxIter`; invalid budgets are rejected. Positive settling
is required. `PTAdaptInterval`, `PTAdaptRounds` and `PTAdaptDamping` require
`PTAdaptTemperatures true`. Defaults are 1000, 4 and 0.5; rounds are 1..30 and
damping is finite in (0,1]. Temperature adaptation defaults to false.

This implements the communication-barrier schedule method of
[Syed et al.](https://arxiv.org/abs/1905.02939), Sections 5.1, 5.2 and 5.4,
using monotone piecewise-linear interpolation and bounded damped updates.
It preserves temperature endpoints, replica count and exchange interval.
Expected rejections are measured across neighboring pairs and independent
ladders without extra likelihood evaluations. Proposal-training moments and
covariance gain reset after each temperature update. The number of replicas,
the hottest endpoint and the path of distributions are not optimized.

`<root-prefix>_pt_temperature_adaptation.csv` records initial and updated grids,
rejection estimates on the old grid, observations, estimated barrier and damping.
Warmup status records update count, last update sweep and whether temperatures
are frozen. Streaming blocks close before grid changes, retaining their actual
temperatures; `pt_temperatures.csv` reflects the current grid. Full diagnostics
continue to assess cold production R-hat, ESS and any configured region weights.
Use cold ESS/hour and region-weight precision to compare equal-cost runs; faster
round trips alone are not a convergence criterion.

Optimized proposals store the matching ladder. For fixed reuse, remove the
staged/smooth/settling and `PTAdapt*` settings, then set:

```text
LoadProposal fit_proposal.txt
ProposalWarmup 2000
```

The same number of ladders/temperatures and the same endpoints are required.
BAT restores the optimized intermediate temperatures automatically. To tune the
proposals on this grid, set `ResumeProposalAdaptation true` and omit
`ProposalWarmup`. To also refine the grid, enable `PTAdaptTemperatures`
and configure staged warmup with positive settling. For caches saved without
ladder optimization, each configured temperature must match the cache. The MPI integration test
`HEPfit_temperature_adaptation` exercises both proposal types, diagnostic grids,
cache restoration, cold-only production output and invalid configurations.

## Hessians at chosen points

`ComputeHessianOnly` computes the Hessian of the log posterior at one point. With

```text
ComputeHessianOnly       true
HessianPoints            points.csv
```

it computes the gradient and the Hessian at every point of a CSV file instead, for
example at the best sample of each mode of an earlier run, with the same options
(`HessianTarget`, `RefineHessianSoftDirections`, ...) at every point. The file has a
header line `label,<every free parameter>`, naming each parameter once in any
order, and one physical line per point. Double quotes protect commas in labels
such as `"mode, A"`. Double a quote inside a quoted field to include it literally.
Labels must be nonempty and distinct after decoding. Quote file names that contain
spaces. Every value must lie strictly inside its range and, for `flat_intervals`,
inside one of the intervals.

After each point, HEPfit updates `HessianPointsResults<JobTag>.txt` (format
`HEPFIT_HESSIANS 1`, described at `MonteCarlo::RunHessianPoints()`). It records
the limits and prior kind of each parameter (`FLAT`, `INTERVALS` with the intervals,
or `OTHER`). Each point includes the log posterior, coordinates, gradient, Hessian
steps, status per parameter and **minus** the Hessian. Together these give the
quadratic expansion of the log posterior around the point. Flat priors contribute
no curvature inside their intervals.

Gradients use successively smaller symmetric steps until successive estimates
stop approaching each other, which happens once model noise dominates. The
closest pair must agree within `1e-4 |gradient| + 1e-3 sqrt(|curvature|)`.
Otherwise the gradient element is `nan`. Adaptive Hessian steps shrink if the
model fails at either offset. HEPfit also uses the gradient samples to
extrapolate adaptive diagonal entries. If the second difference cancels at
step `h` but is clearly resolved at `2h`, HEPfit accepts the curvature only
when the extrapolations from `(2h, h)` and `(h, h/2)` agree. Fixed steps do
not use this recovery. Check each parameter's status before using the expansion.

- `1` means the curvature was resolved. Its gradient element may still be `nan`.
- `2` means the second difference was below roundoff or model noise. The
  curvature it allows would change the log posterior by less than 0.01 across
  the prior range. Both step sizes and the roundoff floor must pass this
  check. The diagonal is zero. The gradient is estimated independently and can
  be nonzero or `nan`. For the gradient tolerance the curvature uncertainty
  replaces the unresolved curvature.
- `3` means a derivative could not be resolved, for example near a prior
  boundary. Discard the affected gradient component and Hessian row and column.
  Zero placeholders there give no information about curvature. HEPfit skips
  soft-direction refinement for this point.

If the model fails at the point itself, the run stops and the file retains
the completed points. With `CrossCheckHessian true`, the log
`HessianComputationResults<JobTag>.txt` compares the first pass at each point
with the legacy stencil before refinement. The legacy stencil must also fit
inside the prior interval.

`HEPfit_disjoint_prior` computes the Hessians at three points, two in one `mtop`
interval and one in the other, and checks that the finite-difference steps stay
inside the interval of each point, that the expansion around the first point
predicts the log posterior at the second, and that malformed files are rejected.
It also tests derivative accuracy near bounds, hard likelihood cuts, nonlinear
gradients, flat directions below roundoff, quoted labels and per-point legacy
comparisons.
