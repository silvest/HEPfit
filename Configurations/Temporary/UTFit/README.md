# Winter27 mixing fits

From the repository root, create a new run directory with all three mixing coordinates and a matching
classic fit for comparison.

```sh
bash Configurations/Temporary/UTFit/setup_mixing.sh fit-mixing
bash Configurations/Temporary/UTFit/setup_mixing.sh fit-classic --classic
(cd fit-mixing && analysis StandardModel.conf MonteCarlo.conf)
```

The script copies the configuration files and inputs from `Winter27/Current`. It leaves existing runs and
the original inputs untouched. The generated `UTfit.conf` is shared by `StandardModel.conf`, `NPDF2.conf`,
`NPWC.conf` and `NPWC_NMFV.conf`. The latter two keep their original Wilson coefficients fixed until you
choose which ones to vary.

Pass one or more options to enable only the selected coordinates. For example, use
`--dms-param --dmd-param` to keep sampling `BK1` directly. Without any selection the generator enables
all three. Use `--classic` to sample all three original inputs. HEPfit itself keeps each flag off by default.

| Option | Model flag | Sampled coordinate | Derived lattice quantity |
|---|---|---|---|
| `--dms-param` | `DMsParametrization` | `DMsTh` | `BBs1` |
| `--dmd-param` | `DMdParametrization` | `DMdTh` | `BBsoBBd` = B_s / B_d |
| `--epsilonk-param` | `EpsilonKParametrization` | `EpsilonKTh` | `BK1` |

For each selected coordinate the generator fixes the bag input, moves its Gaussian lattice constraint to
the derived observable and retains the experimental measurement exactly once. HEPfit includes the Jacobian.
The derived weights have Gaussian tails beyond the classic five-sigma BAT limits. The same setup works with
`FlagCsi false` in a custom model if its lattice inputs are independent Gaussians. A correlated lattice
distribution must instead be evaluated jointly on the reconstructed quantities.

## Signed B mixing amplitudes

In the SM and CMFV with a single operator and a positive bag parameter, the B coordinates coincide with
the theoretical mass differences. Their default flat ranges are the measured values ± 50 experimental
standard deviations. The kaon coordinate is the signed prediction for ε_K with the same window convention.

When other operators interfere, the B coordinate is the signed projection of the mixing amplitude along
the coefficient of the leading bag parameter. Two different signs can give the same physical mass difference.
The likelihood always uses the physical `DmBs` and `DmBd` predictions. Use `--signed` whenever interference
is possible, even if you expect only one sign to matter.

```sh
bash Configurations/Temporary/UTFit/setup_mixing.sh fit-wilson --signed
```

For each selected B coordinate, `--signed` uses a single `flat_intervals` range [−M − 50σ, M + 50σ].
The measurement M remains the starting point. This keeps both signs available and avoids initializing at
zero. With `--epsilonk-param`, the generated `NPDF2.conf` also uses a single interval to start `CepsK`
at its SM value of 1 while preserving its flat support [−2, 2]. The original initial value of zero makes
the slope of ε_K with respect to `BK1` vanish.

The supplied `MCMCInitialPosition Center` uses each configured `flat_intervals` starting value. For
custom models use valid initial inputs with nonzero slopes and positive derived bag parameters.
The broad signed range can slow exploration. Keep the factorized warmup in the supplied
`MonteCarlo.conf` so BAT can learn the narrow proposal widths before switching to multivariate
proposals. Check that the chains move, then check occupation of both signs, convergence and
effective sample sizes before interpreting the fit.

A run without `--signed` in which other operators contribute prints a warning once per rank and
coordinate. The range of the coordinate then excludes part of the points that reproduce the measured mass
difference. Generate the run again with `--signed`.

For models with different CKM conventions, apply the three flags to the model's own inputs.
For example, the `NPSMEFTd6General` family requires Wolfenstein inputs. The Winter27 template
uses `V_ud`, `V_cb`, `V_ub` and `gamma` and is specific to the models listed above.

## Transformation and weights

For either B meson, write the complex amplitude as `M21 = a B + b`, where `a` multiplies the leading
bag parameter and `b` contains the other operators. At fixed remaining parameters the sampled coordinate
is `u = 2 C (|a| B + Re(conj(a) b) / |a|)`. Its derivative is `D = 2 C |a|`, including the model's
`CBs` or `CBd` factor. This stays invertible at the minimum of the physical mass `2 C |M21|`.
For kaons the complete signed prediction is `EpsilonKTh = aK BK1 + bK`.

The inverse Jacobian is triangular. Multiply the factors for the enabled coordinates only.

| Coordinate | Factor |
|---|---|
| `DMsTh` | `1 / Ds` |
| `DMdTh` | `BBs1 / (BBd1² Dd)` because the input ratio is `BBs1 / BBd1` |
| `EpsilonKTh` | `1 / abs(aK)` |

The engine adds the log of this product once to the log likelihood. With parallel tempering the lattice
weights and the Jacobian are tempered along with the measurements. The cold posterior agrees with the
classic one on their common support up to constant prior normalizations after changing variables.
Hot chains and evidence normalizations can differ. The mass and kaon ranges are numerical sampling limits.

The sampler rejects singular inversions and nonpositive derived bag parameters. Use `--classic` for
random prior event generation with `analysis --noMC --it N`. That mode stops on an invalid draw and
its per-observable weights do not include the Jacobian.

## Evidences and Bayes factors

Each sampled coordinate has a normalized flat prior of width `R_i`. After changing variables, these
priors shift the log density by `−Σ_i ln R_i` wherever both fits have support. **Only when the fits
integrate over the same physical region** does this give the evidence relation

`ln Z(mixing) = ln Z(classic) − Σ_i ln R_i`

The relation is approximate if the excluded regions carry negligible integrated weight. In the classic
fit BAT limits each Gaussian lattice input to ±5σ. The derived lattice weights intentionally retain
their Gaussian tails, subject to positivity and the chosen mixing ranges. Adding `Σ_i ln R_i` removes
the flat prior factors but cannot recover weight excluded by either fit. For example, with the other SM
inputs fixed in the test below, the classic `BK1` range contains only about `9.4 × 10⁻¹²` of the kaon
integral in the mixing fit. This fraction is specific to those fixed inputs.

For Bayes factors use the same coordinates and ranges in both models so the width factors cancel.
Generate the SM reference with `--signed` too when the new-physics fit needs it. The SM rejects negative
values. The width is 100σ by default and 2 (M + 50σ) for a signed B coordinate. For Δm_s the change
from 0.6 to 36.1 shifts the log density by about −4.1, and for Δm_d the change from 0.19 to 1.20 shifts
it by about −1.8. Check that the ranges cover the relevant support in each model, for example by
widening them and comparing the width-corrected evidences.

## Models with their own Update()

A model whose `Update()` does not call `StandardModel::Update()` has to end it with
`return PostUpdate() && updateMixingParameters();`. Without this call the coordinate would be sampled with no
effect while the bag parameter keeps its fixed value. `Init()` throws in this case if one of the flags is on.

## Configuration tests

Run `python3 Configurations/Temporary/UTFit/test_setup_mixing.py` from the repository root. The test
generates every subset, checks the priors and measurements, and exercises the CMFV aliases without a build.

With an MPI-enabled analysis executable, NumPy and uproot, run the following end-to-end check.

```sh
python3 Configurations/Temporary/UTFit/test_mixing_chains.py --analysis build/Analysis/analysis
```

It fixes the unrelated inputs and compares the stored log posterior at each sample against the six
Gaussian densities and the analytic Jacobian. It covers classic and transformed SM fits and a signed
NPDF2 fit. It also integrates the fixed-input SM kaon factor by quadrature on the common and full
sampling ranges. The test does not run BAT's evidence estimators.

Enable `HEPFIT_BUILD_MODEL_TESTS` at CMake configuration time and run
`ctest -R HEPfit_mixingCoordinates` in the build directory to test the complex interference solutions.
