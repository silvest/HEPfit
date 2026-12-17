# CMFV fit

Constrained Minimal Flavour Violation: new physics enters only as real shifts of the gauge-independent master
functions, `Ftt` (dS), `CMFV_dX`, `CMFV_dY`, `CMFV_dZ` and `CMFV_dC7` (model `CMFV`, see
`FlavourWilsonCoefficient/src/CMFV.h`). The likelihood is the UTfit Winter27/Current one plus the rare decays of
`Observables_CMFV.conf`:

| Observable | Measurement | Likelihood |
|---|---|---|
| BR(B -> Xs gamma), E > 1.6 GeV | 3.49 +- 0.19 (1e-4), HFLAV | Gaussian, times CMFV_r_bsg |
| BR(B -> Xs l l), [1, 6] GeV^2 | BaBar 1.60 +- 0.46, Belle 1.49 +- 0.63 (1e-6) | one Gaussian (their product), times CMFV_r_bsll |
| BR(Bs -> mu mu), BR(B0 -> mu mu) | 3.40 -0.23 +0.25 (1e-9), 0.85 -0.32 +0.34 (1e-10) | split Gaussians, times CMFV_r_Bmumu |
| BR(K+ -> pi+ nu nu) | 9.6 -1.8 +1.9 (1e-11), NA62 | split Gaussian |
| BR(KL -> pi0 nu nu) | < 2.2e-9 at 90% CL, KOTO | Gaussian at 0, sigma = limit / 1.645 |
| BR(B+ -> K+ nu nu) | 2.3 +- 0.7 (1e-5), Belle II | Gaussian (short distance) |
| BR(B0 -> K*0 nu nu) | < 1.8e-5 at 90% CL, Belle | Gaussian at 0, sigma = limit / 1.645 |

`CMFV_r_bsg`, `CMFV_r_bsll`, `CMFV_r_Bmumu` are multiplicative theory-uncertainty factors with Gaussian priors of
4.2%, 6.7% and 1.5% (`CMFV.conf`), applied through theory names of the form `<parameter>*<observable>`. The B_q ->
mu mu values are an average of the LHCb Run 1-3, CMS and ATLAS results, which replaces the UTfit Bs -> mu mu input.
eps'/eps is off by default; with `--epsprime` it enters the likelihood, and the shifts of X, Y, Z (and E with `--dE`) reach it through the K -> pi pi matching.

## Run directories

```sh
Configurations/Temporary/CMFV/setup_cmfv.sh <dir> [--zdom] [--smlike] [--predictions] [--fix-irrelevant] [--sm] [--epsprime] [--dE LO:HI] [--dms-param] [--dmd-param] [--range NAME LO:HI ...]
cd <dir> && mpirun -n <N> analysis StandardModel.conf MonteCarlo_PT.conf
```

| Option | Fit |
|---|---|
| (none) | all five shifts free on dS [-2, 4], dX [-6, 3], dY [-3, 1.5], dZ [-4, 4], dC7 [-0.6, 1.5] |
| `--smlike` | only the SM-like solution (no flipped sign of X, Y, C7): dX > -2, dY > -0.95, dC7 < 0.5 |
| `--zdom` | Z0-penguin dominance, dX = dY = dZ = dC (flag CMFV_ZPenguinDominance), dC = CMFV_dX in [-3, 1.5] |
| `--zdom --smlike` | Z0-penguin dominance, SM-like solution: dC in [-0.95, 1.5], dC7 < 0.5 |
| `--predictions` | rare decays as noMCMC predictions only (for a likelihood computed outside HEPfit) |
| `--fix-irrelevant` | hold the parameters of `irrelevant_parameters.list` at their central values (they enter neither the likelihood nor the predictions): 71 sampled parameters instead of 145 in the free fit (without `--epsprime`) |
| `--sm` | SM: all shifts (Ftt, CMFV_dX/dY/dZ/dC7) fixed to zero and the rare-decay measurements as noMCMC predictions, so that only the UTfit inputs and the theory factors are constrained: SM predictions of the rare decays |
| `--epsprime` | eps'/eps in the likelihood as in the UTfit configuration (16.6 ± 3.3 ×10⁻⁴); the shifts of X, Y, Z enter the K → ππ matching (`CMFVMatching::CMK`). With `--fix-irrelevant` the K → ππ inputs stay free: 111 sampled parameters |
| `--dE LO:HI` | shift of the gluon-penguin function E (`CMFV_dE`, flat on [LO, HI]; E0(x_t) ≈ 0.26 in the SM); it enters only K → ππ. eps'/eps then constrains mainly dE + 4.86 dZ (±1.26 in dE per sigma), so dE follows dZ: use a range that contains the image of the dZ range, e.g. `--dE -30:30`, so that the prior contains the 3 sigma range of the posterior |
| `--dms-param` | Delta M_s parametrization (model flag `CMFV_DMsParametrization`): the theory value of Delta M_s (`CMFV_DMsTh`, flat on the measurement ± 50 σ) is sampled instead of the bag parameter `BBs1`, which the model derives from it (Delta M_s is linear in `BBs1` in CMFV; `BBs1` = `CMFV_DMsTh` / Delta M_s(`BBs1` = 1)). `BBs1` is fixed as a parameter, its lattice prior is put on the derived value (`Observable BBs1 ... MCMC weight`), and the Jacobian is added by the model (`getLogPriorCorrection`). The posterior is unchanged; the degeneracy between `Ftt` and f_Bs² B_Bs along the Delta M_s constraint (0.03%) is removed from the sampled coordinates |
| `--dmd-param` | Delta M_d parametrization (model flag `CMFV_DMdParametrization`), the same construction for Delta M_d: its theory value (`CMFV_DMdTh`, flat on the measurement ± 50 σ) is sampled instead of `BBsoBBd`; the model derives the leading B_d bag parameter, `BBd1` = `CMFV_DMdTh` / Delta M_d(`BBd1` = 1), and `BBsoBBd` = `BBs1`/`BBd1`. `BBsoBBd` is fixed as a parameter, its lattice prior is put on the derived value (`Observable BBsoBBd ... MCMC weight`), and the Jacobian (`BBsoBBd`/`CMFV_DMdTh` at fixed `BBs1`) is added by the model. The posterior is unchanged; the degeneracy between B_Bs/B_Bd and the CKM parameters along the Delta M_d constraint (0.4%) is removed from the sampled coordinates. Can be combined with `--dms-param` |
| `--range NAME LO:HI` | restrict the flat prior of the shift NAME (`Ftt`, `CMFV_dX`, ...) to [LO, HI], applied after the other options (repeatable): one sign region of the free fit per run, e.g. `--range CMFV_dX -6:-2 --range CMFV_dY -3:-0.95 --range CMFV_dC7 -0.6:0.5` |

The free fit has separated sign-flipped solutions of X, Y and C7 (C7 together with C9), hence parallel tempering:
`MonteCarlo_PT.conf` is a starting point (4 ladders x 6 temperatures, pilot length). Check the mixing between
solutions with `bat_MPI/diagnostics/analyze_mcmc.py --regions`, with regions split at dX = -2, dY = -0.95 and
dC7 = 0.5. Along the Delta M_s constraint (dS against B_Bs, f_Bs and the CKM factors) an ordinary run of the
Delta S sector needed ~1e6 iterations to converge.

Cost: one likelihood evaluation takes about 0.6 s (lxplus, one core), almost all of it BR(B -> Xs l l); the other
rare decays take 1-3 ms each.

ROOT prints "Illegal data type" for UTfit parameters such as BK(1/2)1 when writing the chains: their names are not
valid branch names, so they are missing from the parameter tree; the fit is not affected.

## Validation

On random points, the rare-decay log-likelihood computed here equals the one of an independent implementation
(MFVfit, used for the nested-sampling fits) up to the Gaussian normalisation constant, with and without the
theory factors (spread 5e-9, from the 10-digit combined B -> Xs l l measurement). With CMFV_ZPenguinDominance the
predictions are identical to those with dY = dZ = dX set explicitly. The CMFV responses BR(shift)/BR(SM) agree with the validated earlier version of the
model to 0.07-0.3%.
