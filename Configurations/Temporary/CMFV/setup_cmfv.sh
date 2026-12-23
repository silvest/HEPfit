#!/bin/bash
# Assemble a run directory for the CMFV fit: the UTfit Winter27/Current configuration of this repository with the
# model CMFV, plus the files of this directory.
#   Configurations/Temporary/CMFV/setup_cmfv.sh <output dir> [--zdom] [--smlike] [--predictions] [--fix-irrelevant] [--sm]
#                                               [--epsprime] [--dE LO:HI] [--dms-param] [--dmd-param] [--range NAME LO:HI ...]
#   (default) all five shifts dS (Ftt), dX, dY, dZ, dC7 free, rare-decay measurements in the likelihood
#   --zdom        Z0-penguin dominance, dX = dY = dZ = dC (flag CMFV_ZPenguinDominance; dC is CMFV_dX, on the
#                 overlap [-3, 1.5] of the dX, dY, dZ ranges; CMFV_dY and CMFV_dZ are fixed and ignored)
#   --smlike      only the SM-like solution, no flipped sign: dX > -2, dY > -0.95, dC7 < 0.5; with --zdom, dC > -0.95
#   --predictions rare decays as noMCMC predictions only (likelihood computed outside HEPfit)
#   --sm          SM predictions: all shifts fixed to 0, rare decays computed but not in the likelihood (noMCMC
#                 weight), theory factors sampled
#   --fix-irrelevant  hold the parameters of irrelevant_parameters.list at their central values (they enter neither the
#                 likelihood nor the predictions; fewer sampled dimensions); with --epsprime the K -> pi pi inputs
#                 (lines tagged epsprime) stay free
#   --epsprime    eps'/eps in the likelihood, as in the UTfit configuration (16.6 +- 3.3 x 10^-4, experiment and theory);
#                 the shifts of X, Y, Z (and E) enter through the K -> pi pi matching (CMFVMatching::CMK)
#   --dms-param   Delta M_s parametrization (flag CMFV_DMsParametrization): the theory value of Delta M_s, CMFV_DMsTh,
#                 is sampled (flat, measurement +- 50 sigma) and BBs1 is derived from it; BBs1 is fixed as a
#                 parameter and its lattice prior is put on the derived value (Observable BBs1); the Jacobian is in
#                 the model. The derived Gaussian weight has no hard five-sigma cutoff.
#   --dmd-param   Delta M_d parametrization (flag CMFV_DMdParametrization): the theory value of Delta M_d, CMFV_DMdTh,
#                 is sampled (flat, measurement +- 50 sigma) and BBsoBBd is derived from it; BBsoBBd is fixed as a
#                 parameter and its lattice prior is put on the derived value (Observable BBsoBBd); the Jacobian is in
#                 the model. The derived Gaussian weight has no hard five-sigma cutoff.
#   --range NAME LO:HI  set the flat prior of a free shift to [LO, HI] with finite LO < HI, applied last
#                 (repeatable): one sign region of the free fit per run, e.g.
#                 --range CMFV_dX -6:-2 --range CMFV_dY -3:-0.95 --range CMFV_dC7 -0.6:0.5
#   --dE LO:HI    shift of the gluon-penguin function E free with a flat prior on [LO, HI] (CMFV_dE, default 0;
#                 E0(x_t) ~ 0.26 in the SM); it enters only K -> pi pi
# then: cd <output dir> && mpirun -n <N> analysis StandardModel.conf MonteCarlo_PT.conf
set -e
HERE=$(cd $(dirname $0) && pwd); HF=$(cd $HERE/../../.. && pwd)
OUT=$1; shift || true
[ -n "$OUT" ] || { sed -n 2,10p $0; exit 1; }
fail() { echo "$*" >&2; exit 1; }

# Store the midpoint and half-width with enough digits to round-trip through HEPfit.
flat_prior() {
  local number='[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?'
  [[ $1 =~ ^$number:$number$ ]] || return 1
  LC_ALL=C awk -v lo="${1%:*}" -v hi="${1#*:}" -v allow_fixed="${2:-0}" 'BEGIN {
    # A valid decimal such as 1e999 can overflow during conversion.
    if (tolower(sprintf("%g %g", lo, hi)) ~ /inf|nan/) exit 1
    # Presets and --dE also support a fixed value. --range always requires a free shift.
    if (allow_fixed && lo == hi) { printf "%.17g 0. 0", lo; exit }
    # Halve first to avoid overflow. Both endpoints must remain distinct from the midpoint.
    mid = lo / 2 + hi / 2
    half = hi / 2 - lo / 2
    if (!(lo < mid && mid < hi && mid - half < mid && mid < mid + half)) exit 1
    printf "%.17g 0. %.17g", mid, half
  }'
}

ZDOM=0; SMLIKE=0; PRED=0; FIXIRR=0; SM=0; EPSP=0; DE=""; DMSP=0; DMDP=0; RANGES=()
while [ $# -gt 0 ]; do
  a=$1
  case $a in
    --epsprime) EPSP=1 ;;
    --dms-param) DMSP=1 ;;
    --dmd-param) DMDP=1 ;;
    --range)
      [ $# -ge 3 ] || fail "usage: --range NAME LO:HI"
      case $2 in
        Ftt|CMFV_dX|CMFV_dY|CMFV_dZ|CMFV_dC7|CMFV_dE) ;;
        *) fail "--range: unknown CMFV shift '$2'" ;;
      esac
      prior=$(flat_prior "$3") || fail "--range $2: expected finite LO:HI with LO < HI, got '$3'"
      RANGES+=("$2 $prior")
      shift 2 ;;
    --dE) DE=$(flat_prior "$2" 1) || fail "--dE: expected finite LO:HI with LO <= HI"; shift ;;
    --zdom) ZDOM=1 ;;
    --smlike) SMLIKE=1 ;;
    --predictions) PRED=1 ;;
    --fix-irrelevant) FIXIRR=1 ;;
    --sm) SM=1 ;;
    *) echo "unknown option $a"; exit 1 ;;
  esac
  shift
done
# Check the final mode before touching the run directory, regardless of option order.
if [ "$DMSP" = 1 ] && [ "$SM" = 1 ]; then fail "--dms-param needs Ftt free (not with --sm)"; fi
for r in "${RANGES[@]}"; do
  n=${r%% *}
  [ "$SM" = 0 ] || fail "--range $n: all shifts are fixed by --sm"
  case $n in
    CMFV_dY|CMFV_dZ) [ "$ZDOM" = 0 ] || fail "--range $n: use CMFV_dX for the common shift with --zdom" ;;
    CMFV_dE) [[ -n $DE && ${DE##* } != 0 ]] || fail "--range CMFV_dE requires a free shift with --dE" ;;
  esac
done
mkdir -p "$OUT"
cp -r "$HF/Configurations/Temporary/UTFit/Winter27/Current/." "$OUT/"
cd "$OUT"
rm -f generateConf.sh run_*.sh submit_job*.sh NPDF2.conf NPWC*.conf UTfit_NP.conf
cp $HERE/*.conf .
# B -> K(*) form factors: the dedicated B -> K nu nu configuration when available (cubic DM expansion)
FF=$HF/Configurations/Temporary/BKnunu/SM/FormFactors_DM.conf
[ -f $FF ] && cp $FF FormFactors_DM.conf
sed -i '1s/^StandardModel\s*$/CMFV/' StandardModel.conf
grep -qE '^\s*ModelFlag\s+FlagMtPole\s+true' *.conf || sed -i '1a ModelFlag       FlagMtPole              true' StandardModel.conf
# cubic DM form-factor parameters: only if MPll needs them and the configuration does not define them
if grep -q b_3_fplus $HF/Flavour/src/MPll.cpp && ! grep -qhE '^\s*ModelParameter\s+b_3_fplus\s' $(ls *.conf | grep -v cubic_placeholder); then
  echo "NOTE: using FormFactors_DM_cubic_placeholder.conf (b_3 = 0)"
else rm -f FormFactors_DM_cubic_placeholder.conf; fi
# extra parameters already defined by UTfit
for p in $(grep -oE '^ModelParameter\s+\S+' Flavour_extra.conf | awk '{print $2}'); do
  grep -q -E "^ModelParameter\s+$p\s" SM_parameters.conf Flavour.conf UTfit.conf UTfit_SM.conf && sed -i -E "/^ModelParameter\s+$p\s/d" Flavour_extra.conf
done
if [ $PRED = 1 ]; then
  mv Observables_CMFV_predictions.conf Observables_CMFV.conf
  sed -i -E '/^ModelParameter\s+CMFV_r_/d' CMFV.conf
else rm -f Observables_CMFV_predictions.conf; fi
# Only preset names and the literal shift names validated above reach this replacement.
set_prior() {
  grep -qE "^ModelParameter\s+$1\s" CMFV.conf || fail "Missing shift $1 in CMFV.conf"
  sed -i -E "s/^(ModelParameter\s+$1\s+).*/\1$2/" CMFV.conf
}
setflat() {
  local prior
  prior=$(flat_prior "$2:$3" 1)
  set_prior "$1" "$prior"
}
if [ $ZDOM = 1 ]; then
  setflat CMFV_dX -3 1.5; setflat CMFV_dY 0 0; setflat CMFV_dZ 0 0
  echo "ModelFlag       CMFV_ZPenguinDominance  true" >> CMFV.conf
  if [ $SMLIKE = 1 ]; then setflat CMFV_dX -0.95 1.5; fi
elif [ $SMLIKE = 1 ]; then
  setflat CMFV_dX -2 3; setflat CMFV_dY -0.95 1.5
fi
if [ $SMLIKE = 1 ]; then setflat CMFV_dC7 -0.6 0.5; fi
if [ -n "$DE" ]; then
  grep -qE '^ModelParameter\s+CMFV_dE\s' CMFV.conf || sed -i -E '/^ModelParameter\s+CMFV_dC7\s/a ModelParameter  CMFV_dE     0.     0.   0.' CMFV.conf
  set_prior CMFV_dE "$DE"
fi
for r in "${RANGES[@]}"; do
  set_prior "${r%% *}" "${r#* }"
done
if [ $DMSP = 1 ]; then
  read B EB <<< "$(awk '$1=="ModelParameter" && $2=="BBs1" {print $3, $4}' UTfit.conf)"
  read M EM <<< "$(awk '$1=="Observable" && $2=="Dms" {for (i=1; i<=NF; i++) if ($i=="weight") print $(i+1), $(i+2)}' UTfit.conf)"
  [ -n "$B" ] && [ -n "$EB" ] && [ -n "$M" ] && [ -n "$EM" ] || { echo "--dms-param: BBs1 or Dms not found in UTfit.conf"; exit 1; }
  sed -i -E "s/^(ModelParameter\s+BBs1\s+)\S+\s+\S+\s+\S+/\1$B   0.   0./" UTfit.conf
  sed -i -E "s/^(Observable\s+BBs1\s+BBs1\s+.*)noMCMC\s+noweight.*/\1MCMC weight $B  $EB  0./" UTfit.conf
  grep -E '^Observable\s+BBs1\s' UTfit.conf | grep -qw MCMC || { echo "--dms-param: failed to put the BBs1 prior on the derived value"; exit 1; }
  echo "ModelFlag       CMFV_DMsParametrization true" >> CMFV.conf
  echo "ModelParameter  CMFV_DMsTh  $M  0.  $(awk -v e=$EM 'BEGIN{print 50 * e}')" >> CMFV.conf
fi
if [ $DMDP = 1 ]; then
  read B EB <<< "$(awk '$1=="ModelParameter" && $2=="BBsoBBd" {print $3, $4}' UTfit.conf)"
  read M EM <<< "$(awk '$1=="Observable" && $2=="Dmd" {for (i=1; i<=NF; i++) if ($i=="weight") print $(i+1), $(i+2)}' UTfit.conf)"
  [ -n "$B" ] && [ -n "$EB" ] && [ -n "$M" ] && [ -n "$EM" ] || { echo "--dmd-param: BBsoBBd or Dmd not found in UTfit.conf"; exit 1; }
  sed -i -E "s/^(ModelParameter\s+BBsoBBd\s+)\S+\s+\S+\s+\S+/\1$B   0.   0./" UTfit.conf
  sed -i -E "s/^(Observable\s+BBsoBBd\s+BBsoBBd\s+.*)noMCMC\s+noweight.*/\1MCMC weight $B  $EB  0./" UTfit.conf
  grep -E '^Observable\s+BBsoBBd\s' UTfit.conf | grep -qw MCMC || { echo "--dmd-param: failed to put the BBsoBBd prior on the derived value"; exit 1; }
  echo "ModelFlag       CMFV_DMdParametrization true" >> CMFV.conf
  echo "ModelParameter  CMFV_DMdTh  $M  0.  $(awk -v e=$EM 'BEGIN{print 50 * e}')" >> CMFV.conf
fi
if [ $SM = 1 ]; then
  for p in Ftt CMFV_dX CMFV_dY CMFV_dZ CMFV_dC7; do setflat $p 0 0; done
  [ -n "$DE" ] && setflat CMFV_dE 0 0
  sed -i -E 's/\bMCMC(\s+)weight/noMCMC\1weight/' Observables_CMFV.conf
fi
if [ $FIXIRR = 1 ]; then
python3 - $HERE/irrelevant_parameters.list $EPSP *.conf <<'PYEOF'
# zero the widths of the listed parameters; replace the listed CorrelatedGaussianParameters blocks by fixed parameters.
# With eps'/eps (argument 2 = 1) the lines tagged "epsprime" are relevant and skipped.
import re, sys
names, blocks = set(), set()
epsp = sys.argv[2] == "1"
for line in open(sys.argv[1]):
    t = line.split("#")[0].split()
    if t and t[0] == "epsprime":
        if epsp:
            continue
        t = t[1:]
    if t and t[0] == "block":
        blocks.add(t[1])
    else:
        names.update(t)
done = set()
for path in sys.argv[3:]:
    out, skip = [], 0
    lines = open(path).read().split("\n")
    i = 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) >= 3 and t[0] == "CorrelatedGaussianParameters" and t[1] in blocks:
            n = int(t[2])
            out.append(f"# block {t[1]} fixed at its central values (setup_cmfv.sh --fix-irrelevant)")
            for m in lines[i + 1:i + 1 + n]:
                mt = m.split()
                out.append(f"ModelParameter  {mt[1]}  {mt[2]}  0.  0.")
            done.add(t[1])
            i += 1 + 2 * n          # members and correlation rows
            continue
        if len(t) >= 5 and t[0] == "ModelParameter" and t[1] in names:
            out.append(f"ModelParameter  {t[1]}  {t[2]}  0.  0.")
            done.add(t[1])
        else:
            out.append(lines[i])
        i += 1
    open(path, "w").write("\n".join(out))
missing = (names | blocks) - done
if missing:
    sys.exit("--fix-irrelevant: not found in the configuration: " + " ".join(sorted(missing)))
print(f"fixed {len(done & names)} parameters and {len(done & blocks)} blocks")
PYEOF
fi
for f in Flags_bsll.conf CMFV.conf Flavour_extra.conf FormFactors_DM.conf FormFactors_DM_cubic_placeholder.conf h_lambda.conf Observables_CMFV.conf; do
  [ -f $f ] && { grep -q "IncludeFile $f" StandardModel.conf || echo "IncludeFile $f" >> StandardModel.conf; }
done
# B_s -> mu mu: our average of the LHCb Run 1-3, CMS and ATLAS results enters through Observables_CMFV.conf instead of
# the UTfit one; eps'/eps only with --epsprime (as UTfit; with --sm a prediction, like the rare decays)
OFF="BRbar_Bsmumu"; [ $EPSP = 1 ] && [ $SM = 0 ] || OFF="EpsilonP_O_Epsilon|BRbar_Bsmumu"
sed -i -E "s/^(\s*Observable\s+($OFF)\s.*)\bMCMC(\s+)weight/\1noMCMC\3weight/" UTfit_SM.conf
grep -E "^\s*Observable\s+($OFF)\s" UTfit_SM.conf | grep -q -w MCMC && { echo "failed to disable $OFF"; exit 1; }
if [ $EPSP = 1 ] && [ $SM = 0 ]; then
  grep -E '^\s*Observable\s+EpsilonP_O_Epsilon\s' UTfit_SM.conf | grep -qw MCMC || { echo "eps'/eps not in the likelihood"; exit 1; }
fi
echo "CMFV configuration written to $OUT"
