#!/bin/bash
# Assemble a fresh UTfit Winter27 run directory. The source configurations stay unchanged.
set -eu
usage() {
  echo "Usage: $0 NEW_DIR [--classic | --dms-param --dmd-param --epsilonk-param] [--signed]"
  echo "Select any subset of the three coordinates. The default enables all three."
  echo "Use --signed for B amplitudes with interfering operators."
}
if [[ ${1:-} == --help ]]; then usage; exit 0; fi
if [[ $# == 0 || $1 == -* ]]; then usage >&2; exit 1; fi
here=$(cd "$(dirname "$0")" && pwd)
source_dir="$here/Winter27/Current"
out=$1
shift
dms=0; dmd=0; eps=0; signed=0; classic=0
for arg in "$@"; do
  case $arg in
    --classic) classic=1 ;;
    --dms-param) dms=1 ;;
    --dmd-param) dmd=1 ;;
    --epsilonk-param) eps=1 ;;
    --signed) signed=1 ;;
    *) usage >&2; exit 1 ;;
  esac
done
if (( classic )); then
  if (( dms || dmd || eps || signed )); then
    echo "--classic cannot be combined with mixing options" >&2; exit 1
  fi
elif (( ! (dms || dmd || eps) )); then
  dms=1; dmd=1; eps=1
fi
if (( signed && ! (dms || dmd) )); then
  echo "--signed requires a B mixing coordinate" >&2; exit 1
fi

# Refuse to overwrite an existing fit or to modify the source directory.
mkdir -- "$out"
cp -R "$source_dir"/*.conf "$source_dir"/input "$source_dir"/VcbVub_Winter27.txt "$out/"
cd "$out"
if (( ! classic )); then
  LC_ALL=C awk -v dms="$dms" -v dmd="$dmd" -v eps="$eps" -v signed="$signed" \
    -f "$here/mixing_inputs.awk" UTfit.conf > UTfit.new
  mv UTfit.new UTfit.conf
fi
if (( eps )); then
  # The NPDF2 CepsK factor multiplies the BK1 slope. Keep the original flat
  # support but start at the SM value, since BK1 cannot be inferred at zero.
  LC_ALL=C awk '
    $1 == "ModelParameter" && $2 == "CepsK" {
      if (++count != 1 || $3 != 0 || $4 != 0 || $5 != 2) exit 1
      print "ModelParameter  CepsK  1.  flat_intervals  -2.  2."
      next
    }
    { print }
    END { if (!count) exit 1 }
  ' NPDF2.conf > NPDF2.new || { echo "Unexpected CepsK prior in NPDF2.conf" >&2; exit 1; }
  mv NPDF2.new NPDF2.conf
fi
echo "UTfit configuration written to $out"
if (( (dms || dmd) && ! signed )); then
  echo "WARNING: Before varying additional B mixing operators in NPWC or NPWC_NMFV,"
  echo "generate a run with --signed to cover both signs of the mixing amplitudes."
fi
