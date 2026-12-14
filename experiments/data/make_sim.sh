#!/bin/bash
# make_sim.sh -- generate the simulated inputs of the `smoke` and `small` profiles ($FP_DATA/sim-smoke, $FP_DATA/sim-small).
#   bash data/make_sim.sh smoke|small
# smoke: 200 haplotypes x 4000 sites, queries 10 and 50 haplotypes (seconds).  small: 4000 haplotypes x 100000 sites, queries 10, 100, 1000.
# Seeded: the same arguments give the same genotypes.  Needs python3 + numpy and bcftools (tools/build.sh builds one).
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
[ -x "$FP_BIN_BCFTOOLS" ] && export FP_BIN_BCFTOOLS
case ${1:-} in
  smoke) args="--haplotypes 200 --queries 50 --sites 4000 --segment 0.3 --query-sizes 10,50 --seed 42";;
  small) args="--haplotypes 4000 --queries 1000 --sites 100000 --segment 0.05 --query-sizes 10,100,1000 --seed 42";;
  *) echo "usage: $0 smoke|small" >&2; exit 2;;
esac
python3 "$HERE/simulate_panel.py" $args --outdir "$FP_DATA/sim-$1"
