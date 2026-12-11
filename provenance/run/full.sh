#!/usr/bin/env bash
set -euo pipefail
export ZARR_ARRAY__WRITE_EMPTY_CHUNKS=True
cd "$(dirname "$0")/.."
while [[ ! -s run/arm.bcf.csi ]]; do sleep 15; done
if [[ ! -d chr2_short_arm.vcz ]]; then
    [[ "$(bcftools index -n run/arm.bcf)" == 1001156 ]]
    date -u
    /usr/bin/time -v -o run/conversion.time ../tskit-dev/tsinfer/.venv/bin/python -m bio2zarr vcf2zarr convert -Q -v -p 3 -w 1000 --zarr-format 2 run/arm.bcf run/arm.partial.vcz
    mv run/arm.partial.vcz chr2_short_arm.vcz
fi
/usr/bin/time -v -o run/inference.time .venv/bin/python -u run/infer.py
