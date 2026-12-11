#!/usr/bin/env bash
set -euo pipefail
data=${RICE_DATA:-../rice-data}
panel=${1:-full}
ne=${2:-10000}
tag=${3:-}
prefix="work/beagle-$panel-$ne${tag:+-$tag}"
ref="work/reference-$panel.vcf.gz"
if [[ ! -f work/beagle.jar ]]; then
    curl -fLsS https://faculty.washington.edu/browning/beagle/beagle.27Feb25.75f.jar -o work/beagle.jar
fi
echo '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70  work/beagle.jar' | sha256sum -c
if [[ ! -f "$ref" ]]; then
    select="^work/exclude.txt"
    if [[ "$panel" != full ]]; then select="work/$panel.txt"; fi
    bcftools view -r 2:364-147132 -S "$select" -Ou "$data/chr_2.conca.bcf" |
        bcftools annotate -x 'INFO,^FORMAT/GT' -Oz -o "$ref.partial"
    mv "$ref.partial" "$ref"
fi
/usr/bin/time -v -o "$prefix.time" java -Xmx5g -jar work/beagle.jar \
    ref="$ref" gt="work/targets${tag:+-$tag}.vcf.gz" out="$prefix" ne="$ne" \
    nthreads=2 seed=73 gp=true
