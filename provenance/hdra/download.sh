#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
fetch() {
    local url=$1 digest=$2 name
    name=${url##*/}
    if [[ ! -f "$name" ]]; then
        curl -fL --retry 4 -C - "$url" -o "$name.part"
        echo "$digest  $name.part" | sha256sum -c
        mv "$name.part" "$name"
    else
        echo "$digest  $name" | sha256sum -c
    fi
}
fetch https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71553/suppl/GSE71553_Matrix.csv.gz 040a84f91b60161b9ac05a23bab0514980317644490fc0495c50a11a49dc9051
fetch https://www.ricediversity.org/data/sets_hydra/HDRA-G6-4-SNP-MAP.tar.gz 859195c823d69a47d6b2febe8e1b92cc73e948b7926cd250fd9290667c047a57
fetch https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_genomic.fna.gz 4ea207c00c56e1393c6745d1cfbb6dbbaa64dab96f52e8bb2f60e8aaf216f34a
