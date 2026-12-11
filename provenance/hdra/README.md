# Rice HDRA array genotypes

[GSE71553.vcz](GSE71553.vcz/) contains the observed diploid calls for 1,568 rice samples across all 12 nuclear chromosomes. The source is the [GEO supplementary call matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71553/suppl/GSE71553_Matrix.csv.gz) from [McCouch et al. (2016)](https://doi.org/10.1038/ncomms10532).

## Matching against the chromosome 2 ARG

[arg-markers.tsv](arg-markers.tsv) lists array assays between the first and last sites of [the local tree sequence](../chr2_first_10k.trees). Of 268 assays in the interval, 173 match position, REF and ALT and have both nucleotides represented in the tree sequence, 92 have no corresponding ARG position, and 3 share a position with a different ALT. Select rows with `status == "exact"`. Each gives the zero-based array row and tskit site ID, the one-based genomic position, genomic REF and ALT, and the ARG ancestral state. Match alleles by nucleotide when decoding tree genotypes. A tskit allele index of zero can represent the array ALT.

[truth-pairs.tsv](truth-pairs.tsv) gives the matrix column label and the local ARG's ERS identifier for each of the 50 pairs in Supplementary Table 1 of [Wang et al. (2018), *An imputation platform to enhance integration of rice genetic resources*](https://doi.org/10.1038/s41467-018-05538-1). The join uses the HDRA assay identifier in each [GEO sample's CEL filename](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71553/matrix/GSE71553_series_matrix.txt.gz) and the IRIS sample alias in [ENA project PRJEB6180](https://www.ebi.ac.uk/ena/browser/view/PRJEB6180). The GEO sample titles match the matrix column labels in order. All 50 ERS identifiers occur in tree-sequence individual metadata under `variant_data_sample_id`. Across the 173 matched sites, 8,021 of 8,316 jointly called diploid genotypes agree (96.45%, ignoring phase). These individuals are included in the reference ARG. For a held-out accuracy estimate, exclude the target individuals from reference construction.

From the rice-data workspace, read an aligned genotype matrix in tree-site order with the existing Python environment:

```python
import csv
import zarr

g = zarr.open_consolidated("hdra/GSE71553.vcz")
with open("hdra/arg-markers.tsv") as f:
    markers = [r for r in csv.DictReader(f, delimiter="\t") if r["status"] == "exact"]
site_ids = [int(r["arg_site_id"]) for r in markers]
genotypes = g["call_genotype"].oindex[[int(r["array_row"]) for r in markers], :, :]
```

The workspace's `vcztools view` supports indexed region export. Its direct `-s` lookup raised a NumPy string-comparison error in the installed environment (NumPy 2.4.4). This tested command selects the samples with bcftools:

```sh
../sgkit-dev/vcztools/.venv/bin/vcztools view -r 1:1579-1579 hdra/GSE71553.vcz |
    bcftools query -s NSFTV1,NSFTV3 -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT:%Signal]\n'
```

## Source and representation

- The [authors' G6.4 marker map](https://www.ricediversity.org/data/sets_hydra/HDRA-G6-4-SNP-MAP.tar.gz) defines marker IDs, one-based IRGSP-1.0 coordinates, and the forward reference (A) and alternate (B) nucleotides. The numbers embedded in marker IDs can differ from their mapped positions. Every REF was checked against [NCBI assembly GCF_001433935.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/), including every WGS REF used to infer the local ARG. Chromosome IDs are strings `1` through `12` to match the WGS BCF.
- The store uses VCF Zarr 0.5 with consolidated Zarr v2 metadata and a region index. AA, AB, BB and NoCall map to `0/0`, `0/1`, `1/1` and `./.`. Genotypes are unphased. `call_Signal` preserves the GEO per-call quality as float32, including the signal for missing calls. Site QUAL and FILTER are unspecified. Sample labels and distinct assay IDs are preserved.
- The 700,000 assay rows occupy 699,221 distinct coordinates. The median spacing between adjacent assays within a chromosome is 268 bp. The map reports six probes for 675,791 assays and four for 24,209. The sample map gives 406 RDP1, 1,087 RDP2 and 75 NIAS entries. [Rice Diversity Project data](https://www.ricediversity.org/data/index.cfm)
- [matrix-qc.json](matrix-qc.json) records genotype counts and per-assay polymorphism from the downloaded matrix. MAF uses called diploid alleles, with a strict threshold of 0.05. The store retains the original calls and sample columns. Among 1,097,600,000 calls, 7.8203% are missing and 1.7132% are heterozygous (1.8585% of called genotypes). There are 699,822 polymorphic assays and 458,332 assays with MAF strictly above 0.05.
- [convert.py](convert.py) checks the SNP map against its bundled MD5, checks the one-to-one join on assay ID, writes the store, and reads back every genotype, mask, phase flag and signal. From the workspace, run `.venv/bin/python hdra/convert.py` to build a new store when the output is absent. [check_arg.py](check_arg.py) recomputes the site intersection and observed-call concordance for the 50 pairs.

The local source matrix is [GSE71553_Matrix.csv.gz](GSE71553_Matrix.csv.gz), 1,276,313,433 bytes, SHA-256 `040a84f91b60161b9ac05a23bab0514980317644490fc0495c50a11a49dc9051`.
