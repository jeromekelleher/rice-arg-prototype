# Rice chromosome 2 ARG inference

The validated ARG is [chr2_first_10k.trees](chr2_first_10k.trees). It covers the first 10,000 consecutive variants on the chromosome 2 short arm, at positions 364–147,132 in the original 1-based VCF coordinates. Using all 19,035 diploid individuals (38,070 haplotypes), tsinfer 0.5.1 inferred 5,681 local trees in 20 min 48 sec. We reloaded the result, checked every site position, and verified genotype concordance across all haplotypes at sampled sites.

## Data and run history

- **Arm selection.** Of the arms represented in `chr_2.conca.bcf` and `chr_3.conca.bcf`, the chromosome 2 short arm was the shortest. We extracted positions 1–13,600,000 using the approximate [published centromere position](https://rice.uga.edu/annotation_pseudo_centromeres.shtml).
- **Conversion.** We converted the [indexed arm BCF](run/arm.bcf) to [VCF Zarr](chr2_short_arm.vcz/) with bio2zarr 0.2.1. Conversion of 1,001,156 variants took 33 min 56 sec. A pilot had predicted about 48 minutes.
- **Ancestral states.** We verified the BCF's `INFO/AA` field against [the supplied ancestral-state TSV](AA_Obrth-mrdonls-95-85_cleaned.tsv.gz). Missing calls and calls outside REF and ALT were treated as unknown. [Full-arm counts](run/source-qc.json)
- **Inference.** A [20 kb pilot](run/pilot/test.trees) completed. We stopped both the full-arm and [100K-variant](chr2_first_100k.vcz/) inference runs during ancestor generation because of runtime. The completed 10K run used the [10K VCF Zarr](chr2_first_10k.vcz/).

The [10K run directory](run/10k/) contains the ancestor checkpoints, inference log, and timing record. The [subset script](run/100k/subset.py) extracts the requested variant prefix, and the [inference script](run/infer.py) runs tsinfer and validates the result.
