# Sparse rice genotypes on a pre-existing WGS ARG

## Study design

We used the existing tsinfer tree sequence for the first 10,000 WGS sites on Nipponbare chromosome 2, positions 364–147,132, and real unphased genotypes from the McCouch HDRA array. The array has 173 markers matching both position and alleles in this interval. All remaining 9,827 WGS sites were reserved for evaluation. The 50 accessions with both assays supplied the independent measurement of genotype. [GEO array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71553) · [Published sample crosswalk](https://doi.org/10.1038/s41467-018-05538-1)

We removed both WGS tips of all 50 targets simultaneously, simplified the existing ARG, and retained all site coordinates. The resulting panel contains 18,985 diploid donors and 37,970 haplotypes. Beagle received the corresponding phased WGS calls from the BCF. The original tsinfer inference used the target WGS samples, so ancestral states and inferred topology can contain information from them. This is a target-tip holdout on a pre-existing ARG. A panel inferred independently of the targets would provide a stronger validation.

## First results

On the 491,350 untyped target genotypes, independent tsls posterior dosages gave RMSE 0.0559, direct Viterbi gave 0.0803, and Beagle 5.5 gave 0.0668 in the primary run. The phased paths and posterior dosages answer different questions. Many nearly interchangeable donors can fit the same sparse array, yet disagree at an unobserved WGS site. Integrating over the donor and phase uncertainty reduced error on this interval.

For a single threaded output, guiding the second Viterbi pass using allele probabilities gave RMSE 0.0638. Applying diploid posterior calls as explicit mutations on Viterbi paths gave 0.0589. Such mutations encode imputation decisions and require separate interpretation in subsequent mutation-based analyses. The [accuracy table](results/accuracy.csv) includes frequency strata, hard-call agreement, carrier agreement, and within-site dosage correlations.

## Experiment record

1. Archived the ARG-building and array-conversion scripts. Verified the prebuilt ARG and removed target tips by sample identifier.
2. Matched real array observations by forward REF/ALT at 173 sites, recorded 334 missing diploid calls and 75 heterozygotes, and separated WGS truth from the prediction code.
3. Chose the tsls emission and switching rates using 384 masked array calls. Compared diploid posterior, Viterbi, Beagle, and donor-frequency baselines.
4. Inserted arrays in frozen batches, verified the encoded haplotypes by decoding the new trees, varied order, and compared hard paths with uncertainty-aware placements. A synthetic chronology control tests an older accession arriving after younger tips.
5. Extended the experiment to the whole array cohort and to multiple realizations of the copying paths. The [analysis scripts](experiments/) implement the controls and projection back to the original WGS backbone.
