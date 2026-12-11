# Imputation and sequential threading of rice SNP arrays

**Averaging over copying paths produced useful WGS dosages. Choosing one Viterbi path from the sparse array alone lost accuracy in both tested intervals.** On the main interval, posterior-guided paths improved the hard genotypes even when the only changes at untyped sites came from choosing a different donor. Encoding posterior genotype decisions as additional mutations brought the threaded hard calls closer still to the WGS measurements.

## Two real-array benchmarks

The same 50 rice accessions have unphased HDRA calls and phased WGS calls. Two existing tsinfer ARGs cover disjoint parts of chromosome 2. We removed both WGS tips of every target before matching, retained the original sites, and passed the same 18,985 diploid WGS donors to Beagle. The array sample IDs, nucleotide alleles, and 1-based positions were matched explicitly. The primary input ARG agrees with the WGS source at all 380,700,000 haplotype-by-site entries. Both experiments loaded pre-existing trees. [Source audit](results/input-audit.json) · [Sample crosswalk](provenance/hdra/truth-pairs.tsv) · [Array dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71553) · [Published overlapping accessions](https://doi.org/10.1038/s41467-018-05538-1)

| Chr 2 interval | Exact array markers | WGS sites scored | Target-variable scored sites | Agreement between called array and WGS genotypes at array markers |
|---|---:|---:|---:|---:|
| 364–147,132 bp | 173 | 9,827 | 801 | 96.45% |
| 1,000,019–1,019,985 bp | 31 | 1,663 | 511 | 97.36% |

We scored every target at every off-array WGS site, including sites monomorphic in the 50 targets. WGS and array are separate measurements of the same named accessions. Differences can reflect assay error, differences between seed stocks, or WGS uncertainty. The 50 targets include 27 indica, 15 tropical japonica, and eight other accessions. Results by subpopulation, region and allele frequency have substantially different denominators. [Subpopulation results](results/subpopulation.csv) · [Frequency-stratified metrics](results/accuracy.csv)

The full GEO matrix is available locally as VCF Zarr with all 700,000 assays and 1,568 sample columns. We checked the G6.4 marker map against IRGSP-1.0. Of 268 assays inside the primary interval, 92 lacked an ARG site and three had a different ALT. The global call matrix has 699,822 polymorphic assays, 458,332 with MAF strictly above 5%, and 699,221 distinct coordinates. Some assays share a coordinate or have four probes. [Conversion and coordinate audit](provenance/hdra/README.md) · [Matrix QC](provenance/hdra/matrix-qc.json)

### Dosages and hard calls

RMSE is in ALT copies per diploid genotype, on a 0–2 scale. The first two rows compare continuous dosages. Subsequent rows compare hard genotypes, including Beagle's reported GT. For the primary guided and posterior-genotype trees, the second pass can use measured calls from concordant cohort neighbors to supplement missing array observations. The disjoint interval uses the original chip observations and the parameters selected on the primary interval.

| Output | Primary RMSE | Disjoint interval RMSE |
|---|---:|---:|
| Beagle dosage | 0.0668 | 0.0976 |
| tsls posterior dosage | **0.0559** | **0.0995** |
| Beagle hard genotype | 0.0713 | 0.1144 |
| Sequential Viterbi tree | 0.0807 | 0.3640 |
| Posterior-guided Viterbi tree | 0.0638 | 0.1249 |
| Posterior genotype encoded on copying paths | **0.0589** | **0.1044** |

On the primary interval the difference in dosage RMSE, tsls minus Beagle, was −0.0109 (paired accession bootstrap 95% interval −0.0147 to −0.0072). On the disjoint interval it was +0.0019 (−0.0049 to +0.0071). For posterior genotypes encoded in trees versus Beagle GT, the differences were −0.0124 (−0.0169 to −0.0083) and −0.0100 (−0.0265 to +0.0021). This supports comparability as a pilot finding. A general equivalence claim needs more independently sampled regions and a prespecified margin. [Matched-output comparisons](results/matched-output-comparisons.csv) · [Second-interval results](results/second-locus.csv)

![Paired RMSE differences and 95% accession-bootstrap intervals for both regions](results/paired-rmse.png)

Each dot compares an output with the corresponding Beagle output type. Negative differences favor the prototype. Each panel has its own horizontal scale. The bootstrap resamples the 50 accessions, preserving all linked sites of each accession. It measures uncertainty across this target panel and does not estimate genome-wide variation.

The primary within-site dosage R² was 0.9454 for tsls and 0.9220 for Beagle. We center predictions and truth separately at every site before squaring their pooled correlation. The mean of individual site R² values among the 801 target-variable sites was 0.8938 and 0.8660, respectively, counting a constant predictor as zero. On the 718 off-array sites with donor MAF at least 5%, posterior and Beagle dosage RMSEs were 0.1671 and 0.2040. High overall concordance partly reflects the large number of sites invariant in these 50 lines. [Accuracy](results/accuracy.csv) · [Genotype confusion counts](results/genotype-confusion.csv) · [Confidence calibration](results/confidence.csv)

## How the imputation works

We give `tsls.Index` an explicit forward-strand REF/ALT allele table, so the index of ALT is one even when it is ancestral in the ARG. `tsls.AlleleProbabilities` sums forward and backward copying weights at every WGS site. A physically untyped or missing chip allele supplies no directional evidence. In the primary 50 targets, 334 of 8,650 calls were missing and 75 were heterozygous. There were at most four heterozygous array calls in any target.

We enumerate unordered pairs of phase assignments consistent with each diploid genotype. For each assignment we run the haplotype HMM, form the three diploid genotype probabilities, and average using the product of the two haplotype likelihoods. This integrates phase under an independent-homolog working model. The reported dosage is the expected number of ALT copies; the marginal genotype mode supplies a hard call. Viterbi uses the highest-weight assignment and its maximum-weight paths. Both operations reuse an index over the same reference panel. [Imputation model](experiments/model.py)

A six-setting grid used 384 masked array calls from 12 accessions to select the mean-switch rate per base pair and the emission error. The selected values were 10⁻⁶ per bp and 0.03. We use a physical-distance hazard and the tsls `tree_nodes` model, which can lose path mass when a donor disappears. These are empirical copying parameters in a short interval. The probability-conserving tsls model gave a similar primary dosage RMSE of 0.0560. Beagle 5.5 (27Feb25.75f) used the same positions and donor individuals, its fallback 1 cM/Mb map, and automatic parameter estimation starting at Ne 10,000. A second Beagle setting selected on the same masked calls fixed Ne at 100,000 and gave primary WGS dosage RMSE 0.0694. [tsls settings](results/calibration.csv) · [Beagle settings](results/beagle-calibration.csv) · [Beagle algorithms and release](https://faculty.washington.edu/browning/beagle/beagle.html)

## How the threading works

Each batch matches against an immutable snapshot. We append two sample nodes per accession, their copying segments as edges, and mutations for disagreements with the observed chip genotypes. After sorting and recomputing mutation parents, we decode all newly appended haplotypes at all sites and compare them to the intended sequences. The next batch can copy a previous array haplotype. This borrows the incremental structure of sc2ts. Rice batch order here is an experimental variable. [Threading implementation](experiments/thread.py) · [sc2ts incremental inference](https://pmc.ncbi.nlm.nih.gov/articles/PMC12642650/)

We used decreasing synthetic node times for successive array batches in the ARG's uncalibrated units. All parents must be strictly older than their children. When an accession is known to be older than existing tips, an eligible donor view retains only nodes older than its assigned time and maps selected parents back to the original node IDs. A constructed late-arrival test excluded all 38,070 existing sample haplotypes, retained 15,005 eligible nodes, and attached both query haplotypes to older nodes. An impossible age with no eligible donors was rejected. This enforces a direction of copying. Establishing that the new accession really parented a pre-existing lineage would require an explicit pedigree and revising the existing edges. No accession ages or pedigree were supplied. [Age-control result](results/age-control.json)

### Arrival order and tie breaking

For the primary 50, five batches of ten produced 100 segments, one per haplotype. Fifty-two segments copied an earlier array node. Reversing the order changed that count to 49 and changed RMSE from 0.0807 to 0.0849. A frozen WGS-only reference gave 0.0803, and insertion one accession at a time in a seeded shuffle gave 0.0810. Randomized optimal-path ties gave 0.0741 and 0.0749 in the two orders. The reference contains many almost-interchangeable donors. These point paths have limited support as unique genealogical placements, particularly for breakpoints in so short a region. [Per-method and per-accession results](results/by-accession.csv)

### Two decisions after the first match

1. **Select an extended copying path using soft evidence.** We computed conditional haplotype ALT probabilities on the WGS panel. At untyped sites the log preference for the locally more likely allele was proportional to |2p−1|. A second Viterbi pass incorporated those small preferences alongside the original typed-marker likelihoods. The primary run required zero off-array correction mutations; two tested weights of 0.04 and 0.15 yielded the same aggregate accuracy here.
2. **Represent posterior genotype calls on selected edges.** We chose the modal diploid genotype and encoded residual differences as mutations, using phase evidence and retaining observed chip calls. In the 50-target primary run this required 586 off-array corrections and 257 other corrections across 100 segments. These entries encode imputed states and should be excluded or modelled explicitly in evolutionary mutation analyses.

### Learning from later arrivals

All 1,568 samples were assayed at the same HDRA loci. A later array can help distinguish which WGS haplotype an earlier sample copied or fill a missing chip call. At a WGS site absent from the chip, the allele evidence still comes from the WGS reference. An early hard call copied by many later samples can therefore propagate one uncertain decision through the graph.

We tested whether later chip calls should revise an earlier placement. For each typed site and homolog we followed the existing path back to its first WGS ancestor. We pooled subsequent measured homozygotes sharing that ancestor, counted each named stock once, and converted allele counts to bounded likelihoods. Adding half-strength peer evidence gave dosage RMSE 0.05729, compared with 0.05595 using the focal accession alone. Full strength raised RMSE to 0.05862. Permuting non-benchmark stock placements gave 0.05779 at half strength. Shared attachments carried some signal, but adding even the correctly grouped evidence reduced accuracy here. Repeated measurements concentrated on an uncertain ancestral placement can reinforce a mistaken assignment. [Peer evidence counts](results/soft-evidence.json) · [Off-array accuracy](results/accuracy.csv)

### The tree for all 1,568 HDRA samples

We threaded 16 seeded batches of up to 100 samples through the primary interval. The online phase estimate compared pairs of WGS donors at observed markers and used the selected pair to orient chip heterozygotes. For every arriving haplotype we saved its copying path, conditional ALT probability at every WGS site, and the observed chip alleles. Of 3,146 new copying segments, 2,605 attached to an earlier array haplotype. The 16 batches took 23.1 minutes in aggregate using two workers. [Batch timings and attachments](results/full-cohort.json)

After the last batch, we collected unanimous homozygous chip evidence from stocks sharing a WGS attachment, requiring support from at least two distinct stocks and a later arrival. This filled 9,527 previously missing haploid observations in 1,236 samples, including 166 in 43 benchmark samples. We tried two ways to use this evidence. First, we recomputed posterior probabilities against each batch's original donor snapshot. Second, we kept all the same copying edges and recomputed the probabilities against the WGS donors alone. In both cases we processed ancestors before descendants when encoding the posterior genotype decisions. Each sample retained its own measured genotypes, including when a revised parent required a back mutation. [Retrospective updates](results/retrospective.json) · [WGS-only refit](results/frozen-refit.json)

| Full-cohort output, tested on 50 paired accessions | Hard genotype RMSE | Dosage RMSE |
|---|---:|---:|
| Online Viterbi tree and online posterior | 0.08103 | 0.07090 |
| Posterior modes on original edges, before later observations | 0.07410 | 0.07090 |
| Later observations, original batch donors | 0.07444 | 0.07107 |
| Later observations, WGS donors for the final probabilities | **0.05873** | **0.05571** |
| Beagle with the same 1,568 array targets | 0.07184 | 0.06727 |

Using the same updated arrays, changing the evidence source from the batch snapshot to the WGS donors reduced dosage RMSE by 0.01536 (paired 95% interval 0.01188 to 0.01899). At fixed WGS donors the later votes alone reduced it by 0.00023 (0.00004 to 0.00047). They slightly increased the point estimate of error with the online donors. The final hard-call RMSE difference from full-cohort Beagle was −0.01311 (−0.01839 to −0.00806). The difference for the continuous dosages was −0.01156 (−0.01629 to −0.00709). These comparisons isolate the large gain from using the measured WGS reference and the much smaller gain from pooling new array measurements. [Changes on the same 50 samples](results/batch-effects.csv) · [Matched Beagle comparisons](results/matched-output-comparisons.csv)

Using the same raw chip evidence throughout, WGS-only dosages improved on online dosages in 41 of the 50 samples. Six samples tied. The online versus WGS-only RMSEs were 0.0716 versus 0.0602 for the 14 benchmark samples in the first four batches, and 0.0813 versus 0.0596 for the ten in the last four. The composition changes between groups. [Arrival-order results](results/arrival-performance.csv)

With the decisions locked, we mapped the edges back to the original WGS tree. The product contains 38,070 original WGS haplotypes and 3,136 new array haplotypes. All 247,773 original edges, node times, and all 380,700,000 original WGS alleles were preserved. We decoded every new haplotype, checked all 256,259 measured chip genotypes, and checked that the 50 benchmark predictions were identical before and after restoring their WGS counterparts. The tree contains 25,798 new mutations, of which 11,706 reconcile measured array genotypes and 14,092 encode imputed states. Their metadata distinguishes the sources. The tree occupies 16.6 MB and the compressed probability sidecar about 19 MiB. The WGS-anchored refit took 12.1 minutes including projection and checks. [Final tree integrity and checksum](results/restored-backbone.json) · [Artifact paths and dosage example](README.md#outputs)

## Controls on interpretation

- **Nearby donors.** Two of 50 targets had an exact observed diploid chip match in the WGS panel. Removing every WGS accession within one chip difference of any target removed 4,107 individuals. On the 14,878 remaining donors, tsls and Beagle dosage RMSEs were 0.0565 and 0.0650. This tests local marker similarity. It cannot establish unrelatedness or exclude all sample aliases. [Donor distances](results/nearest-donors.csv)
- **Reference size and speed.** On nested random panels of 128, 1,024 and 8,192 donor individuals, posterior-only tsls took 0.8, 4.4 and 29.3 process CPU seconds for 50 targets. Corresponding dosage RMSEs were 0.0607, 0.0577 and 0.0558. Beagle used 2.3, 4.3 and 9.7 CPU seconds, with RMSEs of 0.0681, 0.0601 and 0.0652. Timings include the tsls index and inference or the Beagle Java process, exclude reference preparation, and were collected on a shared four-vCPU VM. [Panel-size results](results/panel-sizes.csv)
- **Other target accessions.** We withheld an additional random set of 96 WGS accessions and generated pseudo-arrays at the same 173 positions. On clean pseudo-arrays Beagle was slightly more accurate (0.0516 versus 0.0531 RMSE). On pseudo-arrays with errors sampled from the observed array/WGS confusion matrix, tsls was more accurate (0.0561 versus 0.0791). This control varies targets and uses a simplified error model; it supplies no additional independent region. [Pseudo-array results](results/pseudo-array-control.csv)
- **Missing markers and cohort information.** Supplementing a missing chip genotype with unanimous measured homozygous calls from at least two close chip neighbors filled 99 of the 334 missing calls in the primary 50. Posterior RMSE changed from 0.05592 to 0.05578. Randomly masking half the chip in each of 1,568 lines gave 0.0571 without borrowing and 0.0567 with borrowing. This is an offline analysis with access to the full array cohort. The larger gains above came from accounting for copying uncertainty. [Thinning and borrowing results](results/accuracy.csv)
- **Inbred homologs.** A sensitivity model increased dependence between the two homologs while holding dosage fixed. Full coupling was selected on masked chip genotype Brier score. Primary off-array Brier score improved from 0.00244 to 0.00218, but hard heterozygote counts shifted from 272 to 71 against 169 in WGS. Improved aggregate calibration coexisted with undercalling heterozygotes. [Heterozygosity calibration](results/heterozygosity.json)
- **Chip measurement.** Only seven of 75 primary array heterozygotes were heterozygous in WGS. We tried a single-latent-haplotype model allowing assay errors. Estimating the measurement likelihood on the typed sites of 40 accessions and predicting the other ten in five folds gave dosage RMSE 0.05538. Adding binned GEO signal gave 0.05574. Simply masking chip heterozygotes under the same inbred model gave 0.05543. These variants produce zero heterozygote probability by construction. The small dosage differences do not establish that this is an appropriate genotype model for every accession. [Signal and WGS calls](results/signal-audit.csv) · [Measurement model](experiments/array_emissions.py)
- **Topology exposure.** All target WGS tips were removed before matching. The pre-existing tsinfer topology had originally been inferred with them. An independently inferred donor ARG and additional genomic regions are needed to quantify the resulting bias. The exhaustive WGS genotype audit addresses encoding, not this statistical dependence.

The 1,568 array columns contain 13 explicit pairs of replicate labels, representing 1,555 distinct names after removing replicate suffixes. None of the 50 benchmark accessions belongs to these pairs. Other unlabelled relatedness remains possible.

The [study driver](scripts/run-study.sh) records the commands, and the [repository README](README.md) describes the environments and local artifacts.
