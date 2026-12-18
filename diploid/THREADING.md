# Threading unphased accessions into a rice ARG

See the [implementation and pilot results](../results/threading/README.md).

Can observing accession B change where we place A, and does that improve
predictions for **sets** of accessions? Start with a short window, two
targets and a fixed donor genealogy. Keep complete draws of both homologs
of every target together. We can test the statistical idea in Python
before asking for a new tsls algorithm.

## What we already have

* [The pilot](../REPORT.md#how-the-threading-works) accepted unphased
  counts. [phase_pairs](../experiments/model.py) enumerated orientations
  up to a global swap (at most 12 heterozygotes). For each pair, the
  product of two haploid likelihoods gives its relative weight.
  [ensemble.py](../experiments/ensemble.py) drew phase on the original
  WGS panel, then sampled two haploid paths against the **growing**
  panel in batches of ten. Later targets could inherit an earlier draw.
  Earlier draws kept equal weight whatever the later observations.
* [thread_batch](../experiments/thread.py) already takes precomputed
  paths, maps eligible donors back to node IDs, adds two nodes per
  individual, encodes typed disagreements and checks the decoded result.
  Keep [backbone restoration](../experiments/restore_backbone.py) and
  [draw diagnostics](../experiments/path_convergence.py) as integration
  checks. The output describes copying onto a fixed backbone. A copying
  switch does not establish a biological recombination time or a unique
  attachment branch.
* In the [pilot](../REPORT.md), averaging 32 graphs reduced mean
  single-draw dosage RMSE from 0.06867 to 0.05665. Independent draws
  agreed on the first WGS ancestor only 1.31% of the time on average.
  The 1,568-array run attached 2,605 of 3,146 segments to earlier
  arrays, yet replacing online donors with WGS donors improved dosage
  RMSE by 0.01536 at fixed updated evidence. In the [four-arm phased
  experiment](../results/rice-arms/README.md#imputation-tuning-and-threading)
  no path copied an earlier target. Measure the opportunity for sharing
  and its predictive value separately.
* [Diploid smoothing](JOINT.md) couples homologs within one individual.
  At [tsls a8fa95e](https://github.com/tskit-dev/tsls/blob/a8fa95e/tsls/matching.py),
  Diploid.run gives genotype marginals, adjacent phase probabilities,
  a phase decision and a likelihood estimate. Sampling adjacent links
  independently can destroy long-range dependence. [baseline.gibbs](baseline.py)
  already alternates haploid path draws and phase updates, but discards
  parent segments. Its [64-donor trial](README.md) did not establish mixing.

## Three experiments with the same observations

1. **Frozen WGS.** Sample a pair of paths per person conditional on
   their genotype. Attach everyone to the same backbone. Conditional on
   fixed parameters and backbone, the posterior factors across people.
   This gives a control for coincident copying of common donors.
2. **Online.** Repeat on the current graph, recomputing phase weights
   on that graph too. Freeze the graph within a batch. Keep equal draw
   weights. This isolates forward propagation of uncertain placements.
3. **Condition on the cohort.** Keep a population of possible graphs
   (particles). A later observation increases the weight of graphs on
   which it was more probable. This allows information to flow back to
   earlier placements without counting an imputed allele as an extra
   observation.

For the third experiment specify a generative model first. Fix the order
and batch boundaries. Given each preceding graph, each new homolog
independently copies active nodes under the [conserving
transition](https://github.com/tskit-dev/tsls/blob/a8fa95e/docs/likelihood_model.md).
This avoids graph-dependent loss of probability when nodes disappear.
Use the same model, map, allele coding and mismatch rates for likelihood
and traceback. Treat typed counts as exact, with mismatch representing a
change from the copied allele. At untyped sites inherit directly. A typed
change can then be inherited. If discrepancies are assay errors, separate
true alleles from measurements before allowing such inheritance.

Let G be the graph before the batch and L(h|G) the haploid forward
likelihood of phased observations h. For each person i compute

    Z_i(G) = sum over compatible ordered pairs (h,k) of L(h|G) L(k|G).

Draw a pair proportional to its summand, then draw both paths independently
conditional on that pair and G. With phase_pairs multiply the sum by two
if there is any heterozygote, and randomise the global swap for labelled
draws. Use log sums. Even a single possible pair needs its likelihood.
Append the batch together. Multiply each previous particle weight by the
product of its Z_i values for the batch. This follows by cancelling the
conditional proposal against the joint path and observation probability.
Normalize across particles. A particle with impossible observations gets
zero weight. If all fail, stop and diagnose the model and panel.

This targets the posterior of an **ordered copying model**. Batch size
changes who can copy whom. Reversing order is a sensitivity analysis.
An exchangeable genealogy with new shared ancestors would require a
different prior. Keep the donor ARG fixed throughout the first study.

### A hand check for backward information

Take a one-site tree with two eligible nodes carrying 0 and 1, zero
mismatch and uniform copying. A is untyped. Its ALT count K has prior
weights 1, 2, 1 for K = 0, 1, 2. Add both A nodes. B is observed 1/1,
with probability ((1 + K)/4)^2. The posterior weights for A are now
1, 8, 9. Its expected count moves from 1 to 13/9. The equal-weight online
procedure leaves it at 1. Putting A and B in the same frozen batch also
leaves it at 1, correctly for that model. Use all three as regression
tests. Then enumerate two sites with a heterozygote, a donor departure
and a missing call to test phase, switching and shared parent events.

## Infrastructure in build order

1. **Small exact reference in this repo.** Make a tiny exhaustive
   enumerator independent of tsls. Compare normalized probabilities of
   complete paths, typed orientations, hidden genotype pairs and log
   evidence with phase enumeration plus haploid traceback. Test missing
   and homozygous-only targets, identical homolog observations with
   independent path draws, global swaps and an impossible observation.
   Check Monte Carlo errors across independent runs against the exact
   distribution. Start with no resampling.
2. **One diploid draw interface.** Return phased observations (retain
   missing values), two segment paths, snapshot ID and log evidence in
   a dataclass. Separate path generation from table edits. Adapt
   thread_batch's precomputed route and pin the tsls revision. Test
   strictly older parents, coverage at every site, typed counts after
   decoding, no hidden corrections and unchanged WGS sequence. Record
   the convention for placing switches between markers. Do not interpret
   deterministic edge endpoints as sampled breakpoint locations.
3. **Cohort storage and replay.** Store the backbone once. Key appended
   segments and typed edits by particle, batch, accession and homolog,
   referencing stable donor IDs. Save the observation mask, order, rates,
   seeds, log weights and particle ancestry. Rebuild a tskit snapshot per
   distinct history first, sharing its index within a batch. Verify a
   saved draw round-trips through .trees before optimizing. Profile index
   rebuild, likelihood, traceback, table edits and bytes per draw.
   Only build an incremental index if rebuilds dominate.
4. **Detect loss of diversity.** Track effective sample size
   1 / sum(w²) for normalized weights, largest weight and distinct
   first-batch ancestors. Compare with systematic resampling below half
   the particle count, resetting weights and giving descendants fresh
   random streams. Resampling cannot recover a lost early placement.
   If estimates vary across runs or early diversity collapses, shorten
   windows and test block updates that also score affected descendants.
   Do not scale a degenerate ensemble to all 1,568 accessions.
5. **Lift the heterozygote limit only after the reference works.**
   Retain complete paths in the Gibbs baseline and compare between-chain
   mixing for phase blocks and donor sharing. Gibbs alone supplies no
   marginal likelihood for particle weights. For a scalable weighted
   alternative, propose a complete orientation from Diploid.same_phase
   links with a small uniform component for full support. Record its
   probability q including the first label. Draw conditional haploid
   paths as before and use L(h|G)L(k|G)/q(h,k) as the incremental
   importance weight. Check variance against enumeration. If proposals
   collapse, investigate paired stochastic traceback in tsls with
   checkpoint replay and explicit treatment of merged phase histories.
   Validate against the unmerged reference before relying on its weights.

## What would justify scaling up?

Use simulated related and unrelated targets with known phase and a
donor-only ARG. Include both common masks and complementary masks so B
can reveal markers missing in A. Repeat with inferred donor trees.
Then use short windows from the [masked WGS arms](../INFERENCE.md),
stripping phase and keeping truth out of donor construction and tuning.
Stratify by heterozygosity and report the difficult target 3 separately.
Keep replicate stocks together. On the common HDRA array, no target
directly observes an off-array allele.

For each weighted **whole graph**, compute a group allele count, whether
two accessions share any first WGS donor at a marker, and the length of
their shared copying tract. Summarize across graphs. For example, estimate
the variance of the group count from the drawn sums. Summing individual
variances would drop every covariance. Shuffle draws independently by
accession after tracing to WGS IDs as a control that preserves marginals
but breaks dependence. Score the nine possible genotype pairs and group
count distribution against held-out truth using Brier scores. Check
interval coverage, dosage RMSE, switch errors and Monte Carlo uncertainty.
Score donor identity only under simulations with known copying paths.

Compare all three experiments under forward, reverse and shuffled orders,
with batches of one, ten and the full cohort. Include a frozen single
batch equivalence test. Use paired differences across independent panels
or genomic blocks, not all overlapping pairs as independent replicates.
Advance only if cohort weighting improves joint prediction over frozen
and online controls beyond Monte Carlo and panel uncertainty, with
acceptable marginal calibration and reproducible results across orders.
Otherwise keep frozen diploid draws as the baseline and report where
the ordered model fails before investing in native cohort machinery.
