# Sampling unphased accessions together

See the [native sampling follow-up](native/README.md) for repeated draws, weighted phase proposals and the 64-particle comparison.

**Keep the frozen donor panel as the baseline.** The particle sampler can
revise earlier placements using later measurements. In this short-window
pilot the change did not reliably improve prediction of either genotype
pairs or group allele counts. The [plan](../../diploid/THREADING.md)
describes the ordered model and its assumptions.

## How to use the sampler

Run from the repo root with `experiments` on PYTHONPATH. Here is a
complete example using one of the prepared rice windows.

```python
from pathlib import Path

import numpy as np
import tskit
from cohort_thread import replay, sample

root = Path("work/threading")
base = tskit.load(root / "0.trees")
d = np.load(root / "0.npz")
e = sample(
    base, d["calls"][:4], d["alleles"], d["rho"], 0.04,
    particles=32, seed=924, batch_size=1, mode="cohort",
)
folder = root / "example"
e.save(folder)
j = np.random.default_rng(42).choice(len(e.weights), p=e.weights)
graph = replay(folder, j)
graph.tables.assert_equals(e.graphs[j].tables)
```

[The sampler](../../experiments/cohort_thread.py) expects a matrix of
unphased 0/1/2 counts with −1 for missing, one column per site, an
ordered pair of allele strings per site and per-homolog rates. Pass
`names` for accession IDs and `order` for a permutation of row indices.
The donor tree needs active copying nodes at every site and individual
metadata compatible with array IDs and thread times. Empty metadata gets
a permissive JSON schema. The two appended sample nodes per accession
follow arrival order. Synthetic times decrease by one per batch.

* `mode="frozen"` puts everyone in one batch. `mode="online"` updates
  the panel after each batch, keeping equal weights for feasible draws.
  `mode="cohort"` also updates each graph's weight by the probability of
  that batch's calls. All three recompute phase on the current panel.
* The default exact proposal enumerates up to 12 heterozygotes per
  person. Each labelled orientation has probability proportional to
  the product of its two haploid likelihoods. Both paths are sampled
  independently even for identical observations. Set mismatch to zero
  at missing sites so their likelihood factor is one. Typed disagreements
  are heritable edits. This model assumes error-free genotypes.
* For longer windows, `proposal="links"` proposes phase using rank-four
  diploid smoothing with a 1% uniform mixture at each link. The
  incremental weight divides the product of the exact haploid
  likelihoods by the labelled proposal probability. Use this with
  frozen or cohort sampling. Watch the weights as the window grows.
* A particle with no feasible path has zero weight and no graph.
  By default systematic resampling occurs before the next batch when
  effective sample size falls below half the particle count. Set
  `threshold=0` to disable it. The saved JSON records the parent indices,
  seeds, masks, observed phase, segments and typed edits. Each snapshot
  uses the backbone node IDs followed by appended nodes in arrival order.
  Keep a whole draw together for downstream statistics. Drawing a
  separate graph per person loses cross-sample covariance.
* The sampler holds live trees in memory. The disk archive stores one
  backbone plus deltas. Replay follows parent indices back from the
  chosen final draw. A switch is placed at the first marker of the
  next segment. Neither these boundaries nor synthetic times estimate
  historical recombination events.

## Design

[Simulation and scoring](../../experiments/thread_bench.py) used four
msprime panels with eight donor haplotypes, 12 diploid targets and the
first 12 polymorphisms segregating among donors. We compared true and
tsinfer donor trees, ordinary coalescent samples and a positive control
where adjacent targets share a whole homolog. Every third site was
typed. In the complementary design alternate targets used the next
marker instead. Seed 323 produced too few donor polymorphisms and was
replaced by 325. All choices of tree, relatedness and mask share the
same underlying four simulations.

[The rice extraction](../../experiments/thread_rice.py) used four
nonoverlapping chromosome 3 right-arm windows beginning at zero-based
HDRA markers 100, 5000, 10000 and 15000. Each has eight typed markers
and 190–937 total sites. We retained the ancestry of 128 random donor
haplotypes, including unary nodes, and checked their alleles against
the original donor ARG. We used the same map scaling as
[dip48_arm](../../scripts/dip48_arm.py) despite the smaller panel.
Input counts come from masked WGS, with phase withheld. This tests
neither assay error nor full-panel performance.

All comparisons used 16 particles, conserving transitions, mismatch
0.04 and exact conditional phase proposals. Simulations and four-target
rice used two seeds and forward, reverse and shuffled orders. Frozen
draws used one order. The 50-target rice screen used one seed and
forward order. We used batches of one and ten where applicable.

The [run table](runs.csv) gives multiclass Brier scores for pairs
(nine states at jointly hidden sites) and total ALT count (sites hidden
for everyone). Lower is better. It also reports dosage RMSE, link
disagreement with half credit at ties, count variance, central 90%
interval coverage, probability of any shared first backbone donor,
and longest consecutive span of such sharing. The shared donor can
change within a span. Shuffled controls independently resample and
permute graph indices per person after tracing to the backbone.
The [summary](summary.csv) averages runs and weights switch errors by
link count. Paired standard errors use four panel or window differences,
averaging all variants of a panel first. Windows on one arm are not
independent biological replicates.

## Results

| Panel | Method | Batch | Pair Brier | Count Brier | Dosage RMSE |
|---|---|---:|---:|---:|---:|
| Simulation | Frozen | 12 | 0.28356 | 0.68054 | 0.30206 |
| Simulation | Online | 1 | 0.30296 | 0.68890 | 0.31232 |
| Simulation | Cohort | 1 | 0.30647 | 0.69860 | 0.31164 |
| Simulation | Online | 10 | 0.28965 | 0.69839 | 0.30154 |
| Simulation | Cohort | 10 | 0.28925 | 0.70362 | 0.30151 |
| Rice, 50 | Frozen | 50 | 0.04960 | 0.26159 | 0.16519 |
| Rice, 50 | Online | 10 | 0.04551 | 0.25278 | 0.16282 |
| Rice, 50 | Cohort | 10 | 0.04552 | 0.25278 | 0.16284 |

On simulations with single arrivals, weighting increased pair Brier
by 0.02291 (paired SE 0.00762) against frozen, and by 0.00351
(SE 0.00581) against online. Among cohort draws the expected variance
of the group count was 2.78 compared with 1.10 under frozen copying.
Shuffling cohort draws increased count Brier from 0.69860 to 0.70860.
The dependence changed predictions, but the frozen model still performed
better on average. Cohort count Brier varied from 0.68206 in reverse
order to 0.72544 in forward order. Tied phase decisions count as half
an error. Simulated switch error was 2.81% with single-arrival cohort
weighting and 5.25% under frozen copying. These are exploratory
16-draw decisions on very few markers.

In rice, cohort weighting reduced pair Brier by 0.00408 (SE 0.00496)
and count Brier by 0.00881 (SE 0.00733) against frozen. The difference
from online was under 0.00001 on both measures. In three windows
all particles retained equal weight to eight decimal places. Even the
lowest effective sample size was 15.995 out of 16. With the common
mask, changing the first donor often leaves every typed allele unchanged.
The next person's calls then have little power to distinguish the graphs.
Excluding target 3 from scoring gave count Brier 0.25194 versus 0.26112
frozen. Only four phase links across all 50 targets and windows were
available, so this cannot establish phasing accuracy.

A 50-target cohort run averaged 9.24 seconds per window on shared
hardware, excluding scoring and extraction. Index construction took
under 0.05 seconds per window. Traceback and computing phase likelihoods
dominated. JSON history used 12.8–14.7 kB per particle, excluding the
shared input and settings. There is little reason here to build an
incremental index. Continue testing complementary assays and larger
particle budgets before scaling to full arms. The current model
conditions on arrival order and a fixed donor genealogy. It cannot
infer exchangeable new internal ancestors.

## Validation and phase scaling

[Independent enumeration](../../experiments/thread_reference.py) checks
the distribution of labelled paths, hidden genotypes, shared parents
and evidence on tiny examples. In the [one-site check](../../diploid/THREADING.md#a-hand-check-for-backward-information)
later evidence changes the earlier expected ALT count from 1 to 13/9.
[Tests](../../tests/test_cohort_thread.py) also cover a departing donor,
impossible calls, deliberate proposal bias, dated mutations, frozen
equivalence and table equality after replay and resampling.

[Diagnostics](diagnostics.json) used four seeds. For eight synthetic
heterozygotes on simulation 321, the exact probability of matching
orientations at the first and last heterozygotes was 0.03362. With
1,024 draws per seed the link proposal estimated 0.02392–0.03860
and retained effective sizes of 673–979. Gibbs gave 0.00098–0.04199
after discarding 128 updates per chain. Three chains estimated below
0.005. Treat Gibbs mixing as unresolved. The link proposal needs
longer-window checks before relying on its weights at scale.

We also revisited the smallest effective sample size in the screen
(related targets, complementary masks, inferred tree, simulation 322).
With 64 particles the four runs each resampled once at the half-size
threshold, retaining 35–46 distinct first-batch ancestors. Count Brier
averaged 1.1591 (between-run SD 0.0134) versus 1.1628 (SD 0.0324)
with resampling disabled. This selected case illustrates Monte Carlo
variability and cannot establish a predictive gain.

## Reproduce

Use Python 3.12 with [tsls a8fa95e](https://github.com/tskit-dev/tsls/tree/a8fa95e6350da7eec8444f5131cd48af572a131f)
built with its submodule, tskit 1.0.4, msprime 1.4.5, tsinfer 0.5.1,
NumPy 2.5.5 and SciPy 1.18.1. The rice preparation reads the existing
[masked arm inputs](../../scripts/weights_inputs.py) and donor ARG.
For simulations alone run `experiments/thread_bench.py` without
`--rice`. The table labels `rice` and `cohort` denote four and 50 rice
targets respectively. The `without3` rows rescore the same draws.

```sh
export THREAD_PYTHON="$PWD/../../tskit-dev/tsls-cohort/.venv/bin/python"
uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_rice.py
bash experiments/thread_bench.sh
uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_report.py
uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_diagnostics.py > results/threading/diagnostics.json
uv run --no-project --python "$THREAD_PYTHON" python -m pytest -q
```
