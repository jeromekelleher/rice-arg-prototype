# Native posterior path sampling

[tsls 610dfe9](https://github.com/jeromekelleher-bot/tsls/tree/610dfe911aa157dd2b7371eb6348ba725d673976)
adds log scores, repeated haploid draws and paired draws from unphased
genotypes. The [cohort sampler](../../../experiments/cohort_thread.py)
uses LogLikelihood for the existing enumeration. Pass `proposal="native"`
for exact DiploidPathSampler draws or `proposal="merges"` for its
experimental importance proposal at rank four. The existing `exact` and
`links` options retain the previous Python phase calculations. Cohort
weights still apply to complete graphs.

## Repeated haploid queries

The [benchmark](../../../experiments/thread_native.py) compared
[upstream a8fa95e](https://github.com/tskit-dev/tsls/tree/a8fa95e)
with the candidate on the [four rice windows](../README.md#design).
Each window retained 128 donor haplotypes and their ancestry. The sparse
query was the first homolog of target 3 at eight array markers. For
a dense timing workload we clipped the diploid genotype count to one.
This artificial haplotype has no role in the accuracy comparison.

| Operation | Sparse speedup | Dense speedup |
|---|---:|---:|
| 16 likelihoods | 1.14× | 1.15× |
| 1 path | 0.98× | 0.98× |
| 4 paths | 1.79× | 1.78× |
| 16 paths | 3.05× | 3.01× |
| 64 paths | 4.14× | 4.07× |

Ratios divide summed baseline CPU by summed candidate CPU. One worker,
Python 3.12 and GCC 13.3 on shared hardware. Each timing includes Python
and output construction, excluding index and workspace setup. The
[baseline](before.jsonl) discarded sampled paths for likelihoods and
looped over seeds for repeated draws. The [candidate](after.jsonl)
used LogLikelihood and PathSampler.run_many. The value column holds the
sum of 16 log likelihoods or the total returned array bytes. All eight
score sums agreed. A separate comparison of scalar runs with seeds 0–15
on each sparse query gave identical segment arrays, matched alleles and
log likelihoods. Peak process RSS was 133.1 and 132.4 MiB respectively,
including imports and inputs. These are single timing passes. Only
identical queries on the same snapshot can share forward work.

## How much phase information survives merging?

[Phase measurements](phase.jsonl) use the original four simulated donor
panels with synthetic runs of 4, 8 or 12 heterozygotes and remaining
calls missing. For each panel, rank (1, 2, 4, 8) and method, we drew
two sets of 256 proposals. The methods use identical conditional path
kernels. One proposes independent links from diploid smoothing. The
other samples a terminal component and traces discarded phase choices
backwards through the recorded merges. Both account for the global
labelling and mix in uniform probability to retain support.

| Heterozygotes | Mean effective draws, links | Mean effective draws, merges | Effective draws/s, links | Effective draws/s, merges |
|---|---:|---:|---:|---:|
| 4 | 249.2 | 250.3 | 4,648 | 6,572 |
| 8 | 161.4 | 217.2 | 2,361 | 7,252 |
| 12 | 107.1 | 188.1 | 1,742 | 6,043 |

Throughput divides total effective sample size by total wall time. Each
proposal recomputes its phase distribution. The mean ratio of estimated
to exact evidence at 12 heterozygotes was 1.0167 for links and 0.9939
for merges. Individual runs vary. The exact reference enumerates phases
above four heterozygotes. These small examples support further testing
of merge histories. They do not establish adequate weight diversity
across a chromosome.

## Held-out cohort comparison

[The comparison](../../../experiments/thread_compare.py) uses four new
simulated panels with 12 targets and 64 particles. We used the related
positive control from the [pilot](../README.md#design), so neighbouring
pairs share an entire homolog by construction. Seeds 751, 753, 754 and
755 had enough segregating donor sites. Seed 752 did not. The frozen
control uses one batch. Online and weighted runs append one accession
at a time in forward, reverse and shuffled orders. The common design
types every third marker for everyone. In the complementary design
alternate targets type the next marker.

| Mask | Method | Pair Brier | Count Brier | Dosage RMSE |
|---|---|---:|---:|---:|
| Common | Frozen | 0.46020 | 0.68103 | 0.42581 |
| Common | Online | 0.47547 | 0.66087 | 0.43040 |
| Common | Cohort, exact | 0.47313 | 0.65493 | 0.42892 |
| Common | Cohort, merges | 0.46661 | 0.64446 | 0.42662 |
| Common | Cohort, links | 0.47192 | 0.62929 | 0.42907 |
| Complementary | Frozen | 0.38783 | 0.75778 | 0.36461 |
| Complementary | Online | 0.37248 | 0.67118 | 0.35220 |
| Complementary | Cohort, exact | 0.35975 | 0.66820 | 0.33407 |
| Complementary | Cohort, merges | 0.35228 | 0.67098 | 0.33023 |
| Complementary | Cohort, links | 0.37050 | 0.70171 | 0.34621 |

Lower scores are better. Compare methods within each mask since the
scored sites differ. Averaging orders within each [panel](cohort.jsonl),
the exact cohort minus frozen differences under complementary masks
were −0.02808 (paired SE 0.01832) for pairs and −0.08958 (0.03758)
for counts. Under common masks they were +0.01292 (0.00824) and
−0.02610 (0.02421). Much of the complementary count improvement was
already present online. These are four panels with strong simulated
sharing and one particle seed per panel. They give no reason to replace
the frozen control for common-array rice. Next test realistic relatedness
and longer complementary windows with repeat seeds. With at most four
typed sites here, rank four rarely needs a merge. Use the phase study
above to assess the approximation itself.

## Reproduce

Follow the [pilot setup](../README.md#reproduce) for data and dependencies.
Point BASE and NEW at the corresponding built tsls source directories
with matching Python ABI, and THREAD_PYTHON at the study interpreter.
Run from the repository root.

```sh
out=results/threading/native
PYTHONPATH="$BASE" uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_native.py --baseline > "$out/before.jsonl"
PYTHONPATH="$NEW" uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_native.py > "$out/after.jsonl"
PYTHONPATH="$NEW" uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_native.py --phase > "$out/phase.jsonl"
OPENBLAS_NUM_THREADS=1 PYTHONPATH="$NEW" uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_compare.py > "$out/cohort.jsonl"
```
