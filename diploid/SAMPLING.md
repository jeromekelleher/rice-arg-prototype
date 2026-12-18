# Overnight diploid sampling check

[Overnight results](../results/sampling/README.md) cover all 64 queries and 26 repeats.

Can 32 proposals give useful paired copying paths on a fixed donor ARG?
Allow **eight hours elapsed**, including setup and reporting, on up to
four CPUs with one BLAS thread and 12 GiB total memory. Use the existing
[tsls #53](https://github.com/tskit-dev/tsls/pull/53) API on top of
[#52](https://github.com/tskit-dev/tsls/pull/52). No new sampler API,
simulation campaign or whole-arm runs are needed.

## Run these 64 queries

* **Rice, 16 queries.** Reuse the [pilot and distal windows](../scripts/dip48.py)
  at 10,000 sites, all 37,870 donors and targets 0–7. The observed
  heterozygote counts are (0, 0, 3, 36, 0, 0, 0, 2) and
  (1, 0, 2, 25, 5, 0, 1, 0). Run target 3 first in each window.
  Compare hidden counts to WGS and treat WGS phase as a proxy.
* **Simulated humans, 48 queries.** Reuse [panels 70 and 71](../scripts/dip48_sim.py)
  for each of pan, split and mix. Take targets 0 and 6 on both 25- and
  100-marker masks, each on the true and inferred donor ARG. Keep phase
  and hidden genotypes for scoring only.

Use conserving copying at rank four and the respective runners' rates.
For each query run the deterministic smoother once. At 0–1 heterozygotes
draw 32 exact pairs directly. Otherwise compare merge-history and
adjacent-link proposals with the same draw budget. Also draw exact
pairs through four heterozygotes as a check. Save the first eight draws
as a cheaper comparison. Normalise weights in log space, keeping zero
weights. Count all-zero batches as failures.

## Keep the run bounded

1. **First 30 minutes.** Check inputs and typed counts, time eight draws
   per method on both difficult rice cases and one dense human case per
   tree type. Count these draws towards the run. Forecast remaining time
   from measured wall time, including score extraction.
2. **Until hour seven.** Interleave species and keep method pairs together.
   Complete eight draws everywhere before extending to 32. If behind,
   prioritise target 3 and panel 70 across all histories. If ahead,
   repeat those cases with an independent seed. Checkpoint each batch.
   Use one worker initially and add workers only within measured memory.
3. **Final hour.** Stop sampling, summarise completed pairs and list
   timeouts and skipped cases. Enforce an eight-hour external timeout
   on the entire job. Keep a partial summary after every batch.

## Morning decision

Report ESS, largest weight, effective pairs per second, peak memory,
hidden dosage RMSE and same-phase Brier at heterozygote lags 1 and 4.
Use paired weighted draws for these events and compare adjacent links
and dosage with the smoother. Separate target 3 and show results by
heterozygote count and ARG source. Omit undefined links.

Flag a 32-draw batch if ESS is below 8 or one draw carries over 25% of
the mass. Prefer the faster method per effective pair where weights
remain stable and predictions agree with exact controls within sampling
error. If both collapse on dense queries, report where that starts.
This screen decides whether longer runs are warranted. It cannot
establish whole-arm calibration.

## Reproduce

Use the [dip48 inputs](../results/dip48/README.md) with the two
10,000-site trees in work/allnodes and the six existing donor panels
under work/joint/panels. Set TSLS to the built source checkout and
PYTHON to its Python interpreter. This run used the combined source
tree from #52 (ab10274) and #53 (9eb1f08), obtained with git merge-tree
and built with the matching tskit submodule. Check that the interpreter
loads both DiploidPathSampler and LogLikelihood.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH="$TSLS"
timeout -k 30s 8h uv run --no-project --python "$PYTHON" python scripts/diploid_sampling.py
```

The [runner](../scripts/diploid_sampling.py) stops dispatching after
seven hours and writes work/sampling/scores.csv and
[summary](../scripts/diploid_sampling_report.py) CSV after each query
batch. Checkpoint arrays stay local. Rerun with the same inputs to
resume, reducing --hours by elapsed time. Use a fresh --folder when
changing inputs, code or rates. Pass --workers 1 for a serial run.
The repeat column distinguishes independent seeds. Draw counts within
a repeat are cumulative prefixes. Compare only matching query sets.
Time columns are cumulative seconds for the method including extraction
of draws, excluding index setup, disk I/O and final scoring.
