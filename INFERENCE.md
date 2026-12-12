# Development tsinfer runs

Use Python 3.12 with a recursive checkout of tskit-dev/tsinfer at
`06584833ee1ab8ae91f7277bd4c6d1e672d293e7`. This environment is for inference.
The downstream imputation experiments have separate dependencies and expect
the older, unfiltered sample and site order.

```bash
uv venv --python 3.12
uv pip install -e ../../tskit-dev/tsinfer 'bio2zarr[vcf]==0.2.1' vcztools==0.2.0 zarr==3.4.2 tskit==1.0.4 pytest
mkdir -p ../rice-data/run/dev
uv run python scripts/panel.py ../rice-data/chr2.vcz ../rice-data/run/dev/panel.json
uv run python scripts/check_gaps.py ../rice-data/chr2.vcz
bash scripts/run-inference.sh 2 10000 12
bash scripts/run-inference.sh 2 100000 12
```

The runner accepts chromosome, region (`left`, `right` or a prefix record count) and thread
count. The input is the full bio2zarr VCZ with INFO/AA and phased genotypes,
encoded with 1,000 variants and 1,000 samples per chunk in Zarr format 2.
Run from the checkout with GNU time. Run `bash scripts/monitor.sh` separately
during experiments to sample process counters every 30 seconds.

## Panel and data products

Reuse the same local panel file for both chromosomes. The 50 published HDRA
pairs are fixed. Sample a further 50 by identifier prefix using proportional
allocation and seed 42. The prefixes describe data sources, not ancestry.
Reject extra candidates within 1% diploid dosage disagreement of any other
individual on the chromosome 2 fingerprint. The screen used 959 common markers
across 32 chunks. Nine mandatory targets have at least one such neighbour in
the donors. Report sensitivity to these nine when evaluating real-array calls.
This screen cannot establish whether two accessions are synonyms.

All stages use the same donor-only source. Regions include both endpoints.
The runner selects one-bit encoding if all input allele counts indicate full
calls, checks phase flags, and lets tsinfer determine inference sites. The
matching cache is 256 MiB for 10K, 4 GiB for 100K–250K and 16 GiB for 500K or chromosome
arms. The arm cache is a projection from chunk dimensions.

Each run creates a fresh directory under `../rice-data/run/dev`. Require
`complete exit=0` in `status` and inspect `validation.json` before using
`result.trees`. Use `samples.tsv` to map nodes to VCZ columns and phase,
and index VCZ rows by `site_to_vcz.npy` in tree-site order. Trace each run
with `run.toml`, `run.log` and the per-stage GNU time reports. If matching
is interrupted, rerun `uv run tsinfer match /absolute/path/to/run.toml`
with the same thread and cache settings to resume from the retained group,
then run post-processing, augmentation and validation as in the runner.
Never reuse the checkpoints for a different configuration.

## Chromosome 2 pilot

The 12-thread run covered positions 364–147,132 with 18,935 diploid donors.
Of 10,000 input variants, 211 had unknown ancestral states. The 9,776
polymorphic sites yielded 7,369 ancestors. Augmentation restored 13 fixed
sites. All 370,709,430 called haplotype alleles agreed with the VCZ across
9,789 sites and 5,589 marginal trees. All 100 targets were absent.

| Stage | Wall seconds | Peak RSS (MiB) |
|---|---:|---:|
| Configuration and phase audit | 0.45 | 151 |
| Ancestor generation | 39.58 | 669 |
| Matching | 80.90 | 994 |
| Post-processing | 2.35 | 283 |
| Site augmentation | 7.70 | 467 |
| Validation | 3.88 | 275 |

The archived 0.5.1 run took 20m48s. Changes in donors, eligible sites,
hardware, threading and concurrent chromosome 3 conversion preclude
attributing the difference to tsinfer alone.

The full chromosome has 416,877 eligible SNPs with more than 200 copies
of each allele according to INFO/AC and AN. Removing any 100 diploids
leaves these sites variable if the counts are accurate. Their largest gap,
including flanks, is 52,819 bp. Expect one interval with the default
500,000 bp gap threshold. Confirm against the actual ancestor log.

## Potential upstream issues for review

1. **Example config fails to parse.** The example uses an ancestor
   genotype_encoding key rejected by Config.from_toml. Use the CLI
   `--genotype-encoding one-bit` instead. A config parsing test would catch this.
2. **Filter examples and parser compatibility.** With vcztools 0.2.0 the
   compound filter with `&&` fails at the second ampersand. The tested
   expression is `TYPE="snp" & N_ALT=1`. Test example expressions against
   the supported parser.
3. **Path resolution.** Run a config from outside its directory with relative
   source paths. The current working directory determines lookup despite the
   example promising config-relative resolution. Use absolute paths.
4. **Rerun behaviour.** Repeating `tsinfer run --force` with an existing
   ancestor store fails after site statistics. Clarify overwrite semantics
   and check existing paths before expensive reads.
5. **Ancestor bounds cost.** The bounds pass calls make_ancestor before the
   output pass computes ancestors again. Bounds took 10.85 s and output
   11.63 s. Investigate computing bounds more cheaply or reusing results
   under a memory limit.
6. **Checkpoint frequency.** Matching wrote a checkpoint for each of 962
   groups, often after adding one node. GNU time reported about 2.65 GiB
   of filesystem output during matching for a 17 MB matched file. Measure
   the tradeoff with time-based checkpoints on larger runs. The 10K chunk
   cache recorded 45,239 hits and zero misses.

## Chromosome 2 scaling pilot

The 100K prefix completed in 34m25s with 97,959 sites and 68,130 trees.
All 3,709,707,330 called donor alleles agreed. The bounds pass took 222s
and the ancestor output pass took 216s. Matching took 24m27s, including
14m57s for the final sample group. Peak matching RSS was 7.7 GiB. GNU time
reported about 42 GiB of writes during matching. The cache reported zero
misses. The 4-thread comparison was cancelled before it finished.

## Production queue

Use `bash scripts/run-arms.sh` on this VM with both validated stores, the
shared panel and the tuning inputs described below. This supersedes the
pilot extrapolation in `continue-rice.sh`, which can select whole chromosomes.
The queue uses the [RGAP centromere estimates](https://rice.uga.edu/annotation_pseudo_centromeres.shtml)
as cuts and retains all coordinates. Each arm uses the pilot's default
matching model and a 16 GiB matching cache. On the 128-core VM the arms
run concurrently, with one CPU set per arm sized roughly by record count.
Each set stays on one NUMA node. The four systemd limits total 460 GiB,
leaving about 33 GiB for the rest of the machine. Keep the queue log in
`../rice-data/run/dev/arms.log`.

| Arm | Inclusive region | Input records | CPUs | Threads | Memory limit |
|---|---|---:|---|---:|---:|
| 2-left | 2:1-13600000 | 1,001,156 | 0–23 | 24 | 96 GiB |
| 2-right | 2:13600001-35937250 | 1,689,836 | 24–63 | 40 | 132 GiB |
| 3-left | 3:1-19400000 | 1,354,755 | 64–97 | 34 | 120 GiB |
| 3-right | 3:19400001-36413819 | 1,262,068 | 98–127 | 30 | 112 GiB |

Output directories include the thread count, e.g. `chr2-left-t24`.
Site statistics and site loading are largely serial. Expect higher CPU
utilisation during ancestor bounds, ancestor construction and sample matching.

An individual failure leaves its logs and checkpoints in place and the
other arms continue running. A tree sequence retains the chromosome length
even when its inferred ancestry covers a single arm. Check
`sequence_intervals` in its metadata.

## Sample rematching and imputation with tsls 0.1.0a2

The running baselines keep their original tsinfer and tsls 0.1.0a1 environment.
Use a separate checkout and environment for subsequent experiments. The
pinned tsinfer commit contains the tsls API migration. The existing
`run-arms.sh` calls the tuning queue when all arms validate. The queue
can also start earlier and uses a lock to avoid running twice.

```bash
base=$(realpath ../rice-data/run/dev)
tune="$base/tuning"
mkdir -p "$tune/a2" work
curl -fL https://ndownloader.figshare.com/files/63259903 -o "$tune/recombination_samples.txt"
curl -fL https://www.ricediversity.org/data/sets_hydra/HDRA-G6-4-SNP-MAP.tar.gz -o "$tune/markers.tar.gz"
git -C ../../tskit-dev/tsinfer fetch upstream
git -C ../../tskit-dev/tsinfer worktree add --detach "$PWD/work/tsinfer-a2" 9ac3d2ccad187e03ead1e3b7b3b94ea92548bfba
git -C work/tsinfer-a2 submodule update --init --recursive
uv venv work/a2 --python 3.12
uv pip install --python work/a2/bin/python -e work/tsinfer-a2 tsls==0.1.0a2 tskit==1.0.4 zarr==3.4.2 vcztools==0.2.0 pytest
uv run --no-project --python work/a2/bin/python python scripts/map_trials.py "$base"
```

Start retention while all four baseline runners are active and before
any sample group finishes. It links the final ancestor checkpoint and
job list into each arm's `ancestor-checkpoint/` before rotation. The
group IDs in these scripts are specific to these input panels and builds.
The profile script requires noninteractive sudo for perf.

```bash
tmux new-session -d -s rice-save 'bash scripts/retain-ancestors.sh >work/retain.log 2>&1'
tmux new-session -d -s rice-a2 'bash scripts/tune-maps.sh >../rice-data/run/dev/tuning/a2/queue.log 2>&1'
tmux new-session -d -s rice-assess 'bash scripts/assess-arms.sh >../rice-data/run/dev/tuning/a2/assessment.log 2>&1'
uv run --no-project --python work/a2/bin/python python scripts/panel_trials.py "$base/chr2-100000-t12" "$tune/queries.npz" "$tune/a2/baseline-grid" --thread
```

### Choosing a map

Match the existing chr2 100K pilot ancestors once under a2, stopping before
group 4183. Branch that checkpoint five ways. Change only the rice sample
recombination parameter, keeping the mismatch setting fixed. Compare
default, uniform and the NAM map at 0.1, 1 and 10 times its provisional scale.
Every arm and treatment has its own output and checkpoint directory.
Validate every called donor allele before scoring.

For the variable maps, distribute the [RGP linkage lengths](https://dbarchive.biosciencedbc.jp/data/rgp-gmap/LATEST/rgp_gmap_main.zip)
(151.9 cM for chr2 and 166.8 cM for chr3, error detection on)
in proportion to [rice NAM recombination events](https://doi.org/10.6084/m9.figshare.31881931)
in 300 kb windows. This combines two populations and assumes compatible
physical coordinates. The uniform treatment uses each chromosome's
own total length. Treat the scale as experimental.

For 50 held-out WGS diploids expose only the 1,803 phased sites matching
HDRA position, REF and ALT. Sum the two posterior ALT probabilities
per site. Fix the imputation parameters at the previously calibrated values.
Rank by dosage RMSE on the remaining 96,156 sites in
`tuning/a2/ranking.csv`. The table also gives RMSE at target-variable sites.
Once the ranking is complete, each validated arm can independently start
its sample-only rerun from its retained ancestor group. If default wins,
this tests the a2 migration at default settings. The full-arm comparison
includes the version change as well as any change in map.

### Imputation and threading

On the original and selected pilot panels, sweep three copying rates
and three emission errors using the tree-node model. Also test all-node
and conserving models at the previous calibration. Read `settings.csv`
in `baseline-grid/` and `selected-grid/`. Compare frozen-panel paths to
five successive batches of ten, with and without posterior guidance,
using three seeded orders. Each new pair of nodes must decode to its
intended haplotypes, with edits only at observed markers. Record the
hard dosage RMSE, peer attachments, corrections and segment counts in
`threading.csv`. An order sensitivity check is useful when previous targets
become donors.

The assessment queue applies the selected pilot imputation settings to
both validated panels of each complete arm using identical masked targets.
Per-individual dosage arrays and `comparison.json` are under
`tuning/a2/arms/<winner>/<arm>/assessment/<setting>/`. This measures transfer
across genomic regions on the tuning individuals. Reserve the 50 real
HDRA/WGS pairs for independent evaluation. All raw results remain on the VM.

## Throughput profiles

On Linux with hardware counters and passwordless sudo for perf, start this
after the four arm runners have written their status files. The profiler
follows each run.toml across process changes and stops on runner exit.

```bash
tmux new-session -d -s rice-perf 'bash scripts/profile-arms.sh ../rice-data/run/dev/chr{2-left-t24,2-right-t40,3-left-t34,3-right-t30}'
tail -f ../rice-data/run/dev/chr2-left-t24/perf.log
```

Each arm's perf.log pairs the latest progress with 10 seconds of counters
roughly once per minute. Divide task-clock in milliseconds by 10,000 for
average cores busy in a full window. Compare progress deltas within a stage
or group. Eight-second user-cycle profiles at 49 Hz on phase changes and
every ten minutes show symbols above 1%. Raw samples are discarded.
Use resources.log alongside these windows for memory and disk activity.

Findings from the chr2 pilots include [VCZ sample selection](https://github.com/tskit-dev/tsinfer/issues/1226),
[duplicate ancestor construction](https://github.com/tskit-dev/tsinfer/issues/1227),
[one-bit allele counting](https://github.com/tskit-dev/tsinfer/issues/1229),
[serial descriptor generation](https://github.com/tskit-dev/tsinfer/issues/1230),
[checkpoint volume](https://github.com/tskit-dev/tsinfer/issues/1228) and
[Viterbi parent walks](https://github.com/tskit-dev/tsls/issues/40).
The Viterbi profile used tsls 0.1.0a1. Recheck against main before tuning.
