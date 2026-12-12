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

The runner accepts chromosome, number of input records (or `full`) and thread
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
matching cache is 256 MiB for 10K, 4 GiB for 100K–250K and 16 GiB for 500K or whole
chromosomes. The full-chromosome cache is a projection from chunk dimensions.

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

## Scaling decision on this VM

Run `bash scripts/continue-rice.sh` after launching the 12-thread 100K job.
The queue waits for validation, repeats the 10K job with four threads for
comparison, then uses the default 16 threads for chromosome 2 and chromosome 3
sequentially. The latter requires a successful chromosome 3 conversion status.
Each queued run gets a 100 GiB systemd memory limit to leave room for the VM.
A failure stops the queue for inspection. For the 100K fallback the validated
chromosome 2 pilot is reused. Keep all data products local.

The scheduling heuristic fits a separate power law per stage to the 10K and
100K wall times, assuming at least linear growth. It uses chromosome 2 as
a proxy for both chromosomes. Prefer full chromosomes, then 500K and 250K
record prefixes, with a 100K fallback. Use 48 hours per chromosome as a
planning target. It does not kill a running job on a timer. Two observations,
different cache sizes and concurrent conversion make long extrapolations
uncertain. Inspect the logs for the actual number of intervals, time per
stage and memory growth. A subset output covers only the recorded intervals,
even when the tree sequence length is that of the whole chromosome.
