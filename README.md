# Rice ARG prototype

See the [experiment summary](SUMMARY.md) for the main results, limitations and current direction.

See [unphased threading results](results/threading/README.md) for whole-graph sampling, replay and joint predictions for up to 50 accessions.

See [terminal mutation inheritance](diploid/TERMINAL.md) for singleton placement and dosage calibration.

See [where inference loses accuracy](diploid/INFERENCE.md) for topology, unary ancestry and phase diagnostics.

See [the breakpoint experiments](diploid/BREAKPOINTS.md) for the effects of tsinfer on joint inference.

See [which part of the ARG improves joint inference](diploid/FOLLOWUP.md) for matched sample controls and adaptive merging.

See [joint ARG-LS results](diploid/JOINT.md) for frozen simulation comparisons and full-arm rice inference.

See [simulated truth benchmarks](diploid/KNOWN.md) for joint imputation and phasing against Beagle.

See [adaptive diploid inference on changing ARGs](diploid/ADAPTIVE.md) for all-node compression measurements and error checks.

See [tree-compressed diploid inference](diploid/TREE.md) for joint phasing and imputation on a full rice chromosome arm.

See [ARG-conditioned copying](results/lineage/README.md) for a generative imputation model and [Viterbi sample matching](results/paths/README.md) for experiments on tsinfer paths and population structure.

See [weighted copying on the rice ARGs](results/weights/README.md) for the tsls implementation checks and comparison with phased Beagle.

See the [completed four-arm analysis](results/rice-arms/README.md) for validation, imputation, threading, map comparisons and performance.

See [development tsinfer runs](INFERENCE.md) for donor-only ARG inference and performance measurements.

Use a pre-existing rice tree sequence to impute SNP-array genotypes and place new haplotypes into its trees. The [experiment report](REPORT.md) gives the benchmark design, results and limitations. The [accuracy table](results/accuracy.csv) contains metrics at WGS sites absent from the array. The original tsinfer inference and HDRA conversion scripts are archived under [provenance](provenance/).

## Inputs and environments

The experiments expect the sibling `../rice-data/` directory. They read `chr2_first_10k.trees`, `chr2_first_10k.vcz/`, indexed `chr_2.conca.bcf`, and `hdra/{GSE71553.vcz,arg-markers.tsv,truth-pairs.tsv}`. The disjoint-interval replication additionally reads the existing `../rice-data/run/pilot/test.trees` and `test.vcz/`. The data files and generated trees stay in the local workspace. For the original GEO download, run `provenance/hdra/download.sh`, then `convert.py` in that directory with the data environment. The converter writes `GSE71553.vcz/` beside itself. The archived notes retain paths relative to the original rice-data workspace. The [archived inference scripts](provenance/run/) document how the original ARG was made.

- Data extraction used Python 3.12, tskit 1.0.4, Zarr 2.18.7, NumPy 2.5.5 and numcodecs 0.15.2.
- The matching environment uses tskit 1.0.4, NumPy 2.5.4, and a native tsls build at commit `dddf1e81408a6c7e7e644a08794a6f170c42dde2` on the `struct-per-operation` branch. This revision has `Index`, `Viterbi`, `AlleleProbabilities` and `PathSampler`. [Pinned tsls source](https://github.com/jeromekelleher-bot/tsls/tree/dddf1e81408a6c7e7e644a08794a6f170c42dde2)
- The comparator uses bcftools 1.19, Java 21 and Beagle 5.5 build 27Feb25.75f. The run script verifies the JAR SHA-256. [Beagle distribution and algorithm citations](https://faculty.washington.edu/browning/beagle/beagle.html)

## Run

From this checkout, `scripts/run-study.sh` runs the analysis against the existing ARG. Set `DATA_PYTHON` and `TSLS_PYTHON` to use your own environments. Defaults point to the working environments on this VM. The full-cohort and ensemble stages checkpoint to `work/`. A clean work directory gives an independent rerun. Keep separate work directories/checkouts when changing inputs or parameter definitions to avoid reusing caches from an earlier design.

For the short benchmark, run the first four data preparation steps in the script, followed by `calibrate.py`, `impute.py observed`, `thread.py viterbi` and `evaluate.py`. See [the sequence of commands](scripts/run-study.sh) for the complete controls, post-hoc updates, and 32 sampled ARGs.

The figures can be regenerated from the versioned results with `uv run --no-project --python 3.12 --with matplotlib==3.10.8 python experiments/figure.py`.

## Outputs

| Path under this checkout | Use |
|---|---|
| `work/rice-arg-hdra.trees` | Full original WGS backbone with 1,568 diploid array placements |
| `work/rice-arg-hdra-paths.trees` | Alternative full-backbone tree with revised posterior-guided copying paths and corrections for measured array calls |
| `work/rice-arg-hdra-samples.tsv` | Array sample names, tskit individual IDs and haplotype node IDs |
| `work/resolved-frozen.npz` | Conditional haplotype ALT probabilities (array × haplotype × WGS site), accession names, genomic positions, original and augmented typed phases, and typed-site indices |
| `work/observed.npz` | Fully phase-marginalised diploid genotype probabilities for the 50 benchmark targets, in `work/queries.npz` sample and position order |
| `work/ensemble/draw-*.trees` | Separate realizations of sequential posterior copying paths |
| `results/` | Versioned calibration, accuracy, uncertainty, timing and integrity checks |

For a declared older accession, `time_older_than(ts, arrival_time, descendant_ids)` computes a strict time floor from WGS or array identifiers; pass the resulting time to `thread_batch`. The [chronology control](experiments/age_check.py) exercises late insertion and the older-donor restriction.

A single tree sequence stores a hard allele state for each sample at each site. Use the sidecar for dosages and uncertainty. Join it to the tree by array accession and genomic position. WGS and array observations of the 50 shared accessions have distinct individuals in the restored tree. For evaluation, use the donor-pruned benchmark outputs.

To look up the posterior dosages for one accession in genomic order:

```python
import numpy as np
import tskit

ts = tskit.load("work/rice-arg-hdra.trees")
with np.load("work/resolved-frozen.npz") as s:
    row = s["names"].tolist().index("IRGC122095")
    positions = s["pos"]
    ref_alt = s["alleles"]
    expected_alt_copies = s["alt_probability"][row].astype("f4").sum(axis=0)
    assert np.array_equal(positions, ts.sites_position)
```

Array-branch mutation metadata in the restored tree records `array_genotype` or `imputed` evidence. An observed heterozygote has measured diploid genotype and inferred haplotype phase. The sidecar distinguishes every actually typed call from a subsequent update, including inputs that agree with the copied path and require no mutation row.
