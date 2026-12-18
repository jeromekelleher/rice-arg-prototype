# Paired posterior paths on fixed donor ARGs

**Use merge histories first when paired paths are needed. Keep the
smoother for marginal predictions.** Merge histories produced more
effective draws per CPU second on both workloads. The repeat runs show
that 32 proposals can still miss substantial phase uncertainty. Test
weight stability before relying on any individual query.

[Design and reproduction](../../diploid/SAMPLING.md) · [Query scores](scores.csv) · [Summary by tree, density and heterozygote count](summary.csv)

## First seed, 32 draws

Compare the same six rice queries with at least two typed heterozygotes
and all 48 simulated human queries. RMSE pools hidden genotypes. Brier
scores pool same-phase events at adjacent heterozygotes and four links
apart. Lower is better. Rice uses WGS phase as a proxy. The smoother
only supplies adjacent links.

| Panel | Method | CPU s | Effective draws/s | RMSE | Adjacent Brier | Lag 4 Brier | Flagged |
|---|---|---:|---:|---:|---:|---:|---:|
| Rice | Smoother | 47 | | 0.10966 | 0.21768 | | |
| Rice | Merges | 4,390 | 0.038 | 0.11021 | 0.22764 | 0.24695 | 0/6 |
| Rice | Links | 5,639 | 0.025 | 0.11361 | 0.25463 | 0.25131 | 1/6 |
| Human | Smoother | 0.98 | | 0.18932 | 0.01130 | | |
| Human | Merges | 23.3 | 50.1 | 0.19071 | 0.01296 | 0.01597 | 2/48 |
| Human | Links | 49.1 | 26.9 | 0.19303 | 0.01244 | 0.01948 | 0/48 |

The other ten rice queries had zero or one heterozygote and used direct
exact draws. On the overlapping exact controls with two to four
heterozygotes, hidden dosage RMSE for exact / merges / links was
0.06908 / 0.06856 / 0.06976 on three rice queries and
0.36036 / 0.34974 / 0.35421 on six human queries. These are noisy
32-draw predictions, with only four rice and twelve human adjacent links.
They give little power to assess phase calibration.

## Where the weights concentrate

Flag a batch if effective sample size (ESS) falls below eight or the
largest normalised weight exceeds 25%. For rice target 3, which
contributes 59 of 67 adjacent links, each cell shows ESS / largest weight.

| Window | H | Merges | Merges repeat | Links | Links repeat |
|---|---:|---:|---:|---:|---:|
| Pilot | 36 | 26.2 / 7% | 22.6 / 11% | 14.2 / 15% | 5.3 / 38% |
| Distal | 25 | 12.9 / 14% | 7.5 / 27% | 2.8 / 56% | 3.5 / 51% |

The distal window was harder despite fewer heterozygotes. Eight draws
there gave ESS 2.5 for merges and 1.2 for links on the first seed.
Increasing the budget helped unevenly. On simulated humans, merges
flagged the inferred admixed panel 70, target 6, at 100 markers on both
seeds. The other flag was on the true admixed panel 71, target 0, at
100 markers. Only panel 70 was repeated. Links passed all human weight
checks. ESS measures weight concentration and cannot detect an unsampled
mode. There were only six independent simulated genealogies and two
rice windows.

## Practical limits

All 64 queries and 26 independent repeats finished in about 2 h 2 min
elapsed, including the initial timing runs. The 5,792 path pairs and
64 smoothers took 6.09 CPU hours in recorded calls. Peak worker RSS
was 985 MiB on the four-CPU VM. Two initial workers were paused while
the pilot ran, inflating some wall times. Use CPU for method comparisons.
No batch had all-zero weights. Rows at 8, 16, 24 and 32 are cumulative,
so use only the last prefix for total cost.

The runner at 6e721ac used the combined tsls source tree
79d6aea35d86bb70dc5744f689dbd25fb4fb2b43. We checked donor genotypes
and positions across both trees and verified the held-out simulation
samples against the full genealogies. Each proposal recomputes its
phase distribution and samples both paths. Before expanding beyond
these windows, time a reusable phase calculation separately from the
conditional paths. On rice the 32-draw merge run already cost about
93 times one smoother call. Whole-arm accuracy and cost remain unknown.
