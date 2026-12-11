"""Same chip observations for Beagle, including cohort and thinning controls."""

import gzip
import numpy as np

q = np.load("work/queries.npz")
c = np.load("work/cohort.npz")
seq = np.array(["0/0", "0/1", "1/1", "./."])
for tag in ("thin", "cohort", "cohort-thin"):
    obs = c["doses"].copy()
    if "thin" in tag:
        obs[np.random.default_rng(763).random(obs.shape) < 0.5] = -1
    use = c["targets"] if tag == "thin" else np.arange(len(obs))
    with gzip.open("work/targets.vcf.gz", "rt") as f:
        meta = [line for line in f if line.startswith("##")]
    with gzip.open(f"work/targets-{tag}.vcf.gz", "wt") as f:
        f.writelines(meta)
        f.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(c["names"][use])
            + "\n"
        )
        for j, s in enumerate(q["ids"]):
            fields = ["2", str(q["pos"][s]), ".", *q["alleles"][s], ".", ".", ".", "GT"]
            f.write("\t".join(fields + list(seq[obs[use, j]])) + "\n")
