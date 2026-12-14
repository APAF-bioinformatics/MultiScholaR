#!/usr/bin/env python3
"""Writes fixtures/SYNTHETIC-pca-scores.tsv: random scores in the R1 export format. SYNTHETIC: no real
sample, no real score. Seeded; the orientation of each component is random so that the sign rule is exercised."""
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {  # set: (groups, samples, first-group order irrelevant)
    "p15": (["H1E_B", "H1E_C", "H1E_D", "H1E_E"], 16), "tmt": (["L0125", "L05", "L0667", "L1", "Norm"], 50),
    "seqc": (["A", "B", "C", "D"], 16), "A15": (["D5", "D6", "F7", "M8"], 180), "lipid_full": (["A", "B"], 64)}
rnd = random.Random(295)
rows = ["\t".join(["set", "unit", "option", "sample", "group", "PC1", "PC2", "var_share_PC1", "var_share_PC2",
                   "n_samples_retained", "n_common_features"])]
for s, (groups, n) in SETS.items():
    cen = {g: (rnd.uniform(-3, 3), rnd.uniform(-3, 3)) for g in groups}
    for opt, spread, flip in (("none", 1.6, (rnd.choice((-1, 1)), rnd.choice((-1, 1)))),
                              ("groups_all_features", 0.9, (rnd.choice((-1, 1)), rnd.choice((-1, 1))))):
        for i in range(n):
            g = groups[i % len(groups)]
            x = (cen[g][0] + rnd.gauss(0, spread)) * flip[0]
            y = (cen[g][1] + rnd.gauss(0, spread)) * flip[1]
            rows.append("\t".join([s, "synthetic-u1", opt, f"S{i + 1:03d}", g, f"{x:.4f}", f"{y:.4f}", "0.3120",
                                   "0.1840", str(n), "1000"]))
os.makedirs(os.path.join(HERE, "fixtures"), exist_ok=True)
with open(os.path.join(HERE, "fixtures", "SYNTHETIC-pca-scores.tsv"), "w", encoding="utf-8", newline="") as fh:
    fh.write("\n".join(rows) + "\n")
