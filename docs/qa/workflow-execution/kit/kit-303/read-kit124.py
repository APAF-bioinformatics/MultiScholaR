# KIT-303 stage 1, part 2: KIT-124's committed cell tables, judged against P-K (stdlib only).
# Usage: python3 -I read-kit124.py <kit-124/scored/final-20261118 dir> <out dir>
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from formula import rate

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
CELLS = {"C0": 10, "C1": 22, "C2": 10, "C4": 10, "C7": 15, "S1": 4, "S2": 10, "S4": 10}
table = {}
for sim in ("s1", "s2", "s4"):
    with open(os.path.join(src, sim, "k124-cells.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["subset"] != "full" or r["cell"] not in CELLS:
                continue
            table[(sim, r["cell"], r["arm"])] = r
lines = []
with open(os.path.join(out, "read-kit124.tsv"), "w") as f:
    f.write("sim\tcell\td\tmean_k_arm8\tnull05_arm2\tnull05_arm3\tnull05_arm8\tnull05_arm10\tse_arm8\tse_arm10\tdiff_10_8\tformula_excess\tP-K1\tdiff_3_8\tP-K2\tdiff_8_2\tP-K3\n")
    for sim in ("s1", "s2", "s4"):
        for cell, d in CELLS.items():
            g = lambda arm, col: float(table[(sim, cell, arm)][col]) if (sim, cell, arm) in table and table[(sim, cell, arm)][col] not in ("", "NA") else None
            n2, n3, n8, n10 = (g(a, "null05") for a in ("2", "3", "8", "10"))
            k8 = g("8", "mean_k")
            if None in (n8, n10) or k8 is None:
                continue
            kr = int(round(k8))
            ex = (rate(d, kr) - 0.05) if kr >= 1 and rate(d, kr) is not None else None
            diff = n10 - n8
            if k8 < 1:
                v1 = "n/a (mean_k < 1)"
            elif sim == "s2" and ex is not None:
                v1 = "pass" if (diff > 0 and diff >= 0.5 * ex) else "FAIL"
            else:
                v1 = "pass (sign)" if diff > 0 else "FAIL (sign)"
            d38 = (n3 - n8) if n3 is not None else None
            v2 = ("n/a" if (sim != "s2" or k8 < 1 or d38 is None) else ("pass" if d38 > 0 else "FAIL"))
            d82 = (n8 - n2) if n2 is not None else None
            v3 = "n/a" if d82 is None else ("pass" if abs(d82) <= 0.015 else "FAIL")
            vals = [sim, cell, d, k8, n2, n3, n8, n10, g("8", "null05_se"), g("10", "null05_se"), diff, ex, v1, d38, v2, d82, v3]
            f.write("\t".join("" if v is None else ("%.5f" % v if isinstance(v, float) else str(v)) for v in vals) + "\n")
print("ok")
