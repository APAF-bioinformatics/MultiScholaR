#!/usr/bin/env python3 -I
"""KIT-301 (re-check RC1-03): across-unit figures of the C* inc read, computed from per-unit.tsv (the committed output
of read-inc.py, version 1, which stays as committed). Every number the ticket quotes for the across-unit picture comes
from the file this writes (across-unit.txt). Standard library only.
Units: rows of per-unit.tsv with stratum "inc" and a numeric arm mean (n_pairs >= 2). Material edge 0.02, serious
edge 0.10 (KIT-210). Quantities: per arm (C7, C6, C4b) and for S on C7's feature set: number of units, median and
mean of the unit mean Cstar, units at or above 0.02 and at or above 0.10, the largest and its unit. For C7 minus S
(paired, per unit): units with the K-adjusted one-sided upper limit below 0.02, the largest such upper limit,
units with the K-adjusted two-sided interval wholly below 0 and wholly above 0, and the units where
|C7 - S| > 0.005 with their intervals. C4b's mean with and without its two largest-|value| units.
"""
import csv, hashlib, os, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def num(x):
    try:
        v = float(x)
    except ValueError:
        return None
    return v


def main():
    path = os.path.join(HERE, "per-unit.tsv")
    digest = hashlib.sha256(open(path, "rb").read()).hexdigest()
    rows = [r for r in csv.DictReader(open(path), delimiter="\t") if r["stratum"] == "inc"]
    by = {}
    for r in rows:
        if num(r["arm_mean_Cstar"]) is None:
            continue
        by[(r["cell"], r["mask"], r["arm"])] = r
    out = ["per-unit.tsv sha256 %s" % digest, "stratum inc; units with a value only"]

    def block(label, getter, arm):
        vals = [(getter(r), r["cell"] + " " + r["mask"]) for k, r in sorted(by.items()) if k[2] == arm and getter(r) is not None]
        v = [x[0] for x in vals]
        mx = max(vals)
        out.append("%s: units %d; median %.4f; mean %.4f; at or above 0.02: %d; at or above 0.10: %d; largest %.4f (%s)" % (
            label, len(v), statistics.median(v), sum(v) / len(v), sum(x >= 0.02 for x in v), sum(x >= 0.10 for x in v), mx[0], mx[1]))
        return vals

    block("C7 mean Cstar", lambda r: num(r["arm_mean_Cstar"]), "C7")
    block("S on C7's set, mean Cstar", lambda r: num(r["S_mean_Cstar_on_arm_set"]), "C7")
    block("C6 mean Cstar", lambda r: num(r["arm_mean_Cstar"]), "C6")
    c4 = block("C4b mean Cstar", lambda r: num(r["arm_mean_Cstar"]), "C4b")
    big = sorted(c4, key=lambda x: -abs(x[0]))[:2]
    rest = [x[0] for x in c4 if x not in big]
    out.append("C4b two largest |value| units: %s; mean without them %.4f; median %.4f" % (
        "; ".join("%s %.3f" % (b[1], b[0]) for b in big), sum(rest) / len(rest), statistics.median(x[0] for x in c4)))
    d = [(r, num(r["diff_mean_arm_minus_S"]), num(r["diff_upper_K"]), num(r["diff_lower_bonf_K"]), num(r["diff_2s_lo_K"]),
          num(r["diff_2s_hi_K"])) for k, r in sorted(by.items()) if k[2] == "C7"]
    d = [x for x in d if x[1] is not None and x[2] is not None]
    out.append("C7 minus S (paired): units %d; K-adjusted upper limit below 0.02 in %d (largest upper limit %.4f); "
               "Bonferroni lower limit at or above 0.02 in %d; two-sided interval wholly below 0: %d, wholly above 0: %d" % (
                   len(d), sum(x[2] < 0.02 for x in d), max(x[2] for x in d), sum(x[3] >= 0.02 for x in d),
                   sum(x[5] < 0 for x in d), sum(x[4] > 0 for x in d)))
    sixes = [x for x in d if abs(x[1]) > 0.005 and int(x[0]["n_pairs"]) >= 100]
    out.append("units with n >= 100 and |C7 - S| > 0.005: %d" % len(sixes))
    for x in sixes:
        out.append("  %s %s n=%s diff %.4f interval %.4f to %.4f" % (x[0]["cell"], x[0]["mask"], x[0]["n_pairs"], x[1], x[4], x[5]))
    c6 = {(r["cell"], r["mask"]): num(r["arm_mean_Cstar"]) for k, r in by.items() if k[2] == "C6"}
    dd = [abs(num(r["arm_mean_Cstar"]) - c6[(r["cell"], r["mask"])]) for k, r in by.items()
          if k[2] == "C7" and (r["cell"], r["mask"]) in c6 and int(r["n_pairs"]) >= 100]
    out.append("|C7 - C6| over units with n >= 100: units %d, largest %.4f" % (len(dd), max(dd)))
    open(os.path.join(HERE, "across-unit.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


main()
