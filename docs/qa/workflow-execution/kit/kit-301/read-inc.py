#!/usr/bin/env python3 -I
"""KIT-301 section 6 (plan audit K301-P05): the incomplete-feature (inc) and complete-feature (comp) read of C* for C7.

A READ of the committed KIT-210 per-replicate rows (docs/qa/workflow-execution/kit/kit-210/rows/a-*.tsv.gz). Standard
library only; no R; nothing is simulated. Declared before any row is read:

Inputs: the part-A files (a-*.tsv.gz) of kit-210/rows, listed with their SHA-256 in input-sha256.txt (committed first).
Rows used: variant == "base", rep <= 400 (the counted replicates), mask != "none", stratum in {"inc", "comp"}.
Unit: (cell, mask). Arms: S, C6, C7, C4b. For an arm c the rows are those with corr == c and fset == c, paired per
replicate (cell, variant, rep, mask) with the rows corr == "S" and fset == c (S on the arm's own feature set, as
score-k210.R does, score-k210.R:106-108 and :811-815). A replicate counts only if both values are finite.
Quantities per unit, arm and stratum: n (pairs), mean Cstar and mean slope of the arm, 1 - mean slope (labelled), mean
Cstar of S on the same set, and the paired difference arm minus S in Cstar: mean, standard error, the one-sided upper
limit at alpha 0.05/6 and the Bonferroni lower limit at alpha 0.05/(456 x 6) (score-k210.R summarise(upper_alpha =
0.05/6, bonf_divisor = 456*6), K_FAMILIES = 6, FAMILY = 456), and the K-adjusted two-sided interval at 0.05/6 (mean +-
qt(1 - 0.05/12, n-1) x se). The t quantile is computed here (regularised incomplete beta, bisection).
The counted figure is NOT this read: it is results/cells.tsv Cstar, stratum all, quoted unchanged in the ticket.
Prediction (prediction.md, committed before this script is run): in every unit where C7, C6 and S all have an inc value
(n >= 100 pairs), |mean Cstar(C7) - mean Cstar(C6)| <= 0.005 and |mean Cstar(C7) - mean Cstar(S on C7's set)| <= 0.005.
Output: per-unit.tsv and prediction-check.txt in the directory given as argument.
"""
import gzip, math, os, sys, csv, glob, collections

ROWS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "kit-210", "rows")
ALPHA, K, FAMILY = 0.05, 6, 456
ARMS = ["C6", "C7", "C4b"]


def betacf(a, b, x):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 400):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = d if abs(d) > tiny else tiny
        c = 1.0 + aa / c; c = c if abs(c) > tiny else tiny
        d = 1.0 / d; h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = d if abs(d) > tiny else tiny
        c = 1.0 + aa / c; c = c if abs(c) > tiny else tiny
        d = 1.0 / d; delta = d * c; h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return h


def ibeta(a, b, x):
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lb) * betacf(a, b, x) / a
    return 1.0 - math.exp(lb) * betacf(b, a, 1.0 - x) / b


def tcdf(t, df):
    x = df / (df + t * t)
    p = 0.5 * ibeta(df / 2.0, 0.5, x)
    return 1.0 - p if t > 0 else p


def qt(p, df):
    lo, hi = -1e3, 1e3
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if tcdf(mid, df) < p: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def fin(x):
    try:
        v = float(x)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def main(out):
    files = sorted(glob.glob(os.path.join(ROWS, "a-*.tsv.gz")))
    # data[(cell, mask, stratum, arm)][(rep, file)] = {"arm": (cstar, slope), "S": (cstar, slope)}
    data = collections.defaultdict(lambda: collections.defaultdict(dict))
    for f in files:
        with gzip.open(f, "rt") as h:
            rd = csv.DictReader(h, delimiter="\t")
            for r in rd:
                if r["variant"] != "base" or r["mask"] == "none" or r["stratum"] not in ("inc", "comp"):
                    continue
                if int(r["rep"]) > 400:
                    continue
                arm = r["fset"]
                if arm not in ARMS or r["corr"] not in ("S", arm):
                    continue
                key = (r["cell"], r["mask"], r["stratum"], arm)
                side = "S" if r["corr"] == "S" else "arm"
                data[key][int(r["rep"])][side] = (fin(r["Cstar"]), fin(r["slope"]))
    rows = []
    for key in sorted(data):
        cell, mask, stratum, arm = key
        pairs = [(v["arm"], v["S"]) for v in data[key].values() if "arm" in v and "S" in v
                 and None not in v["arm"] and None not in v["S"]]
        n = len(pairs)
        if n < 2:
            rows.append([cell, mask, stratum, arm, n] + ["NA"] * 12)
            continue
        cs_a = sum(p[0][0] for p in pairs) / n
        sl_a = sum(p[0][1] for p in pairs) / n
        cs_s = sum(p[1][0] for p in pairs) / n
        d = [p[0][0] - p[1][0] for p in pairs]
        m = sum(d) / n
        sd = math.sqrt(sum((x - m) ** 2 for x in d) / (n - 1))
        se = sd / math.sqrt(n)
        up = m + qt(1 - ALPHA / K, n - 1) * se
        lb = m - qt(1 - ALPHA / (FAMILY * K), n - 1) * se
        t2 = qt(1 - ALPHA / (2 * K), n - 1)
        rows.append([cell, mask, stratum, arm, n, cs_a, sl_a, 1 - sl_a, cs_s, m, se, up, lb, m - t2 * se, m + t2 * se, ""])
    hdr = ["cell", "mask", "stratum", "arm", "n_pairs", "arm_mean_Cstar", "arm_mean_slope", "arm_one_minus_slope",
           "S_mean_Cstar_on_arm_set", "diff_mean_arm_minus_S", "diff_se", "diff_upper_K", "diff_lower_bonf_K",
           "diff_2s_lo_K", "diff_2s_hi_K", "note"]

    def fmt(x):
        return "%.6g" % x if isinstance(x, float) else str(x)
    with open(os.path.join(out, "per-unit.tsv"), "w") as h:
        h.write("\t".join(hdr) + "\n")
        for r in rows:
            h.write("\t".join(fmt(x) for x in r) + "\n")
    # prediction
    idx = {(r[0], r[1], r[2], r[3]): r for r in rows}
    lines, checked, failed = [], 0, 0
    for (cell, mask, stratum, arm), r in sorted(idx.items()):
        if arm != "C7" or stratum != "inc" or r[4] < 100:
            continue
        c6 = idx.get((cell, mask, "inc", "C6"))
        if c6 is None or c6[4] < 100 or r[5] == "NA" or c6[5] == "NA":
            continue
        d67 = r[5] - c6[5]
        d7s = r[5] - r[8]
        ok = abs(d67) <= 0.005 and abs(d7s) <= 0.005
        checked += 1
        failed += (not ok)
        lines.append("%s\t%s\tn=%d\tC7=%.5f\tC6=%.5f\tS=%.5f\tC7-C6=%.5f\tC7-S=%.5f\t%s" % (
            cell, mask, r[4], r[5], c6[5], r[8], d67, d7s, "within" if ok else "OUTSIDE"))
    with open(os.path.join(out, "prediction-check.txt"), "w") as h:
        h.write("units checked: %d; outside 0.005: %d\n" % (checked, failed))
        h.write("\n".join(lines) + "\n")
    print("pairs files:", len(files), "units checked:", checked, "outside:", failed)


if __name__ == "__main__":
    main(sys.argv[1])
