# KIT-303 stage 1, part 1: KIT-210's committed rows (part A, base variant). Stdlib only.
# Usage: python3 -I read-rows.py <kit-210 dir> <out dir>
import csv, glob, gzip, math, os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from formula import rate, b2

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
# cell: (d, k, features per corrected assay p, role)
CELLS = {
    "P0": (10, 2, 3000, "read"), "P1": (6, 2, 3000 * 2, "read"), "P2": (4, 2, 3000, "read"),
    "L2": (10, 2, 250, "read"), "M2": (8, 2, 150, "read"),
    "P3": (15, 2, 6000, "p1"), "P4": (45, 2, 5000, "p1"), "L1": (62, 2, 250, "p1"), "M1": (176, 2, 150, "p1"),
    "P0lo": (10, 2, 3000, "p1"), "P0hi": (10, 2, 3000, "p1"),
    "P0r": (10, 2, 3000, "rep"), "P5": (14, 2, 3000, "rep"), "P4b": (45, 4, 5000, "p1b"),
    "L1b": (62, 2, 250, "p1b"), "M1b": (176, 15, 150, "rep"),
}
PRED_P1 = {"P3": 0.0685, "P4": 0.0554, "L1": 0.0539, "M1": 0.0513, "P0lo": 0.0808, "P0hi": 0.0808}
PRED_B2 = {"P3": 0.8664, "P4": 0.9552, "L1": 0.9600, "P0lo": 0.7995, "P0hi": 0.7995, "P4b": 0.9103, "L1b": 0.9600}


def fnum(x):
    try:
        v = float(x)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def mean_se(v):
    n = len(v)
    if n == 0:
        return None, None, 0
    m = sum(v) / n
    s = math.sqrt(sum((a - m) ** 2 for a in v) / (n - 1)) if n > 1 else float("nan")
    return m, s / math.sqrt(n) if n > 1 else float("nan"), n


acc = collections.defaultdict(list)
for fn in sorted(glob.glob(os.path.join(src, "rows", "a-*.tsv.gz"))):
    cell = os.path.basename(fn).split("-")[1]
    with gzip.open(fn, "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            if x["variant"] != "base" or x["part"] != "A" or x["fset"] != "C3":
                continue
            m, c, s = x["mask"], x["corr"], x["stratum"]
            rep = (x["cell"], x["mask"], x["rep"], c, s)
            for col in ("null_rate", "fdp", "n_tested", "B2", "RSS", "n_called"):
                v = fnum(x[col])
                if v is not None:
                    acc[(cell, m, c, s, col)].append(v)

def get(cell, mask, corr, stratum, col):
    return mean_se(acc.get((cell, mask, corr, stratum, col), []))

rows = []
for cell, (d, k, p, role) in CELLS.items():
    ns, nse, n = get(cell, "none", "S", "filt", "null_rate")
    no, _, _ = get(cell, "none", "O", "filt", "null_rate")
    fs, _, _ = get(cell, "none", "S", "filt", "fdp")
    fo, _, _ = get(cell, "none", "O", "filt", "fdp")
    bs, bse, nb = get(cell, "none", "S", "all", "B2")
    rss_s, _, _ = get(cell, "none", "S", "all", "RSS")
    rss_o, _, _ = get(cell, "none", "O", "all", "RSS")
    rows.append(dict(cell=cell, role=role, d=d, k=k, p=p, n_reps=n,
                     null_S=ns, null_S_se=nse, null_O=no, fdp_S=fs, fdp_O=fo,
                     formula_unmod=rate(d, k), pred_P1=PRED_P1.get(cell),
                     B2_S=bs, B2_se=bse, RSS_ratio=(rss_s / rss_o if rss_s and rss_o else None),
                     formula_B2=b2(d, k, p), pred_B2=PRED_B2.get(cell)))

def judge(diff, tight, loose):
    a = abs(diff)
    return "pass" if a <= tight else ("middle (reported, explanation re-opened)" if a <= loose else "FAIL (stop)")

with open(os.path.join(out, "read-rows.tsv"), "w") as f:
    cols = ["cell", "role", "d", "k", "p", "n_reps", "null_S", "null_S_se", "null_O", "fdp_S", "fdp_O", "formula_unmod",
            "pred_P1", "P1_diff", "P1_verdict", "B2_S", "B2_se", "RSS_ratio", "formula_B2", "pred_B2", "B2_diff", "B2_verdict"]
    f.write("\t".join(cols) + "\n")
    for r in rows:
        if r["null_S"] is None:
            continue
        p1d = r["null_S"] - r["pred_P1"] if r["pred_P1"] is not None else None
        b2d = r["B2_S"] - r["pred_B2"] if (r["pred_B2"] is not None and r["B2_S"] is not None) else None
        if p1d is None:
            p1v = "shown/reported"
        elif r["cell"] == "P3":
            p1v = judge(p1d, 0.004, 0.008)
        else:
            p1v = judge(p1d, 0.004, 0.008).replace("FAIL (stop)", "off (consistency check only)")
        if b2d is None:
            b2v = "shown/reported"
        else:
            loose = 0.020 if r["cell"] in ("P4b", "L1b") else 0.010
            tight = 0.010 if r["cell"] in ("P4b", "L1b") else 0.004
            b2v = judge(b2d, tight, loose)
        vals = [r["cell"], r["role"], r["d"], r["k"], r["p"], r["n_reps"], r["null_S"], r["null_S_se"], r["null_O"],
                r["fdp_S"], r["fdp_O"], r["formula_unmod"], r["pred_P1"], p1d, p1v, r["B2_S"], r["B2_se"],
                r["RSS_ratio"], r["formula_B2"], r["pred_B2"], b2d, b2v]
        f.write("\t".join("" if v is None else ("%.5f" % v if isinstance(v, float) else str(v)) for v in vals) + "\n")

# P-2: non-increasing in d over the nested k = 2 cells
P2 = ["P0", "P1", "P2", "P3", "P4", "L1", "L2", "M1", "M2", "P0lo", "P0hi"]
by = {r["cell"]: r for r in rows if r["null_S"] is not None}
cs = sorted([c for c in P2 if c in by], key=lambda c: by[c]["d"])
viol = []
for i, a in enumerate(cs):
    for b in cs[i + 1:]:
        if by[b]["d"] > by[a]["d"] and by[b]["null_S"] > by[a]["null_S"]:
            viol.append((a, b, by[a]["null_S"], by[b]["null_S"]))
with open(os.path.join(out, "read-p2.txt"), "w") as f:
    f.write("P-2 cells by d: " + ", ".join("%s(d=%d, null=%.4f)" % (c, by[c]["d"], by[c]["null_S"]) for c in cs) + "\n")
    f.write("violations (larger d with larger null rate): %s\n" % (viol if viol else "none"))

# stratum decomposition: share of the rise of S over S0 in the rd_eq stratum (reported only)
with open(os.path.join(out, "read-strata.tsv"), "w") as f:
    f.write("cell\tmask\tS_fdp_filt\tS0_fdp_filt\tO_fdp_filt\tS_null_filt\tS0_null_filt\ttested_filt\ttested_rd_eq\tw_eq\tS_null_eq\tS0_null_eq\tshare_of_null_rise_eq\tS_fdp_eq\tS0_fdp_eq\tshare_of_fdp_rise_eq\n")
    for cell in ("P0", "P1", "P2", "P3", "P4", "L1", "L2", "M1", "M2", "P0r", "P5", "P0lo", "P0hi"):
        for mask in ("mcar2", "mcar10", "vd10", "vd25"):
            g = lambda c, s, col: get(cell, mask, c, s, col)[0]
            tf, te = g("S", "filt", "n_tested"), g("S", "rd_eq", "n_tested")
            if tf is None:
                continue
            w = (te or 0) / tf
            nS, n0 = g("S", "filt", "null_rate"), g("S0", "filt", "null_rate")
            nSe, n0e = g("S", "rd_eq", "null_rate"), g("S0", "rd_eq", "null_rate")
            fS, f0, fO = g("S", "filt", "fdp"), g("S0", "filt", "fdp"), g("O", "filt", "fdp")
            fSe, f0e = g("S", "rd_eq", "fdp"), g("S0", "rd_eq", "fdp")
            sh = lambda a, b, ae, be: (w * (ae - be) / (a - b)) if None not in (a, b, ae, be) and a != b else None
            vals = [cell, mask, fS, f0, fO, nS, n0, tf, te, w, nSe, n0e, sh(nS, n0, nSe, n0e), fSe, f0e, sh(fS, f0, fSe, f0e)]
            f.write("\t".join("" if v is None else ("%.5f" % v if isinstance(v, float) else str(v)) for v in vals) + "\n")
print("rows read:", sum(len(v) for v in acc.values()))
