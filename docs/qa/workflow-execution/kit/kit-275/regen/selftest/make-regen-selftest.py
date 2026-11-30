# KIT-275 R3: the self-test of the regeneration's pure functions (regen-core.R) and of the identity gate. Standard library only: `python3 -I make-regen-selftest.py <work dir>`
# writes constructed inputs under <work>/cases/<case>/ and the predictions <work>/expected.tsv (case, key, kind, expected, tolerance). Every prediction is derived HERE by
# arithmetic from the constructed values and the declared rules (R3.2 definitions, R3.3 gate, R3.4 labels), never from a run; no random-number generator is emulated:
# the cell cases give every data set the same values, so the percentile bootstrap collapses onto the estimate; the undefined-jackknife case is predicted by the jackknife formula.
import csv, math, os, sys
from statistics import NormalDist

OUT = sys.argv[1]
FEATS = [251 + i for i in range(20)]   # 20 features of the Y assay, F0251 to F0270
def fid(j): return "F%04d" % j
expected, index = [], []
def E(case, key, kind, value, tol="1e-9"): expected.append((case, key, kind, str(value), tol))
def w(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        t = csv.writer(f, delimiter="\t", lineterminator="\n"); t.writerow(header); t.writerows(rows)

# ---- the pair (formPair) -------------------------------------------------------------------------------------------------------------------------
def side(kind, j, off):
    if kind == "P": return dict(logFC=(j - 250) * 0.5, t=(j % 5) + 1.0, p=0.01 * (j % 7 + 1), v=0.5 + 0.01 * j)
    return dict(logFC=(j - 250) * 0.2, t=((j + 2) % 5) + 1.0, p=0.01 * ((j + 1) % 7 + 1), v=0.25 + 0.02 * j)
def x_of(j): return 0.05 * (j - 250)
def pair_case(name, p_off=(), q_off=(), p_t_zero=(), p_t_na=(), p_v_na=(), p_logfc_na=(), status_p="ok", status_q="ok"):
    P, Q = [], []
    for j in FEATS:
        a, b = side("P", j, 0), side("Q", j, 0)
        p_ = "NA" if j in p_off else repr(a["p"]); q_ = "NA" if j in q_off else repr(b["p"])
        t_ = "0" if j in p_t_zero else ("NA" if j in p_t_na else repr(a["t"]))
        lf = "NA" if j in p_logfc_na else repr(a["logFC"])
        v_ = "NA" if (j in p_off or j in p_v_na) else repr(a["v"])
        P.append((fid(j), lf, t_, p_, v_))
        Q.append((fid(j), repr(b["logFC"]), repr(b["t"]), q_, "NA" if j in q_off else repr(b["v"])))
    folder = os.path.join(OUT, "cases", name)
    w(os.path.join(folder, "P.tsv"), ["feature", "logFC", "t", "p", "v"], P)
    w(os.path.join(folder, "Q.tsv"), ["feature", "logFC", "t", "p", "v"], Q)
    w(os.path.join(folder, "x.tsv"), ["feature", "x"], [(fid(j), repr(x_of(j))) for j in FEATS])
    w(os.path.join(folder, "meta.tsv"), ["status_p", "status_q"], [(status_p, status_q)])
    index.append((name, "pair"))
    Tp = [j for j in FEATS if j not in p_off]
    Tq = [j for j in FEATS if j not in q_off]
    S = [j for j in FEATS if j in Tp and j in Tq]
    E(name, "nT_P", "str", len(Tp)); E(name, "nT_Q", "str", len(Tq)); E(name, "nS", "str", len(S))
    sig = lambda s: "%d_%d_%d" % (len(s), sum(s), sum(j * j for j in s))
    E(name, "sigT_P", "str", sig(Tp)); E(name, "sigT_Q", "str", sig(Tq)); E(name, "sigS", "str", sig(S))
    E(name, "x2_250", "num", sum(x_of(j) ** 2 for j in FEATS))
    reason = "valid"
    if status_p != "ok" or status_q != "ok": reason = "journey_not_ok"
    elif not S: reason = "S_empty"
    elif any(j in p_logfc_na for j in S): reason = "nonfinite_logFC_in_S"
    E(name, "reason", "str", reason); E(name, "valid", "str", "TRUE" if reason == "valid" else "FALSE")
    if reason == "valid":
        use = [j for j in S if j not in p_t_zero and j not in p_t_na]
        E(name, "nSse", "str", len(use))
        E(name, "N_P", "num", sum((side("P", j, 0)["logFC"] / side("P", j, 0)["t"]) ** 2 for j in use))
        E(name, "N_Q", "num", sum((side("Q", j, 0)["logFC"] / side("Q", j, 0)["t"]) ** 2 for j in use))
        useu = [j for j in S if j not in p_v_na]
        E(name, "nSu", "str", len(useu))
        E(name, "U_P", "num", sum(side("P", j, 0)["v"] for j in useu)); E(name, "U_Q", "num", sum(side("Q", j, 0)["v"] for j in useu))
        E(name, "dot", "num", sum(x_of(j) * (side("P", j, 0)["logFC"] - side("Q", j, 0)["logFC"]) for j in S))
        E(name, "x2_S", "num", sum(x_of(j) ** 2 for j in S))
        E(name, "dlogfc_mean", "num", sum(side("P", j, 0)["logFC"] - side("Q", j, 0)["logFC"] for j in S) / len(S))
pair_case("fp_basic", p_off=(253,), q_off=(257, 258))              # T sets differ: S is the 17 features tested in both
pair_case("fp_empty", p_off=tuple(range(256, 271)), q_off=tuple(range(251, 256)))   # S empty: not valid
pair_case("fp_missing_t", p_t_zero=(260,), p_t_na=(262,), p_v_na=(264,))   # S_se and S_u smaller than S
pair_case("fp_notok", status_q="no_da")                            # a journey without a DA result: not valid
pair_case("fp_nofinite", p_logfc_na=(255,))                        # a non-finite logFC inside S: not valid, named
pair_case("fp_nosecond", p_off=(251,), q_off=(251,))               # an untested feature in both: S smaller than 20 by one

# ---- the gate (gateCompare): hand-built row tables --------------------------------------------------------------------------------------------------
COLS = ["tier", "design", "r", "version", "arm", "seconds", "warnings", "status", "n_tested_y", "se2_mod_y"]
def row(r, version, arm, **kw):
    d = dict(tier="D", design="D3", r=str(r), version=version, arm=arm, seconds="10.5", warnings="9", status="ok", n_tested_y="231", se2_mod_y="12.25")
    d.update(kw); return [d[c] for c in COLS]
base = [row(2001, "V1a", "LM2"), row(2001, "V1a", "GK2"), row(2001, "VD", "LM1")]
def gate_case(name, new, old, verdicts):
    folder = os.path.join(OUT, "cases", name)
    w(os.path.join(folder, "new.tsv"), COLS, new); w(os.path.join(folder, "old.tsv"), COLS, old)
    index.append((name, "gate"))
    for key, status in verdicts.items(): E(name, "gate|" + key, "str", status)
    E(name, "gate_passes", "str", "TRUE" if all(v == "equal" for v in verdicts.values()) else "FALSE")
gate_case("gate_equal", base, base, {"D|D3|2001|V1a|LM2": "equal", "D|D3|2001|V1a|GK2": "equal", "D|D3|2001|VD|LM1": "equal"})
gate_case("gate_one_column", [row(2001, "V1a", "LM2", se2_mod_y="12.2500001")] + base[1:], base, {"D|D3|2001|V1a|LM2": "differs", "D|D3|2001|V1a|GK2": "equal", "D|D3|2001|VD|LM1": "equal"})
gate_case("gate_skip", [row(2001, "V1a", "LM2", seconds="999", warnings="10")] + base[1:], base, {"D|D3|2001|V1a|LM2": "equal", "D|D3|2001|V1a|GK2": "equal", "D|D3|2001|VD|LM1": "equal"})   # seconds and warnings ignored
gate_case("gate_missing", base[:2], base, {"D|D3|2001|V1a|LM2": "equal", "D|D3|2001|V1a|GK2": "equal", "D|D3|2001|VD|LM1": "missing"})
gate_case("gate_status", [row(2001, "V1a", "LM2", status="crashed")] + base[1:], base, {"D|D3|2001|V1a|LM2": "differs", "D|D3|2001|V1a|GK2": "equal", "D|D3|2001|VD|LM1": "equal"})

# ---- the duplicate keys (audit item 1): a named stop in the scorer; duplicateKeys finds them -----------------------------------------------------------------------------
def dup_case(name, header, rows, kind, keys):
    folder = os.path.join(OUT, "cases", name)
    w(os.path.join(folder, "table.tsv"), header, rows)
    index.append((name, "dup_" + kind))
    E(name, "dup_count", "str", len(keys))
    for i, k in enumerate(keys): E(name, "dup_%d" % i, "str", k)
JH = ["tier", "design", "r", "version", "arm", "seconds"]
dup_case("dup_journey_none", JH, [["D", "D3", "2001", "V1a", "LM2", "1"], ["D", "D3", "2001", "V1a", "GK2", "1"], ["D", "D3", "2002", "V1a", "LM2", "1"]], "journey", [])
dup_case("dup_journey", JH, [["D", "D3", "2001", "V1a", "LM2", "1"], ["D", "D3", "2001", "V1a", "GK2", "1"], ["D", "D3", "2001", "V1a", "LM2", "2"]], "journey", ["D|D3|2001|V1a|LM2"])   # a second copy of a data set: the same key, other seconds
PH = ["tier", "design", "r", "pair", "valid"]
dup_case("dup_pair_none", PH, [["D", "D3", "2001", "LM2", "TRUE"], ["D", "D3", "2001", "GK2", "TRUE"], ["K", "D3", "2001", "LG2", "TRUE"]], "pair", [])
dup_case("dup_pair", PH, [["D", "D3", "2001", "LM2", "TRUE"], ["D", "D3", "2001", "LM2", "FALSE"], ["K", "D3", "2001", "LG2", "TRUE"]], "pair", ["D|D3|2001|LM2"])

# ---- the cells (regenCells) ---------------------------------------------------------------------------------------------------------------------------------
PER = {"D3": 3, "D4": 4, "D6": 6}
PAIR_COLS = ["tier", "design", "r", "pair", "valid", "reason", "status_p", "status_q", "nT_P", "nT_Q", "nS", "nSse", "nSu", "sigT_P", "sigT_Q", "sigS", "N_P", "N_Q", "U_P", "U_Q", "dot", "x2_S", "x2_250", "dlogfc_mean"]
VAL = {("LM2"): dict(N_P=0.81, N_Q=1.0, U_P=0.9, U_Q=1.0, dot=0.6, x2_S=1.0, x2_250=1.25),
       ("GK2"): dict(N_P=1.0, N_Q=1.0, U_P=1.0, U_Q=1.0, dot=0.1, x2_S=1.0, x2_250=1.25),
       ("LX"): dict(N_P=1.0, N_Q=1.0, U_P=None, U_Q=1.0, dot=0.5, x2_S=1.0, x2_250=1.25),
       ("LG2"): dict(N_P=0.81, N_Q=1.0, U_P=0.9, U_Q=1.0, dot=0.6, x2_S=1.0, x2_250=1.25)}
LX_U = {"D3": 0.600625, "D4": 0.64, "D6": 0.81}   # est = sqrt(U_P / U_Q) = 0.775, 0.8, 0.9
def cells_case(name, gate_ok=True, invalid=None, override=None):
    rows = []
    for design in PER:
        for tier, R, pairs in (("D", 200, ("LM2", "GK2", "LX")), ("K", 100, ("LG2",))):
            for pair in pairs:
                for r in range(1, R + 1):
                    v = dict(VAL[pair])
                    if pair == "LX": v["U_P"] = LX_U[design]
                    if override and (tier, design, pair) in override:
                        v.update(override[(tier, design, pair)](r))
                    ok = not (invalid and (tier, design, pair) in invalid and r <= invalid[(tier, design, pair)])
                    rows.append([tier, design, str(2000 + r), pair, "TRUE" if ok else "FALSE", "valid" if ok else "S_empty", "ok", "ok", "225", "225", "200", "200", "200", "a", "b", "c",
                                 repr(v["N_P"]), repr(v["N_Q"]), repr(v["U_P"]), repr(v["U_Q"]), repr(v["dot"]), repr(v["x2_S"]), repr(v["x2_250"]), "0.1"])
    w(os.path.join(OUT, "cases", name, "pairs.tsv"), PAIR_COLS, rows)
    w(os.path.join(OUT, "cases", name, "gate.tsv"), ["gate_ok"], [("TRUE" if gate_ok else "FALSE",)])
    index.append((name, "cells"))
    return rows
def lab_B(lo, hi, n, R):
    if n < 0.9 * R: return "not determined (coverage)"
    if hi < 0.95 - 1e-12: return "understated"
    if lo >= 0.95 - 1e-12: return "not understated"
    return "not determined"
def lab_pi(lo, hi, n, R):
    if n < 0.9 * R: return "not determined (coverage)"
    if lo > 0.5 + 1e-12: return "imprint retained"
    if hi < 0.5 - 1e-12: return "imprint removed"
    return "not determined"
def lab_Bp(lo, hi, n, R, derived, est):
    if n < 0.9 * R: return "not determined (coverage)"
    if lo >= derived - 0.03 - 1e-12 and hi <= derived + 0.03 + 1e-12: return "as derived"
    return "differs from derived (%g)" % round(est, 4)
def cell_expect(case, key, est, label, n, R, extra=None):
    E(case, key + "|estimate", "num", est); E(case, key + "|label", "str", label); E(case, key + "|n_valid", "str", n); E(case, key + "|R", "str", R)
    for k, v in (extra or {}).items(): E(case, key + "|" + k, "num" if isinstance(v, float) else "str", v)
cells_case("cells_ok")
for design in PER:
    derived = math.sqrt((2 * PER[design] - 3) / (2 * PER[design] - 1))
    cell_expect("cells_ok", "B|D|%s|LM2" % design, math.sqrt(0.81), lab_B(0.9, 0.9, 200, 200), 200, 200)
    cell_expect("cells_ok", "B|D|%s|GK2" % design, 1.0, lab_B(1.0, 1.0, 200, 200), 200, 200)
    est = math.sqrt(LX_U[design])
    cell_expect("cells_ok", "B'|D|%s|LX" % design, est, lab_Bp(est, est, 200, 200, derived, est), 200, 200)
    cell_expect("cells_ok", "pi|D|%s|LM2" % design, 0.6, lab_pi(0.6, 0.6, 200, 200), 200, 200)
    cell_expect("cells_ok", "pi|D|%s|GK2" % design, 0.1, lab_pi(0.1, 0.1, 200, 200), 200, 200)
    cell_expect("cells_ok", "pi|D|%s|LX" % design, 0.5, lab_pi(0.5, 0.5, 200, 200), 200, 200)
    cell_expect("cells_ok", "pi|K|%s|LG2" % design, 0.6, lab_pi(0.6, 0.6, 100, 100), 100, 100)
    E("cells_ok", "pi_b|D|%s|LM2|estimate" % design, "num", 0.48)                        # pi_b = pi_a x phi, phi = 1.0 / 1.25 = 0.8
    E("cells_ok", "pi_b|D|%s|LM2|label" % design, "str", "NA")                          # printed beside, never labelled
    E("cells_ok", "pi_b|D|%s|LM2|note" % design, "str", "phi = 0.8")
    E("cells_ok", "pi_b|K|%s|LG2|estimate" % design, "num", 0.48)
    E("cells_ok", "rho_unmod|D|%s|LM2|estimate" % design, "num", math.sqrt(0.9))
    E("cells_ok", "rho_mod|K|%s|LG2|estimate" % design, "num", math.sqrt(0.81))
    E("cells_ok", "B|D|%s|LM2|jk_undefined" % design, "str", "FALSE")
E("cells_ok", "count", "str", 45)   # per design: B 2 + rho_unmod 2 + B' 1 + pi 3 + pi_b 3 (tier D) + pi, pi_b, rho_mod, rho_unmod of LG2 (tier K) = 15; three designs
# coverage: 179 valid LM2 pairs in D3 (fewer than 0.90 x 200): B not determined (coverage), n_valid 179
cells_case("cells_coverage", invalid={("D", "D3", "LM2"): 21})
cell_expect("cells_coverage", "B|D|D3|LM2", math.sqrt(0.81), "not determined (coverage)", 179, 200)
cell_expect("cells_coverage", "pi|D|D3|LM2", 0.6, "not determined (coverage)", 179, 200)
cell_expect("cells_coverage", "B|D|D3|GK2", 1.0, "not understated", 200, 200)
# an empty S (invalid pair) is not a denominator; 20 invalid of 200 leaves 180 = 0.90 x 200: covered
cells_case("cells_edge180", invalid={("D", "D4", "GK2"): 20})
cell_expect("cells_edge180", "B|D|D4|GK2", 1.0, "not understated", 180, 200)
# an undefined jackknife limit: N_P = 0.0001 in 199 data sets and 100 in one, N_Q = 1 (D4, LM2)
def big(r): return dict(N_P=100.0 if r == 1 else 0.0001)
cells_case("cells_undefined", override={("D", "D4", "LM2"): big})
n = 200; vals = [100.0 if r == 1 else 0.0001 for r in range(1, 201)]
tot, den = sum(vals), 200.0
est_ratio = tot / den
jack = [(tot - v) / (den - 1.0) for v in vals]
mj = sum(jack) / n
se = math.sqrt((n - 1) / n * sum((j - mj) ** 2 for j in jack))
z = NormalDist().inv_cdf(1 - 0.025 / 6)
inner = est_ratio - z * se
assert inner < 0, inner
E("cells_undefined", "B|D|D4|LM2|estimate", "num", math.sqrt(est_ratio)); E("cells_undefined", "B|D|D4|LM2|jk_undefined", "str", "TRUE")
E("cells_undefined", "B|D|D4|LM2|jk_lo", "str", "NA"); E("cells_undefined", "B|D|D4|LM2|jk_inner_lo", "num", inner, "1e-6")
# the gate fails: NO cell is written
cells_case("cells_gate_fail", gate_ok=False)
E("cells_gate_fail", "written", "str", "NO")
E("cells_ok", "written", "str", "YES")
# pi under both denominators on a constructed case with phi < 1 (S smaller than the 250): done by cells_ok (phi = 0.8): pi_b = pi_a x phi
w(os.path.join(OUT, "expected.tsv"), ["case", "key", "kind", "expected", "tolerance"], expected)
w(os.path.join(OUT, "index.tsv"), ["case", "mode"], index)
print("make-regen-selftest: %d cases, %d predictions" % (len(index), len(expected)))
