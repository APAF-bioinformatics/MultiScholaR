#!/usr/bin/env python3
"""KIT-316: the scorer of the counted simulator rows (ticket 5.4 to 5.6; coverage as frozen in predictions.md S5.2).
No R and no package: it reads the rows the run copies wrote (s1-runs.tsv ... s4-runs.tsv, or a lifecycle's
lifecycle-<s>-rows.tsv) and nothing else. Committed before the first counted request (implementation audit I-03).

usage: python3 -I k316_score.py presence <dir> <out tsv>    which leaves the marks read exist in the rows (keys alone;
                                                           works on redacted lifecycle rows)
       python3 -I k316_score.py score <dir> <out tsv>       the instrument gate, then the marks
<dir> is searched for the row files; a (script, cell, run, arm) seen twice is an error.

THE INSTRUMENT GATE (read before any mark; T7's identity). Where the test is the plain limma fit (classic and
lipid/metab), in every run of two groups in which arms 7 and 62 are `ok`, D7 is `ok` and the two medians cover the same
features (`n` of arm 7's `se` equals `features` of D7's pair): arm 7's median ratio to arm 1 of the unmoderated standard
errors equals arm 62's median product of D7 within 1e-8 (relative). The run copy judges the same blind
(`t7.gate.status` in arm 62's statuses); the scorer recomputes it from the values and reads the status where the values
are redacted. The gate fails when any run fails, or when a script that has the gate holds no run in which it could be
read. A failed gate is an instrument defect (VAL-54), never a result: the scorer then prints no mark and exits 2.

HOW THE MARKS ARE READ (one decision per statistic and script; lipid/metab per assay, the worse; the point estimate
decides and the exact 95 % bounds are printed; denominators are the runs in which the diagnostic returned a value;
floors: an A1 pool below 400 usable runs and an A2 or A3 cell below 200 are "not decided"):
  A1  rate of exceedance at most 7.5 % in the pool. D2 law: the pooled share of features above their own 95 % point in
      C3 with the decoy layout lies in [4 %, 6 %]. D7's overlap is judged on the features measured in every sample:
      that value is the overlap of the factors on all samples, 1 / sqrt(1 - joint^2) with D6's joint correlation (two
      groups; exact), read against D7's own reference; where the test is the plain limma fit it is also arm 7's
      unscaled ratio on those features (`unscaled_hi`), and the largest difference between the two is printed.
  A2  detection in at least 80 % of runs. D7 for arm 64 in H65 among the runs in which arm 31 fails (its power below
      half of arm 2's, arm 2's above 0; fewer than 100 such runs: "not decided"), and at most 10 % among arm 7's runs
      in each of C0 and C1 (both cells must hold; the pooled rate is printed).
  orders  cell medians with exact 95 % intervals; a reversal of neighbours fails only when their intervals do not
      overlap; equal medians are not a reversal; fewer than three of the cells: not checked.
  A3  D1 against arm 51's unscaled ratio (1e-8); D3's noise and overlap against D7's for arm 7 (median absolute
      difference at most 0.05 per cell; runs whose preview k differs from the run's are counted and left out); D7's
      product against the arm's median moderated ratio over the cells of 6 or more per group, arms 7, 8, 31, 51, 52
      (a cell of more than two groups pairs the comparisons by sorted value, because the rows do not hold the test's
      order of comparisons; the mark is read with and without such cells and is "not decided" if the two differ);
      D8: in S3 and R6N12 the median over runs of (before - after) - (before - 0.05) / 2 is at least 0, in C3 and CR
      the median absolute difference is at most 0.02; the sign units are printed for the cross-script reading.
  A4  D3 cannot tell C5 from C0 (area under the curve at most 0.65); D5 with the degraded list in C3 at least 80 %;
      D8 with the degraded list in C0: after below before (direction).
"""
import csv, glob, math, os, statistics, sys

SCRIPTS = {"s1": ("classic", ["proteins"]), "s2": ("limpa", ["proteins"]), "s3": ("transcriptomics", ["genes"]),
           "s4": ("lipid/metab", ["pos", "neg"])}
GATED = ("s1", "s4")                       # the test is the plain limma fit
NO_SE = ("s3",)                            # the count model's test has no standard error of this form
LIMPA_CELLS = ["C0", "C3", "CR", "C5", "T05", "R6N12", "S8", "BU", "H65"]
THREE_PER_GROUP = ["S1", "S11", "S13", "G4", "G6"]
MULTI_GROUP = ["C7", "G4", "G6"]
PLAIN = ["C3", "CR", "S13", "C0", "S14", "T025", "T05", "T1", "C1", "S1", "S4", "S7", "C5", "S3", "S11", "R6N12", "C4", "C7", "G4", "G6", "H65"]
DECLARED = ["S8", "BP25", "BP50", "BU", "BC", "BM"]
# the cells of a lifecycle that stand for a mark's cells in the presence check (the same arms and leaves)
STAND_IN = {"C3": "CR", "S13": "CR", "C1": "C0", "C5": "C0", "S3": "R6N12", "T05": "T025", "T1": "T025", "BP25": "S8", "BP50": "S8",
            "BC": "S8", "BM": "S8", "BU": "S8"}

# ---- the leaves (the keys of `dg` and `dg_status`; {a} = the assay) --------------------------------------------------
L = {
    "d1_overlap": "{a}.d1.pairs.overlap",
    "d2_share_above": "{p}{a}.d2.share_above", "d2_features": "{p}{a}.d2.features", "d2_median": "{p}{a}.d2.median",
    "d2_share_complete": "{p}{a}.d2.share_above_complete", "d2_level": "{p}{a}.d2.level.level",      # (median, share)
    "d3_k": "{p}{a}.d3.k", "d3_reached": "{p}{a}.d3.patterns.reached", "d3_share": "{p}{a}.d3.patterns.share",
    "d3_noise": "{p}{a}.d3.noise", "d3_overlap": "{p}{a}.d3.pairs.overlap",
    "d3b_k": "{p}{a}.d3_batch.k",
    "d4_largest": "{p}{a}.d4.columns.batch.largest", "d4_level": "{p}{a}.d4.columns.batch.level.level",
    "d5_share": "{p}{a}.d5.share", "d5_level": "{p}{a}.d5.level.level",
    "d6_joint": "{p}{a}.d6.joint", "d6_reference": "{p}{a}.d6.joint_reference",
    "d7_product": "{p}{a}.d7.pairs.product", "d7_overlap": "{p}{a}.d7.pairs.overlap", "d7_reference": "{p}{a}.d7.pairs.reference",
    "d7_features": "{p}{a}.d7.pairs.features", "d7_noise": "{p}{a}.d7.noise", "d7_q": "{p}{a}.d7.q",
    "d8_before": "{p}{a}.d8.before.share", "d8_after": "{p}{a}.d8.after.share",
}
STATUS = {"d1": "{p}{a}.d1.status", "d2": "{p}{a}.d2.status", "d3": "{p}{a}.d3.status", "d4": "{p}{a}.d4.status", "d5": "{p}{a}.d5.status",
          "d6": "{p}{a}.d6.status", "d7": "{p}{a}.d7.status", "d8": "{p}{a}.d8.status", "d3b": "{p}{a}.d3_batch.status"}
# (mark, cells, arm, prefix, diagnostic of the status, leaves of `dg`, keys of `se` on which arm, scripts that check it)
ALL, NOT_S4, NOT_S3 = ("s1", "s2", "s3", "s4"), ("s1", "s2", "s3"), ("s1", "s2", "s4")
NEEDS = [
    ("A1 D2 one-feature law", ["C3"], "61", "decoy.", "d2", ["d2_share_above", "d2_features"], None, ALL),
    ("A1 D2 set level", ["C3", "CR"], "61", "decoy.", "d2", ["d2_median", "d2_share_complete", "d2_level"], None, ALL),
    ("A1 D4 decoy column", ["C3", "CR"], "61", "decoy.", "d4", ["d4_largest", "d4_level"], None, ALL),
    ("A1 D5 oracle controls", ["C3", "CR"], "61", "", "d5", ["d5_share", "d5_level"], None, ALL),
    ("A1 D3 largest pattern", ["C3", "S13"], "61", "", "d3", ["d3_reached", "d3_k"], None, ALL),
    ("A1 D6 of arm 7", ["CR"], "62", "", "d6", ["d6_joint", "d6_reference"], None, ALL),
    ("A1 D7 overlap of arm 7", ["CR"], "62", "", "d7", ["d6_joint", "d7_reference", "d7_overlap"], None, ALL),
    ("A2 D3", ["C0"], "61", "", "d3", ["d3_k"], None, ALL),
    ("A2 D2", ["S8"], "61", "", "d2", ["d2_median", "d2_level"], None, ALL),
    ("A2 D4", ["S8"], "61", "", "d4", ["d4_largest", "d4_level"], None, ALL),
    ("A2 D5", ["R6N12"], "61", "", "d5", ["d5_share", "d5_level"], None, NOT_S4),
    ("A2 D7 arm 64", ["H65"], "64", "", "d7", ["d7_product"], None, ALL),
    ("A2 D7 arm 7", ["C0", "C1"], "62", "", "d7", ["d7_product"], None, ALL),
    ("order D3", ["T025", "T05", "T1", "C0"], "61", "", "d3", ["d3_share"], None, ALL),
    ("order D2", ["S8", "BP25", "BP50"], "61", "", "d2", ["d2_median"], None, ALL),
    ("order D5", ["C0", "C5", "S3"], "61", "", "d5", ["d5_share"], None, ALL),
    ("order D6", ["C0", "C5", "S3"], "62", "", "d6", ["d6_joint"], None, ALL),
    ("A3 D1 against arm 51", ["S8", "BC", "BM"], "61", "", "d1", ["d1_overlap"], ("51", ["unscaled_lo", "unscaled_hi", "unscaled_med"]), NOT_S3),
    ("A3 D3 noise term", ["C3", "T025", "T05", "T1", "C0"], "61", "", "d3", ["d3_noise", "d3_k"], None, ALL),
    ("A3 D3 noise term (D7 side)", ["C3", "T025", "T05", "T1", "C0"], "62", "", "d7", ["d7_noise", "d7_q"], None, ALL),
    ("A3 D3 overlap", ["C0", "C5", "S3"], "61", "", "d3", ["d3_overlap"], None, ALL),
    ("A3 D3 overlap (D7 side)", ["C0", "C5", "S3"], "62", "", "d7", ["d7_overlap"], None, ALL),
    ("A3 D7 arm 7", ["C0"], "62", "", "d7", ["d7_product", "d7_features"], ("7", ["n", "se", "se_mod", "half"]), NOT_S3),
    ("A3 D7 arm 8", ["C0"], "63", "", "d7", ["d7_product"], ("8", ["se_mod", "half"]), NOT_S3),
    ("A3 D7 arm 31", ["H65"], "64", "", "d7", ["d7_product"], ("31", ["se_mod", "half"]), NOT_S3),
    ("A3 D7 arm 51", ["S8"], "65", "a51.", "d7", ["d7_product"], ("51", ["se_mod", "half"]), NOT_S3),
    ("A3 D7 arm 52", ["S8"], "65", "a52.", "d7", ["d7_product"], ("52", ["se_mod", "half"]), NOT_S3),
    ("A3 D8", ["S3", "R6N12", "C3", "CR"], "63", "", "d8", ["d8_before", "d8_after"], None, NOT_S4),
    ("A4 D3 C5 against C0", ["C0", "C5"], "61", "", "d3", ["d3_share"], None, ALL),
    ("A4 D5 degraded list", ["C3", "C0"], "61", "degraded.", "d5", ["d5_share", "d5_level"], None, NOT_S4),
    ("A4 D8 degraded list", ["C0"], "63", "degraded.", "d8", ["d8_before", "d8_after"], None, NOT_S4),
    ("P6 D3 with the batch removed", ["S8", "BU"], "61", "", "d3b", ["d3b_k"], None, ALL),
]


# ---- reading ---------------------------------------------------------------------------------------------------------
def pairs(text):
    out = {}
    if text and text != "NA":
        for item in text.split(";"):
            key, _, value = item.partition("=")
            out[key] = value
    return out


class Row:
    def __init__(self, raw):
        self.raw, self.status = raw, raw.get("status")
        self.dg, self.st, self.se = pairs(raw.get("dg")), pairs(raw.get("dg_status")), pairs(raw.get("se"))
        self.gen = pairs(raw.get("gen"))

    def col(self, name):
        return number(self.raw.get(name))

    def vec(self, key):                # the numbers of a leaf, [] when absent or blank
        if key not in self.dg or self.dg[key] == "":
            return []
        return [number(x) for x in self.dg[key].split("|")]

    def one(self, key, index=0):
        values = self.vec(key)
        return values[index] if len(values) > index else None

    def sev(self, key):
        return number(self.se.get(key)) if self.se.get(key) not in (None, "") else None


def number(text):
    try:
        value = float(text)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def load(root):
    data = {}                           # script -> cell -> run -> arm -> Row
    files = sorted(set(glob.glob(os.path.join(root, "**", "s[1-4]-runs.tsv"), recursive=True) +
                       glob.glob(os.path.join(root, "**", "lifecycle-s[1-4]-rows.tsv"), recursive=True)))
    for path in files:
        name = os.path.basename(path)
        script = name[:2] if name.startswith("s") else name.split("-")[1]
        with open(path, newline="") as handle:
            for raw in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
                if raw.get("subset", "full") != "full":
                    continue
                slot = data.setdefault(script, {}).setdefault(raw["cell"], {}).setdefault(raw["run"], {})
                if raw["arm"] in slot:
                    sys.exit("the same script, cell, run and arm twice: %s %s %s %s (%s)" % (script, raw["cell"], raw["run"], raw["arm"], path))
                slot[raw["arm"]] = Row(raw)
    return data, files


# ---- exact intervals --------------------------------------------------------------------------------------------------
def binom_cdf(k, n, p):
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    return min(1.0, sum(math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * math.log(p) + (n - i) * math.log(1 - p))
                        for i in range(0, k + 1)))


def exact(hits, n):                    # Clopper-Pearson 95 %
    if n == 0:
        return (None, None)

    def solve(f):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) else (lo, mid)
        return (lo + hi) / 2
    lower = 0.0 if hits == 0 else solve(lambda p: 1 - binom_cdf(hits - 1, n, p) < 0.025)
    upper = 1.0 if hits == n else solve(lambda p: binom_cdf(hits, n, p) > 0.025)
    return (lower, upper)


def median_interval(values):           # the median with its exact 95 % interval by order statistics
    x = sorted(values)
    n = len(x)
    if n == 0:
        return (None, None, None)
    j = 0
    while j + 1 <= n // 2 and binom_cdf(j, n, 0.5) <= 0.025:
        j += 1                         # the largest j with P(Bin(n, 1/2) <= j - 1) <= 0.025
    return (statistics.median(x), x[max(j - 1, 0)], x[min(n - j, n - 1)] if j > 0 else x[-1])


def auc(low, high):                    # P(high > low) + P(equal) / 2
    if not low or not high:
        return None
    wins = sum((h > l) + 0.5 * (h == l) for h in high for l in low)
    return wins / (len(low) * len(high))


# ---- helpers over the rows ----------------------------------------------------------------------------------------------
def key(name, assay, prefix=""):
    return (L.get(name) or STATUS[name]).format(a=assay, p=prefix)


def arm_rows(data, script, cell, arm):
    for run, arms in sorted(data.get(script, {}).get(cell, {}).items()):
        row = arms.get(arm)
        if row is not None and row.status == "ok":
            yield run, arms, row


def ok(row, diagnostic, assay, prefix=""):
    return row.st.get(key(diagnostic, assay, prefix)) == "ok"


def rate_line(script, mark, assay, cells, hits, n, limit, at_most, floor):
    lower, upper = exact(hits, n)
    rate = hits / n if n else None
    if n < floor or n == 0:
        verdict = "not decided (%d usable runs, floor %d)" % (n, floor)
    else:
        verdict = "pass" if (rate <= limit if at_most else rate >= limit) else "fail"
    return [script, mark, assay, ",".join(cells), str(n), fmt(rate), fmt(lower), fmt(upper), ("at most " if at_most else "at least ") + fmt(limit), verdict]


def fmt(value):
    return "" if value is None else ("%.6g" % value)


def exceed(data, script, assay, cells, arm, prefix, diagnostic, value, level):
    """Per cell: (hits, usable) of value(row) > level(row) among the rows whose diagnostic is `ok` with both numbers."""
    out = {}
    for cell in cells:
        hits = usable = 0
        for _, _, row in arm_rows(data, script, cell, arm):
            if not ok(row, diagnostic, assay, prefix):
                continue
            v, lv = value(row), level(row)
            if v is None or lv is None:
                continue
            usable += 1
            hits += v > lv
        out[cell] = (hits, usable)
    return out


def pooled(lines, script, mark, assay, per_cell, limit, at_most, floor, said=None):
    """One line for the pool and, for a pool of several cells, one per cell as description. `said`: the line is a
    description or a prediction, not a decision: the word replaces the verdict."""
    hits = sum(h for h, _ in per_cell.values())
    n = sum(u for _, u in per_cell.values())
    line = rate_line(script, mark, assay, list(per_cell), hits, n, limit, at_most, floor)
    lines.append(line if said is None else line[:-1] + [said])
    if len(per_cell) > 1:
        for cell, (h, u) in per_cell.items():
            lines.append(rate_line(script, mark + " (per cell, description)", assay, [cell], h, u, limit, at_most, 0)[:-1] + ["description"])


def cells_of(script, cells):
    return [c for c in cells if script != "s2" or c in LIMPA_CELLS]


# ---- the gate ----------------------------------------------------------------------------------------------------------
def gate(data):
    lines, failed = [], False
    for script in GATED:
        if script not in data:
            continue
        counts = {"pass": 0, "fail": 0, "sets_differ": 0}
        for cell, runs in data[script].items():
            for run, arms in runs.items():
                a7, a62 = arms.get("7"), arms.get("62")
                if a7 is None or a62 is None or a7.status != "ok" or a62.status != "ok":
                    continue
                outcomes = []
                for assay in SCRIPTS[script][1]:
                    if not ok(a62, "d7", assay):
                        continue
                    prefix = assay + "." if len(SCRIPTS[script][1]) > 1 else ""
                    products = a62.vec(key("d7_product", assay))
                    mine, n, features = a7.sev(prefix + "se"), a7.sev(prefix + "n"), a62.one(key("d7_features", assay))
                    if len(products) == 1 and products[0] is not None and mine is not None:
                        if n != features:
                            outcomes.append("sets_differ")
                        else:
                            outcomes.append("pass" if abs(mine - products[0]) <= 1e-8 * max(1.0, abs(mine)) else "fail")
                if not outcomes:                       # redacted rows: the run copy's own judgement
                    held = a62.st.get("t7.gate.status")
                    outcomes = [held] if held in counts else []
                if outcomes:
                    counts["fail" if "fail" in outcomes else "sets_differ" if "sets_differ" in outcomes else "pass"] += 1
        bad = counts["fail"] > 0 or counts["pass"] == 0
        failed = failed or bad
        lines.append([SCRIPTS[script][0], "instrument gate (T7 identity, arm 7 against arm 62)", "", "", str(sum(counts.values())),
                      "", "", "", "pass %d, sets differ %d, fail %d" % (counts["pass"], counts["sets_differ"], counts["fail"]),
                      "INSTRUMENT DEFECT (VAL-54)" if bad else "holds"])
    return lines, failed


# ---- the marks ---------------------------------------------------------------------------------------------------------
def score_script(data, script, lines):
    name, assays = SCRIPTS[script]
    two = lambda cell: cell not in MULTI_GROUP
    for assay in assays:
        first = lambda leaf, prefix="", index=0: (lambda row: row.one(key(leaf, assay, prefix), index))
        # A1
        law_hits = law_n = 0.0
        for _, _, row in arm_rows(data, script, "C3", "61"):
            share, features = row.one(key("d2_share_above", assay, "decoy.")), row.one(key("d2_features", assay, "decoy."))
            if ok(row, "d2", assay, "decoy.") and share is not None and features:
                law_hits += share * features
                law_n += features
        law = law_hits / law_n if law_n else None
        lines.append([name, "A1 D2 one-feature law", assay, "C3", "%d features" % law_n, fmt(law), "", "", "between 0.04 and 0.06",
                      "not decided (no value)" if law is None else "pass" if 0.04 <= law <= 0.06 else "fail"])
        pool = cells_of(script, ["C3", "CR"])
        pooled(lines, name, "A1 D2 set level, median", assay, exceed(data, script, assay, pool, "61", "decoy.", "d2", first("d2_median", "decoy."), first("d2_level", "decoy.", 0)), 0.075, True, 400)
        pooled(lines, name, "A1 D2 set level, share", assay, exceed(data, script, assay, pool, "61", "decoy.", "d2", first("d2_share_complete", "decoy."), first("d2_level", "decoy.", 1)), 0.075, True, 400)
        pooled(lines, name, "A1 D4 decoy column", assay, exceed(data, script, assay, pool, "61", "decoy.", "d4", first("d4_largest", "decoy."), first("d4_level", "decoy.")), 0.075, True, 400)
        pooled(lines, name, "A1 D5 oracle controls", assay, exceed(data, script, assay, pool, "61", "", "d5", first("d5_share"), first("d5_level")), 0.075, True, 400)
        pool3 = cells_of(script, ["C3", "S13"])
        reached = lambda row: (None if row.one(key("d3_reached", assay)) is None else -row.one(key("d3_reached", assay)))
        pooled(lines, name, "A1 D3 largest pattern reached by at most 10 shuffles", assay, exceed(data, script, assay, pool3, "61", "", "d3", reached, lambda row: -10.5), 0.075, True, 400)
        pooled(lines, name, "A1 D3 one or more patterns counted (description, expected near 10 %)", assay, exceed(data, script, assay, pool3, "61", "", "d3", first("d3_k"), lambda row: 0.5), 1.0, True, 0, "description")
        pooled(lines, name, "A1 D6 of arm 7", assay, exceed(data, script, assay, ["CR"], "62", "", "d6", first("d6_joint"), first("d6_reference")), 0.075, True, 400)

        def all_sample_overlap(row):
            joint = row.one(key("d6_joint", assay))
            return None if joint is None or not ok(row, "d6", assay) else (1 / math.sqrt(1 - joint * joint) if joint < 1 else math.inf)
        d7 = exceed(data, script, assay, ["CR"], "62", "", "d7", all_sample_overlap, first("d7_reference"))
        if script in NO_SE:
            lines.append(rate_line(name, "A1 D7 overlap of arm 7 (computed, not judged: 5.4)", assay, ["CR"], d7["CR"][0], d7["CR"][1], 0.075, True, 0)[:-1] + ["description"])
        else:
            pooled(lines, name, "A1 D7 overlap of arm 7, features measured in every sample", assay, d7, 0.075, True, 400)
        pooled(lines, name, "A1 D7 overlap of arm 7, median over all tested features (description)", assay,
               exceed(data, script, assay, ["CR"], "62", "", "d7", first("d7_overlap"), first("d7_reference")), 1.0, True, 0, "description")
        if script in GATED:
            prefix = assay + "." if len(assays) > 1 else ""
            gaps = [abs(all_sample_overlap(a62) - arms["7"].sev(prefix + "unscaled_hi")) for _, arms, a62 in arm_rows(data, script, "CR", "62")
                    if all_sample_overlap(a62) is not None and "7" in arms and arms["7"].sev(prefix + "unscaled_hi") is not None]
            lines.append([name, "A1 D7: the overlap from D6's joint value against arm 7's unscaled ratio (largest difference)", assay, "CR", str(len(gaps)),
                          fmt(max(gaps) if gaps else None), "", "", "", "description"])
        # P8 (predictions): cells with the tie fixed at 0
        if script != "s2":
            for cell in ("C0", "C4", "S7", "G4", "G6"):
                for mark, arm, diagnostic, value, level in (("D5", "61", "d5", first("d5_share"), first("d5_level")), ("D6", "62", "d6", first("d6_joint"), first("d6_reference"))):
                    hits, n = exceed(data, script, assay, [cell], arm, "", diagnostic, value, level)[cell]
                    lines.append(rate_line(name, "P8 %s exceedance, tie fixed at 0 (prediction: below 2 %%)" % mark, assay, [cell], hits, n, 0.02, True, 0)[:-1] + ["prediction"])
        # A2
        pooled(lines, name, "A2 D3 one or more patterns", assay, exceed(data, script, assay, ["C0"], "61", "", "d3", first("d3_k"), lambda row: 0.5), 0.8, False, 200)
        pooled(lines, name, "A2 D2 set median", assay, exceed(data, script, assay, ["S8"], "61", "", "d2", first("d2_median"), first("d2_level", "", 0)), 0.8, False, 200)
        pooled(lines, name, "A2 D4 batch column", assay, exceed(data, script, assay, ["S8"], "61", "", "d4", first("d4_largest"), first("d4_level")), 0.8, False, 200)
        r6 = exceed(data, script, assay, ["R6N12"], "61", "", "d5", first("d5_share"), first("d5_level"))
        if script == "s4":
            lines.append(rate_line(name, "A2 D5 (not checked: derived detection 0.86, below 0.90)", assay, ["R6N12"], r6["R6N12"][0], r6["R6N12"][1], 0.8, False, 0)[:-1] + ["not checked"])
        else:
            pooled(lines, name, "A2 D5 oracle controls", assay, r6, 0.8, False, 200)
        hits = n = 0
        for run, arms, a64 in arm_rows(data, script, "H65", "64"):
            a31, a2 = arms.get("31"), arms.get("2")
            if a31 is None or a2 is None or a31.col("power") is None or a2.col("power") is None:
                continue
            product = a64.one(key("d7_product", assay))
            if a2.col("power") > 0 and a31.col("power") < 0.5 * a2.col("power") and ok(a64, "d7", assay) and product is not None:
                n += 1
                hits += product > 1.0
        judged = script not in NO_SE
        line = rate_line(name, "A2 D7 arm 64, runs in which arm 31 fails", assay, ["H65"], hits, n, 0.8, False, 100)
        lines.append(line if judged else line[:-1] + ["description (5.4)"])
        seven = exceed(data, script, assay, cells_of(script, ["C0", "C1"]), "62", "", "d7", first("d7_product"), lambda row: 1.0)
        for cell, (h, u) in seven.items():
            line = rate_line(name, "A2 D7 arm 7, product above 1.00", assay, [cell], h, u, 0.10, True, 200)
            lines.append(line if judged else line[:-1] + ["description (5.4)"])
        lines.append(rate_line(name, "A2 D7 arm 7, product above 1.00 (pooled, description)", assay, list(seven), sum(h for h, _ in seven.values()),
                               sum(u for _, u in seven.values()), 0.10, True, 0)[:-1] + ["description"])
        # orders
        for mark, cells, arm, diagnostic, leaf, rising in (("order D3 largest share rises", ["T025", "T05", "T1", "C0"], "61", "d3", "d3_share", True),
                                                           ("order D2 set median falls", ["S8", "BP25", "BP50"], "61", "d2", "d2_median", False),
                                                           ("order D5 share rises", ["C0", "C5", "S3"], "61", "d5", "d5_share", True),
                                                           ("order D6 joint value rises", ["C0", "C5", "S3"], "62", "d6", "d6_joint", True)):
            have = cells_of(script, cells)
            medians = []
            for cell in have:
                values = [row.one(key(leaf, assay)) for _, _, row in arm_rows(data, script, cell, arm) if ok(row, diagnostic, assay)]
                medians.append((cell,) + median_interval([v for v in values if v is not None]))
            text = "; ".join("%s %s [%s, %s]" % (c, fmt(m), fmt(lo), fmt(hi)) for c, m, lo, hi in medians)
            if len(have) < 3:
                verdict = "not checked (fewer than three of the cells)"
            elif any(m is None for _, m, _, _ in medians):
                verdict = "not decided (a cell without a value)"
            else:
                verdict = "pass"
                for (c1, m1, lo1, hi1), (c2, m2, lo2, hi2) in zip(medians, medians[1:]):
                    reversed_ = m2 < m1 if rising else m2 > m1
                    if reversed_ and (hi2 < lo1 if rising else lo2 > hi1):
                        verdict = "fail (%s and %s reversed, intervals apart)" % (c1, c2)
                        break
                    if reversed_:
                        verdict = "pass; not resolved between %s and %s" % (c1, c2)
            lines.append([name, mark, assay, ",".join(have), "", "", "", "", text, verdict])
        # A3 D1
        prefix = assay + "." if len(assays) > 1 else ""
        for cell in cells_of(script, ["S8", "BC", "BM"]):
            gaps, ratios, factors = [], [], []
            for _, arms, a61 in arm_rows(data, script, cell, "61"):
                factor = a61.one(key("d1_overlap", assay))
                if factor is not None:
                    factors.append(factor)
                a51 = arms.get("51")
                if factor is None or a51 is None or a51.status != "ok" or a51.sev(prefix + "unscaled_lo") is None:
                    continue
                gaps.append(max(abs(a51.sev(prefix + "unscaled_lo") - factor), abs(a51.sev(prefix + "unscaled_hi") - factor)))
                ratios.append((a51.sev(prefix + "unscaled_med"), a51.sev(prefix + "unscaled_lo"), a51.sev(prefix + "unscaled_hi")))
            if script in ("s2", "s3"):
                seen = [r[0] for r in ratios if r[0] is not None] if script == "s2" else factors
                low = min([r[1] for r in ratios] if script == "s2" and ratios else seen or [None])
                high = max([r[2] for r in ratios] if script == "s2" and ratios else seen or [None])
                lines.append([name, "A3 D1 (not checked): %s, median and range" % ("arm 51's unscaled ratio" if script == "s2" else "D1's factor"), assay, cell,
                              str(len(seen)), fmt(statistics.median(seen) if seen else None), fmt(low), fmt(high), "", "not checked"])
            else:
                lines.append([name, "A3 D1 against arm 51's unscaled ratio (largest difference)", assay, cell, str(len(gaps)), fmt(max(gaps) if gaps else None), "", "",
                              "at most 1e-08", "not decided (%d usable runs, floor 200)" % len(gaps) if len(gaps) < 200 else "pass" if max(gaps) <= 1e-8 else "fail"])
        # A3 D3 against D7 for arm 7
        for mark, cells, mine, theirs in (("A3 D3 noise term against D7's", ["C3", "T025", "T05", "T1", "C0"], "d3_noise", "d7_noise"),
                                          ("A3 D3 overlap against D7's", ["C0", "C5", "S3"], "d3_overlap", "d7_overlap")):
            for cell in cells_of(script, cells):
                gaps, left_out = [], 0
                for _, arms, a61 in arm_rows(data, script, cell, "61"):
                    a62 = arms.get("62")
                    if a62 is None or a62.status != "ok" or not ok(a61, "d3", assay) or not ok(a62, "d7", assay):
                        continue
                    if a61.one(key("d3_k", assay)) != a62.one(key("d7_q", assay)):
                        left_out += 1
                        continue
                    a, b = a61.vec(key(mine, assay)), a62.vec(key(theirs, assay))
                    if a and b and len(a) == len(b) and None not in a and None not in b:
                        gaps.append(max(abs(x - y) for x, y in zip(a, b)))
                value = statistics.median(gaps) if gaps else None
                lines.append([name, mark, assay, cell, str(len(gaps)), fmt(value), "", "", "at most 0.05; %d runs left out (k differs)" % left_out,
                              "not decided (%d usable runs, floor 200)" % len(gaps) if len(gaps) < 200 else "pass" if value <= 0.05 else "fail"])
        # A3 D7 against the moderated ratio
        if script not in NO_SE:
            for reference, arm, label, cells in (("7", "62", "", PLAIN + DECLARED), ("8", "63", "", PLAIN), ("31", "64", "", ["H65"]),
                                                 ("51", "65", "a51.", DECLARED), ("52", "65", "a52.", DECLARED)):
                gaps = {True: [], False: []}               # two-group cells; cells of more groups
                small = []
                for cell in cells_of(script, cells):
                    for _, arms, row in arm_rows(data, script, cell, arm):
                        ref = arms.get(reference)
                        if ref is None or ref.status != "ok" or not ok(row, "d7", assay, label):
                            continue
                        products = row.vec(key("d7_product", assay, label))
                        if two(cell):
                            ratios = [ref.sev(prefix + "se_mod")]
                        else:
                            ratios = sorted(v for v in (ref.sev("%sc%d.se_mod" % (prefix, i + 1)) for i in range(len(products))) if v is not None)
                            products = sorted(p for p in products if p is not None)
                        if not products or len(products) != len(ratios) or None in products or None in ratios:
                            continue
                        gap = max(abs(p - r) for p, r in zip(products, ratios))
                        (small if cell in THREE_PER_GROUP else gaps[two(cell)]).append(gap)
                both = gaps[True] + gaps[False]
                value, plain = (statistics.median(both) if both else None), (statistics.median(gaps[True]) if gaps[True] else None)
                if len(both) < 200:
                    verdict = "not decided (%d usable runs, floor 200)" % len(both)
                elif gaps[False] and (value <= 0.05) != (plain is not None and plain <= 0.05):
                    verdict = "not decided (the cells of more than two groups change the reading)"
                else:
                    verdict = "pass" if value <= 0.05 else "fail"
                lines.append([name, "A3 D7 product against the moderated ratio, arm %s (6 or more per group)" % reference, assay, "", str(len(both)), fmt(value), "", "",
                              "at most 0.05; two-group cells alone %s (%d runs)" % (fmt(plain), len(gaps[True])), verdict + (" (computed without the weights)" if script == "s2" else "")])
                lines.append([name, "A3 D7 product against the moderated ratio, arm %s (3 per group, description)" % reference, assay, "", str(len(small)),
                              fmt(statistics.median(small) if small else None), "", "", "", "description"])
        # A3 and A4 D8; A4 D3 and D5
        if script != "s4":
            for cell in cells_of(script, ["S3", "R6N12", "C3", "CR"]):
                both = [(row.one(key("d8_before", assay)), row.one(key("d8_after", assay))) for _, _, row in arm_rows(data, script, cell, "63") if ok(row, "d8", assay)]
                both = [(b, a) for b, a in both if b is not None and a is not None]
                if cell in ("S3", "R6N12"):
                    value = statistics.median([(b - a) - (b - 0.05) / 2 for b, a in both]) if both else None
                    limit, good = "at least 0 (after below before by half of the excess over 0.05)", value is not None and value >= 0
                else:
                    value = statistics.median([abs(a - b) for b, a in both]) if both else None
                    limit, good = "at most 0.02", value is not None and value <= 0.02
                lines.append([name, "A3 D8", assay, cell, str(len(both)), fmt(value), "", "", limit,
                              "not decided (%d usable runs, floor 200)" % len(both) if len(both) < 200 else "pass" if good else "fail"])
            for cell in cells_of(script, PLAIN):                   # the sign units, for the cross-script reading
                fdp = [(arms["8"].col("fdp"), arms["1"].col("fdp")) for _, arms, _ in arm_rows(data, script, cell, "63") if "8" in arms and "1" in arms]
                fdp = [(x, y) for x, y in fdp if x is not None and y is not None]
                moved = [row.one(key("d8_after", assay)) - row.one(key("d8_before", assay)) for _, _, row in arm_rows(data, script, cell, "63")
                         if ok(row, "d8", assay) and row.one(key("d8_after", assay)) is not None and row.one(key("d8_before", assay)) is not None]
                if fdp and moved:
                    difference = statistics.mean(x for x, _ in fdp) - statistics.mean(y for _, y in fdp)
                    lines.append([name, "A3 D8 sign unit", assay, cell, str(len(moved)), fmt(statistics.median(moved)), "", "", "FDP of arm 8 minus arm 1: " + fmt(difference),
                                  "unit" if abs(difference) > 0.02 else "not a unit (FDP difference within 0.02)"])
            pooled(lines, name, "A4 D5 with the degraded list", assay, exceed(data, script, assay, ["C3"], "61", "degraded.", "d5", first("d5_share", "degraded."), first("d5_level", "degraded.")), 0.8, False, 200)
            pooled(lines, name, "A4 D5 with the degraded list in C0 (description, derived about 10 %)", assay,
                   exceed(data, script, assay, ["C0"], "61", "degraded.", "d5", first("d5_share", "degraded."), first("d5_level", "degraded.")), 1.0, True, 0, "description")
            moved = [row.one(key("d8_after", assay, "degraded.")) - row.one(key("d8_before", assay, "degraded.")) for _, _, row in arm_rows(data, script, "C0", "63")
                     if ok(row, "d8", assay, "degraded.") and row.one(key("d8_after", assay, "degraded.")) is not None and row.one(key("d8_before", assay, "degraded.")) is not None]
            value = statistics.median(moved) if moved else None
            lines.append([name, "A4 D8 with the degraded list: after minus before (median)", assay, "C0", str(len(moved)), fmt(value), "", "", "below 0 (direction)",
                          "not decided (%d usable runs, floor 200)" % len(moved) if len(moved) < 200 else "pass" if value < 0 else "fail"])
        share = lambda cell: [row.one(key("d3_share", assay)) for _, _, row in arm_rows(data, script, cell, "61") if ok(row, "d3", assay) and row.one(key("d3_share", assay)) is not None]
        low, high = share("C0"), share("C5")
        area = auc(low, high)
        area = None if area is None else max(area, 1 - area)
        lines.append([name, "A4 D3 cannot tell C5 from C0 (area under the curve)", assay, "C0,C5", "%d and %d" % (len(low), len(high)), fmt(area), "", "", "at most 0.65",
                      "not decided (floor 200 per cell)" if min(len(low), len(high)) < 200 else "pass" if area <= 0.65 else "fail"])
        # P3 and P6 (predictions)
        pooled(lines, name, "P3 D3 one or more patterns in T025 (prediction: fewer than 80 %)", assay, exceed(data, script, assay, cells_of(script, ["T025"]), "61", "", "d3", first("d3_k"), lambda row: 0.5), 0.8, True, 0, "prediction")
        for cell in cells_of(script, ["S8", "BU"]):
            pooled(lines, name, "P6 D3 with the batch removed, one or more patterns (prediction)", assay,
                   exceed(data, script, assay, [cell], "61", "", "d3b", first("d3b_k"), lambda row: 0.5), 0.8, False, 0, "prediction")
    # the generator's record of the new cells (their settings as realised: strength, per group, rho), and the statuses of
    # every diagnostic, counted (the runs with a status are reported: 5.4)
    wanted = {"T025": ("strength", 0.25), "T05": ("strength", 0.5), "T1": ("strength", 1.0), "R6N12": ("n", 12.0)}
    for cell, (field, value) in wanted.items():
        seen = sorted({arms["1"].gen.get(field, "") for arms in data.get(script, {}).get(cell, {}).values() if "1" in arms})
        if seen:
            lines.append([name, "generator record", "", cell, "", "", "", "", "%s: %s" % (field, ", ".join(seen)),
                          "as set" if all(number(x) == value for x in seen) else "INSTRUMENT DEFECT (VAL-54)"])
    counts = {}
    for cell, runs in data.get(script, {}).items():
        for arms in runs.values():
            for arm, row in arms.items():
                if arm in ("61", "62", "63", "64", "65"):
                    for k, v in row.st.items():
                        if k.endswith(".status") and k.count(".") <= 3 and "reason" not in k:
                            counts[(cell, arm, k, v)] = counts.get((cell, arm, k, v), 0) + 1
                    counts[(cell, arm, "row", row.status)] = counts.get((cell, arm, "row", row.status), 0) + 1
    for (cell, arm, k, v), n in sorted(counts.items()):
        lines.append([name, "status count", "", cell, str(n), "", "", "", "arm %s %s" % (arm, k), v])


# ---- the presence check --------------------------------------------------------------------------------------------------
def presence(data):
    lines, missing = [], 0
    for script, (name, assays) in SCRIPTS.items():
        if script not in data:
            continue
        for mark, cells, arm, prefix, diagnostic, leaves, se_need, scripts in NEEDS:
            checked = script in scripts
            for cell in cells_of(script, cells):
                seen = cell if cell in data[script] else STAND_IN.get(cell)
                if seen is None or seen not in data[script]:
                    lines.append([name, mark, cell, "", arm, "", "0", "0", "no lifecycle cell stands for it", "not shown"])
                    continue
                if prefix == "decoy." and seen not in ("C0", "C3", "CR"):
                    seen = "CR"
                rows = list(arm_rows(data, script, seen, arm))
                wanted = [key(leaf, assay, prefix) for assay in assays for leaf in leaves]
                with_leaves = sum(all(k in row.dg for k in wanted) for _, _, row in rows)
                diag_ok = sum(all(ok(row, diagnostic, assay, prefix) for assay in assays) for _, _, row in rows)
                absent = sorted({k for _, _, row in rows for k in wanted if k not in row.dg and all(ok(row, diagnostic, a, prefix) for a in assays)})
                note = ""
                if se_need is not None:
                    ref_arm, se_keys = se_need
                    prefixes = [a + "." for a in assays] if len(assays) > 1 else [""]
                    held = sum(1 for run, arms, _ in rows if ref_arm in arms and all(p + k in arms[ref_arm].se for p in prefixes for k in se_keys))
                    note = "arm %s `se` keys in %d runs" % (ref_arm, held)
                    if held == 0:
                        absent.append("se of arm " + ref_arm)
                good = with_leaves > 0 and diag_ok > 0 and not (se_need is not None and held == 0)
                expected_absent = (not checked) or (mark.startswith("A3 D8") or mark.startswith("A4 D8")) and script == "s4"
                missing += (not good) and not expected_absent
                lines.append([name, mark, cell, seen, arm, prefix, str(with_leaves), str(diag_ok), "; ".join(filter(None, [note, "absent: " + ", ".join(absent) if absent else ""])),
                              "present" if good else ("absent (this script does not check the mark)" if expected_absent else "ABSENT")])
    return lines, missing


def main():
    mode, root, out = sys.argv[1:4]
    data, files = load(root)
    print("%d row files; scripts %s" % (len(files), ", ".join(sorted(data))))
    if mode == "presence":
        gate_lines, failed = gate(data)
        lines, missing = presence(data)
        header = ["script", "mark", "cell", "lifecycle_cell", "arm", "prefix", "ok_rows_with_every_leaf", "ok_rows_with_the_diagnostic_ok", "note", "verdict"]
        gate_lines = [[g[0], g[1], "", "", "62", "", g[4], "", g[8], g[9]] for g in gate_lines]
        open(out, "w").write("\n".join("\t".join(r) for r in [header] + gate_lines + lines) + "\n")
        print("presence: %d lines, %d absent; gate %s" % (len(lines), missing, "FAILS" if failed else "holds"))
        sys.exit(1 if missing or failed else 0)
    header = ["script", "mark", "assay", "cells", "usable_runs", "value", "lower95", "upper95", "limit_or_detail", "verdict"]
    lines, failed = gate(data)
    if failed:
        open(out, "w").write("\n".join("\t".join(r) for r in [header] + lines) + "\n")
        print("the instrument gate fails: no mark is read (VAL-54)")
        sys.exit(2)
    for script in sorted(data):
        score_script(data, script, lines)
    open(out, "w").write("\n".join("\t".join(r) for r in [header] + lines) + "\n")
    print("%d lines written" % len(lines))


if __name__ == "__main__":
    main()
