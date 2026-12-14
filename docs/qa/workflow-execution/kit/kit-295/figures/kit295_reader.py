"""Reader for the 0.9.2 aggregates (KIT-317 results-092): builds every number
that F-J and F-K plot, each with its source file and row.

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.
Stdlib only. Read-only: the aggregates are public tables.

A "dataset" is a selection of twin rows of one request folder (one set, or one
family of units). Values over units are medians (item 12); the interval over
units follows item 18 (minimum to maximum below 10 units, 2.5th to 97.5th
percentile type 7 from 10 units).
"""
import csv
import math
import os
import statistics

NA = ("NA", "", None)

# the primary contrast of each set, fixed by matching the twin's n_calls to
# metrics.tsv truth_n_calls for every option (test_primary_contrast_matches_twin)
PRIMARY = {
    "p15": "H1E_E-H1E_C", "cox": "H-L", "ion1": "E-A", "tmt": "L1-L05",
    "seqc": "A-B", "quartet_bal": "D5-D6", "schurch_full": "Snf2-WT",
    "A15": "D5-D6", "lipid_full": "B-A", "lipid_s0": "B-A", "tmt_tech": None,
}
# truth tag in metrics.tsv `detail` for each set (the cited ticket)
TRUTH = {"p15": "k160", "cox": "k161", "ion1": "k161share", "tmt": "k162", "seqc": "k163ercc",
         "quartet_bal": "k163", "schurch_full": "k163", "A15": "k166", "lipid_full": "k165",
         "lipid_s0": "k165"}
DIRS = {
    "r1a": "k317-r1a-dia", "r1b": "k317-r1b-limpa", "r2": "k317-r2-lfq-tmt",
    "r3": "k317-r3-tmt-tech", "r4a": "k317-r4a-trx-quartet-bal-pairs",
    "r4a1": "k317-r4a-trx-quartet-bal-pairs-resend1", "r5a": "k317-r5a-trx-airway-seqc",
    "r5b": "k317-r5b-trx-schurch", "r6a": "k317-r6a-metab-a15-c0", "r6c": "k317-r6c-metab-c2-resend1",
    "r7a": "k317-r7a-lipid-s0", "r7b": "k317-r7b-lipid-s1", "r8a": "k317-r8a-lipid-s2",
    "r8b": "k317-r8b-lipid-s3", "r9": "k317-r9-lipid-full",
}


def num(x):
    """float, or None for NA / empty / not a number."""
    if x in NA:
        return None
    try:
        v = float(x)
    except ValueError:
        return None
    return None if math.isnan(v) else v


def quantile7(xs, p):
    """Quantile type 7 (linear interpolation), as 6.4 'Intervals' declares."""
    xs = sorted(xs)
    h = (len(xs) - 1) * p
    lo = math.floor(h)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (h - lo) * (xs[hi] - xs[lo])


class Agg:
    """Median over units, with the interval over units (item 18). srcs = [(file, line), ...]."""

    def __init__(self, vals, srcs):
        pairs = [(v, s) for v, s in zip(vals, srcs) if v is not None]
        self.vals = [v for v, _ in pairs]
        self.srcs = [s for _, s in pairs]
        self.n = len(self.vals)
        self.n_missing = len(vals) - self.n
        self.value = statistics.median(self.vals) if self.vals else None
        self.lo = self.hi = self.caps = None
        if self.n > 1:
            if self.n < 10:
                self.lo, self.hi, self.caps = min(self.vals), max(self.vals), True
            else:
                self.lo, self.hi, self.caps = quantile7(self.vals, 0.025), quantile7(self.vals, 0.975), False

    @property
    def ok(self):
        return self.value is not None


class Results:
    """The results-092 folder: twin rows and metrics rows with their file and line."""

    def __init__(self, root):
        self.root = root
        self._twin, self._met = {}, {}

    def path(self, d, name):
        return os.path.join(self.root, d, name)

    def twin(self, key):
        if key not in self._twin:
            f = self.path(DIRS[key], "table-twin.tsv")
            with open(f, encoding="utf-8", newline="") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            for i, r in enumerate(rows):
                r["_file"] = f"{DIRS[key]}/table-twin.tsv"
                r["_line"] = i + 2
            self._twin[key] = rows
        return self._twin[key]

    def metrics(self, key):
        """index: (run, measure, assay, contrast, detail) -> (value string, status, file, line)"""
        if key not in self._met:
            f = self.path(DIRS[key], "metrics.tsv")
            idx = {}
            with open(f, encoding="utf-8", newline="") as fh:
                rd = csv.reader(fh, delimiter="\t")
                head = next(rd)
                col = {c: i for i, c in enumerate(head)}
                for i, r in enumerate(rd):
                    k = (r[col["run"]], r[col["measure"]], r[col["assay"]], r[col["contrast"]], r[col["detail"]])
                    idx.setdefault(k, (r[col["value"]], r[col["status"]], f"{DIRS[key]}/metrics.tsv", i + 2))
            self._met[key] = idx
        return self._met[key]

    def select(self, key, set_=None, level=None, design=""):
        """Twin rows of one dataset: the shipped variant (N1, no batch-design arms), one design.
        design '' = design A; 'B' = the technical-replicate design of T-L4."""
        out = []
        for r in self.twin(key):
            run = r["run"]
            if "_designBD" in run or "_N2" in run:
                continue
            if ("_designB" in run) != (design == "B"):
                continue
            if set_ is not None and r["set"] != set_:
                continue
            if level is not None and r["level"] != level:
                continue
            out.append(r)
        return out


class Dataset:
    """One column of panel b / one mark family: twin rows by option with the units they cover."""

    def __init__(self, res, key, rows, set_name, assay=None):
        self.res, self.key, self.set = res, key, set_name
        if assay:
            rows = [r for r in rows if r["assay"] == assay]
        self.rows = rows
        self.by_opt = {}
        for r in rows:
            d = self.by_opt.setdefault(r["option"], {})
            if r["unit"] in d:
                raise ValueError(f"duplicate unit row {key} {r['run']}")
            d[r["unit"]] = r
        self.units = sorted({r["unit"] for r in rows})

    def options(self):
        return set(self.by_opt)

    def status(self, opt):
        """'completed' (every unit), 'partial' (some units) or None (no run in the aggregates)."""
        have = self.by_opt.get(opt)
        if not have:
            return None
        return "completed" if len(have) == len(self.units) else "partial"

    def twin_agg(self, opt, col):
        rows = list(self.by_opt.get(opt, {}).values())
        return Agg([num(r[col]) for r in rows], [(r["_file"], r["_line"]) for r in rows])

    def metric_agg(self, opt, measure, contrast=None, detail=None, assay=None, transform=None):
        """Aggregate a metrics.tsv measure over the units of the option (value strings)."""
        rows = list(self.by_opt.get(opt, {}).values())
        idx = self.res.metrics(self.key)
        vals, srcs = [], []
        for r in rows:
            a = assay if assay is not None else r["assay"]
            k = (r["run"], measure, a, contrast if contrast is not None else "", detail if detail is not None else "")
            hit = idx.get(k)
            if hit is None:
                vals.append(None)
                srcs.append((f"{DIRS[self.key]}/metrics.tsv", 0))
                continue
            v = num(hit[0])
            vals.append(transform(v) if (transform and v is not None) else v)
            srcs.append((hit[2], hit[3]))
        return Agg(vals, srcs)

    def metric_status(self, opt, measure, contrast=None, detail=None):
        rows = list(self.by_opt.get(opt, {}).values())
        idx = self.res.metrics(self.key)
        out = []
        for r in rows:
            k = (r["run"], measure, r["assay"], contrast if contrast is not None else "", detail if detail is not None else "")
            hit = idx.get(k)
            out.append(hit[1] if hit else "missing")
        return out

    def groups(self):
        """G: the distinct group names in the contrasts of calls_calls of the none runs."""
        names = set()
        for (run, m, a, c, d), hit in self.res.metrics(self.key).items():
            if m == "calls_calls" and c and run in {r["run"] for r in self.by_opt.get("none", {}).values()}:
                names.update(c.split("-"))
        return len(names), sorted(names)
