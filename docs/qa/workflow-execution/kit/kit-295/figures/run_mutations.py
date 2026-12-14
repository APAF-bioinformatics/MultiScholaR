#!/usr/bin/env python3
"""Mutation runs of the self-test: each mutation is applied to a temporary copy of the figure code and the
self-test must fail. 0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.

  KIT295_RESULTS=/path/to/results-092 python3 -I run_mutations.py OUT.txt
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = [f for f in os.listdir(HERE) if f.endswith(".py") or f == "fixtures"]
MUTATIONS = [
    ("M1 column c on a linear axis", "kit295_fj.py", "t = math.log2(v) / self.hc", "t = (v - 1) / self.hc"),
    ("M2 a square lane's none tick taken from the exemplar (F-K)", "kit295_fk.py",
     "cell_values(st, d, \"none\", shape)", "cell_values(st, st[\"lanes\"][\"circle\"], \"none\", \"circle\")"),
    ("M3 5th to 95th percentile instead of 2.5th to 97.5th", "kit295_reader.py",
     "quantile7(self.vals, 0.025), quantile7(self.vals, 0.975)", "quantile7(self.vals, 0.05), quantile7(self.vals, 0.95)"),
    ("M4 filled and open marks swapped in column c", "kit295_fj.py",
     "cv.shape(s, xs, yy, False)", "cv.shape(s, xs, yy, True)"),
    ("M5 SEQC read against the wrong contrast", "kit295_reader.py", "\"seqc\": \"A-B\"", "\"seqc\": \"B-A\""),
    ("M6 T-L4 read against the wrong truth tag (F-K)", "kit295_fk.py", "c=p[\"A15\"], t=\"k166\"", "c=p[\"A15\"], t=\"k165\""),
    ("M7 F-K error read in the wrong class (p15 as null)", "kit295_fk.py",
     "c=p[\"p15\"], t=\"k160\", err=\"positive\"", "c=p[\"p15\"], t=\"k160\", err=\"null\""),
    ("M8 d axis fixed at 0.1", "kit295_fj.py", "self.dmax = ladder(mx_d, (0.1, 0.25, 0.5, 1))", "self.dmax = 0.1"),
    ("M9 mean instead of median over units", "kit295_reader.py",
     "self.value = statistics.median(self.vals) if self.vals else None",
     "self.value = statistics.mean(self.vals) if self.vals else None"),
    ("M10 N2 rows admitted", "kit295_reader.py",
     "if \"_designBD\" in run or \"_N2\" in run or is_wx(run):\n                continue", "if \"_designBD\" in run or is_wx(run):\n                continue"),
    ("M11 S_df drawn before S (F-J)", "kit295_fj.py", "FLIP", "FLIP"),
    ("M12 F-K bias drawn before the RMSE tick", "kit295_fk.py", "FLIP", "FLIP"),
    ("M13 counts of the first unit, not the unit nearest the median (F-14)", "kit295_fj.py",
     "i = a.nearest_index()", "i = 0"),
    ("M14 DIA tag 'default with limpa' dropped (layout B)", "kit295_fj.py", "default with limpa", "default"),
    ("M15 F-J worst strings shortened to 8/8", "kit295_fj.py", '"dia": ("8888/8888", "8888", "0.25")', '"dia": ("8/8", "8", "0.25")'),
    ("M16 F-K worst strings shortened to 8/8", "kit295_fk.py", '"twin_fdp": ("8888.5/8888", "8888")', '"twin_fdp": ("8/8", "8")'),
    ("M17 worst case without the '<0.01' slot (F-J)", "kit295_fj.py", '"S": "S <0.01", "S_df": "S_df <0.01"', '"S": "S 88.8", "S_df": "S_df 88.8"'),
    ("M18 worst case F-K Quartet RNA string shortened", "kit295_fk.py", '"outside": ("88888/88888", "8888")', '"outside": ("888.5/8888", "8888")'),
    ("M19 panel a refused class on one unwrapped line", "kit295_panel_a.py",
     'lines = ["refused:"] + wrap_class(cls, S - 4) if cls', 'lines = ["refused: " + cls] if cls'),
    ("M20 panel a refused state missing from the worst case", "kit295_panel_a.py", 'getattr(fj, "worst", False) and', 'False and'),
    ("M21 supplementary WX rows admitted to the main rows", "kit295_reader.py",
     'if "_designBD" in run or "_N2" in run or is_wx(run):', 'if "_designBD" in run or "_N2" in run:'),
    ("M22 da_test_applied_equals_requested not required", "kit295_reader.py",
     'if "FALSE" in res or (has_wx and (not res or any(x != "TRUE" for x in res))):', 'if False:'),
    ("M23 WX refusals matched to the main rows", "kit295_reader.py",
     'or "_N2" in run or is_wx(run) or ("_designBD" in run):', 'or "_N2" in run or ("_designBD" in run):'),
    ("M24 da-test check keeps only the last row", "kit295_reader.py",
     'res = self.da_results(key)\n', 'res = self.da_results(key)[-1:]\n'),
    ("M25 F-J caption states limma-voom although the check is absent", "kit295_fj.py",
     'if self.res.da_checked():', 'if True:'),
    ("M26 F-K caption states limma-voom although the check is absent", "kit295_fk.py",
     'if self.res.da_checked():', 'if True:'),
    ("M27 F-K caption loses the per-set test sentence", "kit295_fk.py",
     'Transcriptomics calls: " + self.tests_sentence() + ".', 'Transcriptomics calls.'),
    ("M28 F-J caption loses the per-set test sentence", "kit295_fj.py",
     '"(" + self.tests_sentence() + "). ', '"(). '),
    ("M29 panel a PC2 label back inside the square, rotated", "kit295_panel_a.py",
     'cv.text(px + S / 2, b0 + S + 5.6, f"PC1', 'cv.text(px + 4.5, b0 + S / 2, "x", 4.5, rot=-90, slot="PC label"); cv.text(px + S / 2, b0 + S + 5.6, f"PC1'),
]


def flip_fj(src):
    a = src.index("        if s != \"tri_down\":\n            if sa.ok:")
    b = src.index("        cv.rid = log.add(\"c\", b[\"key\"], d.set, opt, s, \"S_df_ratio\", agg=a, axis=ax)")
    e = src.index("        cv.rid = None\n", b) + len("        cv.rid = None\n")
    return src[:a] + src[b:e] + src[a:b] + src[e:]


def flip_fk(src):
    a = src.index("            if rmse.ok:\n                xr, pr")
    b = src.index("            if bias.ok:\n                xb, pb")
    e = src.index("        # counts beside the marks")
    return src[:a] + src[b:e] + src[a:b] + src[e:]


def run_tests(d):
    p = subprocess.run([sys.executable, "-I", "test_kit295_figures.py"], cwd=d, capture_output=True, text=True,
                       env=dict(os.environ))
    names = sorted(set(re.findall(r"^(?:FAIL|ERROR): (test_\w+)", p.stderr, re.M)))
    last = p.stderr.strip().splitlines()[-1] if p.stderr.strip() else ""
    return p.returncode, names, last


def main(out):
    lines = []
    with tempfile.TemporaryDirectory() as tmp:
        d = os.path.join(tmp, "f")
        shutil.copytree(HERE, d, ignore=shutil.ignore_patterns("output", "__pycache__"))
        code, names, last = run_tests(d)
        lines.append(f"baseline (no mutation): exit {code}; {last}")
        for name, fn, old, new in MUTATIONS:
            shutil.rmtree(d)
            shutil.copytree(HERE, d, ignore=shutil.ignore_patterns("output", "__pycache__"))
            path = os.path.join(d, fn)
            src = open(path, encoding="utf-8").read()
            if old == "FLIP":
                mutated = flip_fj(src) if fn == "kit295_fj.py" else flip_fk(src)
            else:
                assert src.count(old) >= 1, (name, "pattern not found")
                mutated = src.replace(old, new)
            assert mutated != src, name
            open(path, "w", encoding="utf-8").write(mutated)
            code, names, last = run_tests(d)
            verdict = "KILLED" if code != 0 else "SURVIVED"
            lines.append(f"{name}: {verdict}; failing tests: {', '.join(names) if names else '-'}; {last}")
        env = dict(os.environ)
        env.pop("KIT295_RESULTS", None)
        p = subprocess.run([sys.executable, "-I", "test_kit295_figures.py"], cwd=d, capture_output=True, text=True, env=env)
        lines.append(f"E1 suite without KIT295_RESULTS: {'KILLED' if p.returncode != 0 else 'SURVIVED'} (must fail, not skip to OK)")
    text = "\n".join(lines) + "\n"
    print(text)
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(text)
    return 1 if any("SURVIVED" in ln for ln in lines) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
