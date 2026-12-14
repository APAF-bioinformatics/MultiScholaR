#!/usr/bin/env python3
"""Builds F-J and F-K from the 0.9.2 aggregates (figure-code proof, VAL-963; not the paper's figure).

  python3 -I build_figures.py RESULTS_DIR OUT_DIR [--valve-fj N] [--valve-fk N] [--no-fk]
      [--refused FILE]      refused-cells list of rule R2 (tab separated), drawn as refused or failed cells
      [--pca-scores FILE]   PCA scores in the R1 export format (draws panel a; layout B)
      [--worst]             every result-dependent slot holds its declared worst-case string; the outputs
                            are written to OUT_DIR/worst-case

RESULTS_DIR is docs/qa/kit-317/results-092 of origin/k317-results-092.
Writes, per variant (A = r1.9, B = restart): the SVG, its plot table (the figure's own table twin)
and the generator's own print-check JSON.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from kit295_reader import Results, load_refused  # noqa: E402
import kit295_panel_a  # noqa: E402
from kit295_fj import FJ  # noqa: E402


def main(argv):
    res_dir, out_dir = argv[1], argv[2]
    vfj = int(argv[argv.index("--valve-fj") + 1]) if "--valve-fj" in argv else 2
    vfk = int(argv[argv.index("--valve-fk") + 1]) if "--valve-fk" in argv else 1
    worst = "--worst" in argv
    if worst:
        out_dir = os.path.join(out_dir, "worst-case")
    os.makedirs(out_dir, exist_ok=True)
    refused = load_refused(argv[argv.index("--refused") + 1]) if "--refused" in argv else None
    pca = kit295_panel_a.load_pca(argv[argv.index("--pca-scores") + 1]) if "--pca-scores" in argv else None
    res = Results(res_dir, refused=refused)
    summary = {}
    for variant, tag in (("A", "r1.9"), ("B", "restart")):
        f = FJ(res, variant, vfj, worst=worst, pca=pca if variant == "B" else None)
        f.build()
        base = os.path.join(out_dir, f"F-J-{tag}")
        with open(base + ".svg", "w", encoding="utf-8") as fh:
            fh.write(f.svg())
        f.log.write(base + ".plot-table.tsv")
        chk = f.check()
        with open(base + ".generator-check.json", "w", encoding="utf-8") as fh:
            json.dump(chk, fh, indent=1, ensure_ascii=False)
        summary[f"F-J {tag}"] = (len(chk["fails"]), chk["artwork"], chk["key_lines"], chk["caption_wrapped"])
    if "--no-fk" not in argv:
        try:
            from kit295_fk import FK
        except ImportError:
            FK = None
        if FK:
            for variant, tag in (("A", "r1.9"), ("B", "restart")):
                f = FK(res, variant, vfk, worst=worst)
                f.build()
                base = os.path.join(out_dir, f"F-K-{tag}")
                with open(base + ".svg", "w", encoding="utf-8") as fh:
                    fh.write(f.svg())
                f.log.write(base + ".plot-table.tsv")
                chk = f.check()
                with open(base + ".generator-check.json", "w", encoding="utf-8") as fh:
                    json.dump(chk, fh, indent=1, ensure_ascii=False)
                summary[f"F-K {tag}"] = (len(chk["fails"]), chk["artwork"], chk["key_lines"], chk["caption_wrapped"])
    for k, v in summary.items():
        print(k, "failures", v[0], "artwork", v[1], "key lines", v[2], "caption lines", v[3])


if __name__ == "__main__":
    main(sys.argv)
