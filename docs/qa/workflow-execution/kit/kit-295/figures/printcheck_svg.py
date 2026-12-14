#!/usr/bin/env python3
"""The declared print check (printcheck.py, copied unchanged from tickets/kit/kit-295-figure-design)
run on a written figure SVG alone: it rebuilds the measured texts from the data-* attributes
and the strokes from the elements, and applies Registry.check.

  python3 -I printcheck_svg.py FIGURE.svg OUT.json

A regression check only: no valve is chosen here. Exit 1 on any failure.
0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.
"""
import json
import os
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import printcheck as pc  # noqa: E402

NS = "{http://www.w3.org/2000/svg}"


def check_svg(path):
    root = ET.parse(path).getroot()
    W, H = (float(v) for v in root.get("viewBox").split()[2:4])
    artwork, cap_allow = float(root.get("data-artwork")), int(root.get("data-caption-lines"))
    reg, cap_lines, cap_wide = pc.Registry(), 0, 0
    for el in root.iter():
        tag = el.tag.replace(NS, "")
        if tag == "text":
            if el.get("data-caption"):
                cap_lines += 1
                cap_wide = max(cap_wide, pc.advance(el.text or "", 8.0))
                continue
            if el.get("data-m") != "1":
                continue
            cell = [float(v) for v in el.get("data-cell").split(",")] if el.get("data-cell") else None
            rot = el.get("data-rot")
            reg.text(float(el.get("x")), float(el.get("y")), el.text or "", float(el.get("font-size")),
                     el.get("text-anchor"), el.get("font-weight") == "bold",
                     float(rot) if rot else None, tuple(cell) if cell else None, el.get("data-slot"))
        elif tag in ("line", "rect", "path", "circle"):
            st = el.get("stroke")
            if st and st != "none":
                reg.stroke(float(el.get("stroke-width")))
    res = reg.check((W, H), artwork, cap_allow)
    if cap_lines > cap_allow:
        res["fails"].append(("caption", "caption lines", f"{cap_lines} lines at 8 pt; {cap_allow} fit"))
    if cap_wide > 494 + 1e-6:
        res["fails"].append(("caption", "caption line width", f"{cap_wide:.1f} pt of 494"))
    res.update(source=os.path.basename(path), caption_lines_in_svg=cap_lines, caption_allowance=cap_allow, artwork=artwork)
    return res


if __name__ == "__main__":
    r = check_svg(sys.argv[1])
    with open(sys.argv[2], "w", encoding="utf-8") as fh:
        json.dump(r, fh, indent=1, ensure_ascii=False)
    print(os.path.basename(sys.argv[1]), "failures", len(r["fails"]), "| texts", r["n_texts"],
          "| min text", r["min_text"], "| min stroke", r["min_stroke"], "| depth", r["depth"],
          "| tightest pair", r["worst_pair"][0] if r["worst_pair"] else None)
    for f in r["fails"]:
        print("  FAIL", *f)
    sys.exit(1 if r["fails"] else 0)
