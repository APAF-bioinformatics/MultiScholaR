"""Panel a of F-J: the PCA pair (KIT-295 9.3, items 8 to 10), drawn from the R1 export.

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.

Export format (restart-rules R1): set, unit, option, sample, group, PC1, PC2, var_share_PC1,
var_share_PC2, n_samples_retained, n_common_features. Real per-sample scores of the
non-redistributable sets are never committed (VAL-47 ruling): only a synthetic fixture is.
"""
import csv

from kit295_canvas import AXIS, INK, SEC, tw

COLUMNS = ["set", "unit", "option", "sample", "group", "PC1", "PC2", "var_share_PC1", "var_share_PC2",
           "n_samples_retained", "n_common_features"]
# item 10: slots by alphabetical order of the group id; colour and shape together
SLOTS = [("#6a4ce2", "circle"), ("#E69F00", "tri_up"), ("#008a17", "square"), ("#56B4E9", "diamond"),
         ("#AA3377", "tri_down")]
PAIR = ("none", "groups_all_features")


def load_pca(path):
    """rows by set; checks the R1 columns."""
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    miss = [c for c in COLUMNS if rows and c not in rows[0]]
    if miss:
        raise ValueError(f"PCA export lacks columns {miss}")
    by = {}
    for r in rows:
        by.setdefault(r["set"], []).append(r)
    return by


def _centroid(pts, group, k):
    v = [p[k] for p in pts if p["group"] == group]
    return sum(v) / len(v) if v else 0.0


def model(rows, first_group, pair=PAIR):
    """Pure geometry of the pair. Returns None entries for a preset with no rows (refused).

    Sign rule (item 9): each component is flipped so that the first group of the primary contrast has a
    non-negative centroid coordinate. Shared limits: symmetric about 0, half-range = 1.05 x the largest
    absolute PC1 or PC2 score of either panel. Marker radius 1.6 pt when n <= 60, else 1.2 pt."""
    out = {"pair": {}, "groups": sorted({r["group"] for r in rows})}
    mx = 0.0
    for opt in pair:
        sel = [r for r in rows if r["option"] == opt]
        if not sel:
            out["pair"][opt] = None
            continue
        pts = [dict(sample=r["sample"], group=r["group"], PC1=float(r["PC1"]), PC2=float(r["PC2"])) for r in sel]
        for k in ("PC1", "PC2"):
            if _centroid(pts, first_group, k) < 0:
                for p in pts:
                    p[k] = -p[k]
        mx = max([mx] + [abs(p[k]) for p in pts for k in ("PC1", "PC2")])
        out["pair"][opt] = dict(points=pts, n=int(float(sel[0]["n_samples_retained"])),
                                share1=float(sel[0]["var_share_PC1"]), share2=float(sel[0]["var_share_PC2"]),
                                nfeat=int(float(sel[0]["n_common_features"])),
                                centroids={g: (_centroid(pts, g, "PC1"), _centroid(pts, g, "PC2")) for g in out["groups"]})
    out["half"] = 1.05 * mx
    ns = [v["n"] for v in out["pair"].values() if v]
    out["radius"] = 1.6 if (ns and max(ns) <= 60) else 1.2
    out["slots"] = {g: SLOTS[i % len(SLOTS)] for i, g in enumerate(out["groups"])}
    return out


def marker(cv, shape, x, y, r, fill):
    """A marker of radius r, opacity 0.85, no outline."""
    a = f'fill="{fill}" fill-opacity="0.85" stroke="none"'
    if shape == "circle":
        cv.out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" {a}/>')
        return
    if shape == "square":
        d = f"M{x - r:.2f} {y - r:.2f} L{x + r:.2f} {y - r:.2f} L{x + r:.2f} {y + r:.2f} L{x - r:.2f} {y + r:.2f} Z"
    elif shape == "diamond":
        d = f"M{x:.2f} {y - r * 1.25:.2f} L{x + r * 1.25:.2f} {y:.2f} L{x:.2f} {y + r * 1.25:.2f} L{x - r * 1.25:.2f} {y:.2f} Z"
    elif shape == "tri_up":
        d = f"M{x:.2f} {y - r * 1.2:.2f} L{x + r * 1.2:.2f} {y + r * 0.9:.2f} L{x - r * 1.2:.2f} {y + r * 0.9:.2f} Z"
    else:
        d = f"M{x - r * 1.2:.2f} {y - r * 0.9:.2f} L{x + r * 1.2:.2f} {y - r * 0.9:.2f} L{x:.2f} {y + r * 1.2:.2f} Z"
    cv.out.append(f'<path d="{d}" {a}/>')


LONGEST_CLASS = "omics_ruv_insufficient_controls"      # the longest declared refusal class (worst case)


def wrap_class(text, width, size=4.5):
    """Lines of `text` no wider than `width`, broken after underscores (a class is one word)."""
    parts, cur, out = [], "", []
    for tok in text.replace("_", "_\0").split("\0"):
        parts.append(tok)
    for tok in parts:
        if cur and tw(cur + tok, size) > width:
            out.append(cur)
            cur = tok
        else:
            cur += tok
    if cur:
        out.append(cur)
    return out


def draw(cv, fj, b, T, b0, rows, first_group, refused=None, assay_note=None):
    """Draw the pair into the sub-band; returns the model. refused: {option: class} for a refused preset."""
    if getattr(fj, "worst", False) and fj.bands[0] is b:        # worst case: the first band's second panel is refused
        rows = [r for r in rows if r["option"] != PAIR[1]]
        refused = dict(refused or {}, **{PAIR[1]: LONGEST_CLASS})
    m = model(rows, first_group)
    titles = ("None", "Groups, all features") if fj.variant == "A" else ("No RUV", "Groups, all features")
    S = fj.PCA_S
    for (px, opt, title) in ((fj.PCA1, PAIR[0], titles[0]), (fj.PCA2, PAIR[1], titles[1])):
        cv.text(px + S / 2, T + 11.3, title, 4.8, "middle", cell=(px - 2, T + 6.5, px + S + 2, b0), slot="PCA title")
        cv.rect(px, b0, S, S, stroke=AXIS, sw=0.5)
        p = m["pair"][opt]
        if p is None:
            cls = (refused or {}).get(opt, "")
            lines = ["refused:"] + wrap_class(cls, S - 4) if cls else ["not in the export"]
            y0 = b0 + S / 2 + 1.5 - (len(lines) - 1) * 2.6
            for k, ln in enumerate(lines):
                cv.text(px + S / 2, y0 + k * 5.2, ln, 4.5, "middle", SEC,
                        cell=(px + 1, y0 - 3.4 + k * 5.2, px + S - 1, y0 + 1.8 + k * 5.2), slot="PCA refused")
            continue
        cx0, cy0, sc = px + S / 2, b0 + S / 2, (S / 2) / m["half"]
        for pt in p["points"]:
            col, shp = m["slots"][pt["group"]]
            marker(cv, shp, cx0 + pt["PC1"] * sc, cy0 - pt["PC2"] * sc, m["radius"], col)
        for g, (c1, c2) in p["centroids"].items():          # a 4 pt ink cross at each group centroid
            x, y = cx0 + c1 * sc, cy0 - c2 * sc
            cv.line(x - 2, y, x + 2, y, INK, 0.6)
            cv.line(x, y - 2, x, y + 2, INK, 0.6)
        cv.text(px + S / 2, b0 + S + 5.6, f"PC1 {p['share1'] * 100:.1f} %", 4.5, "middle", SEC,
                cell=(px, b0 + S, px + S, b0 + S + 7.2), slot="PC label")
        cv.text(px + 4.5, b0 + S / 2, f"PC2 {p['share2'] * 100:.1f} %", 4.5, "middle", SEC, rot=-90,
                cell=(px, b0, px + 6.5, b0 + S), slot="PC label")
    # key under the pair: line 1 the group glyphs and names, line 2 n and the half-range, printed once
    pcell = (fj.PCA1 - 1, T + 71.5, fj.LAB_L - 1, T + fj.ROW_H)
    gy = T + 76.3
    if assay_note:
        cv.text(fj.PCA1, T + 76.3, assay_note, 4.5, fill=SEC, cell=pcell, slot="PCA note, lipid assay")
        gy = T + 82.3
    gx = fj.PCA1
    for g in m["groups"]:
        col, shp = m["slots"][g]
        marker(cv, shp, gx + 1.6, gy - 1.6, 1.4, col)
        cv.text(gx + 4.2, gy, g, 4.5, fill=SEC, cell=pcell, slot="PCA group key")
        gx += 4.2 + tw(g, 4.5) + 3
    n = next((v["n"] for v in m["pair"].values() if v), None)
    note = f"{n} samples · ± {m['half']:.1f} log2 units"
    if assay_note:
        cv.text(gx + 1, gy, "· " + note, 4.5, fill=SEC, cell=pcell, slot="PCA note")
    else:
        cv.text(fj.PCA1, T + 82.3, note, 4.5, fill=SEC, cell=pcell, slot="PCA note")
    return m
