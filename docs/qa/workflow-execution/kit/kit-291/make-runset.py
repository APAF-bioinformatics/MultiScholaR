# KIT-291 (5.2): the data sets a counted run covers. Reads KIT-188's counted deciding rows (GA arm, scoring set T) and writes the
# (cell, scenario, mask, rep) keys of the masked conditions (VD 5 % and VD 20 %) whose GA journey estimated at least one factor in some
# assay (k above 0, or not recorded), plus every masked condition of data sets 1 to 20 (the replay sample). A data set whose GA rows
# all have k = 0 is left out: with W NULL the guard is never entered (F9), so its guarded arms equal GA's rows. Stdlib only.
# Usage: python3 -I make-runset.py <KIT-188 counted rows dir> <out .tsv.gz>
import csv, glob, gzip, sys

rows_dir, out = sys.argv[1], sys.argv[2]
seen = {}
for path in sorted(glob.glob(rows_dir.rstrip("/") + "/*/*.tsv.gz")):
    with gzip.open(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["job"] != "deciding" or row["cell"] not in ("L12", "M12") or row["arm"] != "GA" or row["scoreset"] != "T":
                continue
            if row["mask"] not in ("vd5", "vd20"):
                continue
            key = (row["cell"], row["scenario"], row["mask"], int(row["rep"]))
            positive = row["k"] != "0"
            seen[key] = seen.get(key, False) or positive
selected = sorted(key for key, positive in seen.items() if positive or key[3] <= 20)
with gzip.open(out, "wt") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["cell", "scenario", "mask", "rep"])
    for key in selected:
        writer.writerow(key)
print("conditions", len(seen), "selected", len(selected), "with k = 0 left out", len(seen) - len(selected))
