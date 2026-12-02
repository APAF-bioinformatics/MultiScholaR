# KIT-295 lifecycle read 7: re-classify the six stored final-head lifecycles from their records (a re-read, not a re-run).
# The rule of k295MapRefusal: for a cell that did not complete, the LAST step whose message matches the pattern table,
# whatever its outcome, the ITSD step (qc_itsd) excluded. Usage: python3 -I reclass-six.py <dir with f-<name>/results/scripts/1/out/records> > reclass-six.tsv
import csv, glob, json, os, re, sys
here = os.path.dirname(os.path.abspath(__file__))
table = list(csv.DictReader(open(os.path.join(here, "message-patterns.tsv")), delimiter="\t", quoting=csv.QUOTE_NONE))
def cls(msg):
    for row in table:
        if row["pattern"] and re.search(row["pattern"], msg or ""):
            return row["class"]
    return None
print("\t".join(["run", "old_outcome", "old_step", "old_class", "new_outcome", "new_step", "new_class", "later_steps_ran"]))
for d in sorted(glob.glob(os.path.join(sys.argv[1], "f-*", "results", "scripts", "1", "out", "records", "*"))):
    r = json.load(open(os.path.join(d, "record.json")))
    if r["outcome"] == "completed":
        continue
    new_step = new_cls = None
    for s in reversed(r["steps"]):
        if s["step"] == "qc_itsd":
            continue
        c = cls(s["message"] if s["message"] != "NA" else "")
        if c:
            new_step, new_cls = s["step"], c
            break
    later = ""
    if new_step:
        names = [s["step"] for s in r["steps"]]
        later = ",".join(s["step"] + ":" + s["outcome"] for s in r["steps"][names.index(new_step) + 1:])
    print("\t".join([r["run"], r["outcome"], str(r.get("refusal_step")), str(r.get("refusal_class")),
                     "refused" if new_cls else r["outcome"], new_step or "NA", new_cls or "NA", later or "none"]))
