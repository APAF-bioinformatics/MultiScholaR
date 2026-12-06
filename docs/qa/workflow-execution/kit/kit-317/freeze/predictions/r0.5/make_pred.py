# r0.5 of the KIT-317 predictions generator (M-08 of AUDIT-KIT-317-r05-text-20261206).
# Source: r0.4/make_pred.py (sha256 2d67bdf91dfe0c6e06e6c90115b7107f83daab1146a703fe9ebe65985b120c0a), which built the r0.4 TSV from pred091.tsv and cannot express an r0.5 change.
# This generator does not rebuild rows from pred091.tsv. It starts from the pinned r0.4 TSV and applies, in this order:
#   1. replace the 19 first_pass_nulls rows by the rows of r0.5-S2-rows.tsv (key asserted, row position kept);
#   2. round-1 edits (Q1 decided, 0.9.1 control-count labels, T-L4 null measures; r0.4 lines 6, 12, 18, 24, 30, 53, 64, 72, 80);
#   3. Q3 decided (VAL-586) on the 17 batch_declared strings still marked "pending owner Q3";
#   4. H-03 overlay (the outcome class, not the statistic, is observed at L0; lines 17, 37, 42, 109, 115);
#   5. KIT-320 notes (20 rows);
#   6. KIT-318 (10 transcriptomics legacy rows: carried -> changed, class prediction; H-01);
#   7. D-2 notes (F8 observable; lines 130, 131, 162 to 165).
# The edits are rows of edits-r05.tsv (step, tsv_line = line of the r0.4 file with the header as line 1, key = the 7 key columns joined by "|", column,
# old_text, new_text, reason_r05). old_text must occur exactly once in the field; "*" replaces the whole field; "+" appends new_text after one space.
# Steps must be non-decreasing in the table. New columns: changed_vs_r04 (yes or no) and reason_r05.
# Usage: python3 -I make_pred.py [--out DIR]    (default DIR = this folder; the final TSV is written only at the re-pin, with --out left at its default)
# Reads no R, no run, no data file. Output: counted-predictions-0.9.2-r0.5.tsv, diff-summary-vs-r0.4.txt and, when the snapshot KIT-317-r0.5.md is present, SHA256SUMS.pin.
import csv, sys, os, hashlib
from collections import Counter
HERE=os.path.dirname(os.path.abspath(__file__))+"/"
OUT=HERE
if "--out" in sys.argv: OUT=os.path.abspath(sys.argv[sys.argv.index("--out")+1])+"/"
os.makedirs(OUT,exist_ok=True)
def sha(p): return hashlib.sha256(open(p,"rb").read()).hexdigest()
R04=HERE+"../r0.4/counted-predictions-0.9.2-r0.4.tsv"; S2=HERE+"../r0.5-S2-rows.tsv"; EDITS=HERE+"edits-r05.tsv"
assert sha(R04)=="07c20c861b17f1e4eb770ab86752b8d2ac914dca86111359b5f5772731dcc757","r0.4 TSV is not the pinned file"
assert sha(S2)=="ab0e6873c5ec97f7038b6dd6af36c3667a2197bd71718fda4cd8031e9580d256","r0.5-S2-rows.tsv is not the pinned file"
KEY=("ticket","set","units","route","variant","design","option")
key=lambda r:tuple(r[c] for c in KEY)
rd=csv.DictReader(open(R04,newline=""),delimiter="\t"); cols04=rd.fieldnames; old=list(rd)
rows=[dict(r) for r in old]
assert len(rows)==164 and len(cols04)==22
rs=csv.DictReader(open(S2,newline=""),delimiter="\t"); assert rs.fieldnames==cols04; s2=list(rs); assert len(s2)==19
# ---- step 1: the 19 S2 rows ----
pos={key(r):i for i,r in enumerate(old)}
s2_idx=set()
for r in s2:
    i=pos[key(r)]; assert old[i]["option"]=="first_pass_nulls" and i not in s2_idx
    rows[i]=dict(r); s2_idx.add(i)
    marker="| r0.5 S2 head B: "; assert marker in r["reason"],("no head-B clause in the reason of S2 row",i+2)
assert sum(1 for r in old if r["option"]=="first_pass_nulls")==19
# ---- steps 2 to 7: the edit table ----
edits=[l.rstrip("\n").split("\t") for l in open(EDITS,newline="")]
hdr=edits[0]; assert hdr==["step","tsv_line","key","column","old_text","new_text","reason_r05"],hdr
edits=[dict(zip(hdr,e)) for e in edits[1:]]
reasons={i:[] for i in range(len(rows))}
declared={i:set() for i in range(len(rows))}
last=0
for e in edits:
    assert all(len(x) for x in (e["step"],e["tsv_line"],e["column"],e["old_text"],e["new_text"],e["reason_r05"])),e
    s=int(e["step"]); assert 2<=s<=7 and s>=last,("edit steps out of order",e); last=s
    i=int(e["tsv_line"])-2; assert 0<=i<164
    assert "|".join(old[i][c] for c in KEY)==e["key"],("key mismatch at r0.4 line",e["tsv_line"])
    c=e["column"]; assert c in cols04 and c not in KEY
    f=rows[i][c]
    if e["old_text"]=="*": rows[i][c]=e["new_text"]
    elif e["old_text"]=="+": rows[i][c]=f+" "+e["new_text"]
    else:
        assert f.count(e["old_text"])==1,("old_text must occur exactly once",e["tsv_line"],c,e["old_text"][:50],f.count(e["old_text"]))
        rows[i][c]=f.replace(e["old_text"],e["new_text"])
    declared[i].add(c)
    if e["reason_r05"] not in reasons[i]: reasons[i].append(e["reason_r05"])
# ---- new columns and assertions ----
S2_COLS={"predicted_outcome","basis","note","slot","basis_class","run_id","pinned_r01","obs_091","reason","batch_declared"}
out=[]; chg_cols=Counter(); n_changed=0
for i,r in enumerate(rows):
    changed=[c for c in cols04 if r[c]!=old[i][c]]
    if i in s2_idx: reasons[i].insert(0,r["reason"].split("| r0.5 S2 head B: ")[-1])      # the clause of the S2 row as edited by steps 3 and 4
    r["reason_r05"]="; ".join(reasons[i]); r["changed_vs_r04"]="yes" if r["reason_r05"] else "no"
    assert (r["changed_vs_r04"]=="yes")==bool(r["reason_r05"])
    assert (r["changed_vs_r04"]=="yes")==bool(changed) or i in s2_idx,("changed_vs_r04 does not match the cell changes",i+2)
    assert key(r)==key(old[i]),("key order",i+2)
    assert r["k_092"]==old[i]["k_092"],("k_092 changed",i+2)
    if r["predicted_outcome"]!=old[i]["predicted_outcome"]: assert i in s2_idx or i==40,("predicted_outcome changed outside the S2 rows",i+2)
    allowed=(S2_COLS if i in s2_idx else set())|declared[i]
    assert set(changed)<=allowed,("columns changed beyond the declared edits",i+2,set(changed)-allowed)
    assert bool(r["run_id"])==(r["basis_class"]=="reproduction"),("run_id and reproduction disagree",i+2)
    for c in ("note","slot","batch_declared"): assert "pending owner" not in r[c],("pending owner survives",i+2,c)
    if changed: n_changed+=1; [chg_cols.update([c]) for c in changed]
    out.append(r)
assert len(out)==164
src=Counter("carried" if r["source"]=="carried" else r["source"].split(" ")[0] for r in out)
bc=Counter(r["basis_class"] for r in out)
assert (src["carried"],src["changed"],src["new"])==(72,44,48),src
assert (bc["carried"],bc["prediction"],bc["reproduction"])==(72,82,10),bc
assert sum(1 for r in out if r["changed_vs_r04"]=="yes")==len({i for i in range(164) if reasons[i]})
cols05=cols04+["changed_vs_r04","reason_r05"]
tsv=OUT+"counted-predictions-0.9.2-r0.5.tsv"
with open(tsv,"w",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(cols05); w.writerows([[r[c] for c in cols05] for r in out])
# ---- diff summary ----
with open(OUT+"diff-summary-vs-r0.4.txt","w") as f:
    nyes=sum(1 for r in out if r["changed_vs_r04"]=="yes")
    f.write("Diff summary: counted-predictions-0.9.2-r0.5.tsv against the pinned r0.4/counted-predictions-0.9.2-r0.4.tsv (sha256 07c20c86...)\n")
    f.write("rows: r0.4 164, r0.5 %d (none added, removed or reordered; the 7 key columns match row by row); columns: the 22 of r0.4 plus changed_vs_r04 and reason_r05\n"%len(out))
    f.write("rows with changed_vs_r04 = yes: %d; no: %d; rows with a cell change: %d\n"%(nyes,164-nyes,n_changed))
    f.write("source (carried / changed / new): %d / %d / %d; basis_class (carried / prediction / reproduction): %d / %d / %d\n"%(src["carried"],src["changed"],src["new"],bc["carried"],bc["prediction"],bc["reproduction"]))
    f.write("cell changes per column: %s\n"%", ".join("%s %d"%(c,chg_cols[c]) for c in cols04 if chg_cols[c]))
    f.write("rows per step: S2 rows %d; "%len(s2)+", ".join("step %d: %d"%(s,len({e["tsv_line"] for e in edits if int(e["step"])==s})) for s in range(2,8))+"\n")
    f.write("k_092 identical in every row; predicted_outcome changed only in the 19 S2 rows; no 'pending owner' left in note, slot or batch_declared\n")
    f.write("inputs: r0.4 TSV 07c20c86..., r0.5-S2-rows.tsv ab0e6873..., edits-r05.tsv %s\n"%sha(EDITS))
    f.write("\nChanged rows (r0.4 line | set | design | option | columns changed):\n")
    for i,r in enumerate(out):
        ch=[c for c in cols04 if r[c]!=old[i][c]]
        if r["changed_vs_r04"]=="yes": f.write("  %d | %s | %s | %s | %s\n"%(i+2,r["set"],r["design"],r["option"],",".join(ch) or "(none)"))
# ---- SHA256SUMS.pin, once the snapshot of the ticket text exists ----
snap=HERE+"KIT-317-r0.5.md"
if os.path.exists(snap):
    files=[HERE+"make_pred.py",EDITS,R04,S2,tsv,OUT+"diff-summary-vs-r0.4.txt",snap]
    open(OUT+"SHA256SUMS.pin","w").write("".join("%s  %s\n"%(sha(p),os.path.relpath(p,OUT)) for p in files))
else: print("no snapshot KIT-317-r0.5.md yet: SHA256SUMS.pin not written")
print("rows",len(out),"source",dict(src),"basis_class",dict(bc),"changed rows",sum(1 for r in out if r["changed_vs_r04"]=="yes"))
print("tsv sha256",sha(tsv))
