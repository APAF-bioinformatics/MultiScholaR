"""D13: p15 counts under the paper's truth rule (Figure 4). Usage: summarise_paper.py <p15 out dir> <truth.tsv.gz> <fig4-counts.tsv>"""
import sys, pandas as pd
a = pd.read_csv(f"{sys.argv[1]}/da.tsv.gz", sep="\t"); t = pd.read_csv(sys.argv[2], sep="\t").set_index("accession")
f = pd.read_csv(sys.argv[3], sep="\t"); f = f[f.set == "p15_dia"].set_index("contrast")
a = a[a.p.notna()].copy(); st, sp = t.status.to_dict(), t.species.to_dict()
def truth(p): # a protein of several accessions is scored when each is in one group only and all are scored for one species
    x = [q[:q.rindex("-")] if "-" in q and q.rsplit("-", 1)[1].isdigit() else q for q in p.split(";")]; s = {st.get(q, "unmapped") for q in x}
    if s != {"scored"}: return ("ambiguous" if "ambiguous" in s else "unmapped", None)
    c = {sp[q] for q in x}; return ("scored", c.pop()) if len(c) == 1 else ("ambiguous", None)
v = {p: truth(p) for p in a.protein.unique()}
a["status"] = a.protein.map(lambda p: v[p][0]); a["cls"] = a.protein.map(lambda p: v[p][1])
a["ct"] = a.contrast.str.replace("groupH1E_", ""); a["sig"] = a.adj < .05; a["null"] = a.cls.isin(["human", "ecoli"]); a["chg"] = a.cls == "yeast"
rows = []
for (mg, c, ct), x in a.groupby(["min_groups", "column", "ct"]):
    rows.append(dict(min_groups=mg, column=c, contrast=ct, tested=len(x), sig=x.sig.sum(), null=x.null.sum(), null_called=(x.null & x.sig).sum(), changed=x.chg.sum(),
        changed_called=(x.chg & x.sig).sum(), yeast_median=round(x[x.chg].lfc.median(), 4)))
r = pd.DataFrame(rows); r["null_pct"] = (100*r.null_called/r.null).round(2); print(r.to_string(index=False))
print(r.groupby(["min_groups", "column"])[["tested", "sig", "null", "null_called", "changed", "changed_called"]].sum().to_string())
m = r[(r.min_groups == 2) & (r.column == "replicates")].set_index("contrast")
print("equal to the paper's stored counts:", all((m[x].reindex(f.index) == f[y]).all() for x, y in [("tested", "n_tested"), ("null", "n_null"), ("null_called", "n_null_called"), ("changed", "n_changed"), ("changed_called", "n_changed_called")]))
w = a.pivot_table(index=["min_groups", "ct", "protein"], columns="column", values="adj").reset_index().merge(a[["protein", "status", "cls"]].drop_duplicates(), on="protein")
w = w[(w.group < .05) != (w.replicates < .05)]; print(w.to_string(index=False))
