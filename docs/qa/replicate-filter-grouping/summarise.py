"""D13 summaries. Usage: summarise.py p15 <dir> | sim <dir with all sim outputs>"""
import sys, glob, os
import numpy as np, pandas as pd
mode, d = sys.argv[1], sys.argv[2]
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_rows", 200)
def ms(x):
    x = pd.Series(x).dropna(); return f"{x.mean():.4f} ({1.96*x.std(ddof=1)/np.sqrt(len(x)):.4f})"
def pairwise(a, b, key):
    m = a.merge(b, on=key, suffixes=("_r", "_g")); m = m[m.p_r.notna() & m.p_g.notna()]
    return dict(both=len(m), max_dlfc=(m.lfc_r-m.lfc_g).abs().max(), med_dlfc=(m.lfc_r-m.lfc_g).abs().median(), max_dadj=(m.adj_r-m.adj_g).abs().max(),
        gained_call_both=int(((m.adj_g < .05) & ~(m.adj_r < .05)).sum()), lost_call_both=int(((m.adj_r < .05) & ~(m.adj_g < .05)).sum()))
if mode == "p15":
    st = pd.read_csv(f"{d}/stages.tsv", sep="\t"); print(st.pivot_table(index="stage", columns=["min_groups", "column"], values=["peptides", "proteins"], sort=False).to_string())
    f = pd.read_csv(f"{d}/at-filter.tsv.gz", sep="\t")
    f["lost"] = ~f.after.astype(bool)
    print("\nproteins lost at the step, by number of conditions they were seen in\n", f.groupby(["min_groups", "column", "conditions"]).lost.agg(["size", "sum"]).to_string())
    print(f[f.lost].groupby(["min_groups", "column", "species"], dropna=False).size().to_string())
    a = pd.read_csv(f"{d}/da.tsv.gz", sep="\t"); a["tested"] = a.p.notna(); a["sig"] = a.adj < .05
    a["null"] = a.species.isin(["human", "ecoli"]); a["yeast"] = a.species == "yeast"
    t = a[a.tested]
    s = t.groupby(["min_groups", "column", "contrast"]).agg(tested=("p", "size"), sig=("sig", "sum"), null=("null", "sum"), null_called=("sig", lambda x: int((x & t.loc[x.index, "null"]).sum())),
        yeast=("yeast", "sum"), yeast_called=("sig", lambda x: int((x & t.loc[x.index, "yeast"]).sum())), yeast_median=("lfc", lambda x: x[t.loc[x.index, "yeast"]].median()), null_median=("lfc", lambda x: x[t.loc[x.index, "null"]].median()))
    s["null_share"] = s.null_called/s.null; print("\n", s.to_string()); print("\ntotals\n", s.groupby(level=[0, 1])[["tested", "sig", "null", "null_called", "yeast", "yeast_called"]].sum().to_string())
    for mg in (2, 1):
        for c, x in t[t.min_groups == mg].groupby("contrast"):
            r, g = x[x.column == "replicates"], x[x.column == "group"]; R, G = set(r.protein), set(g.protein)
            print(mg, c, "gained tested", len(G-R), "lost tested", len(R-G), "called among gained", int(g[g.protein.isin(G-R)].sig.sum()), pairwise(r, g, "protein"))
        x = t[t.min_groups == mg]; print(mg, "distinct proteins tested only with group:", len(set(x[x.column == "group"].protein)-set(x[x.column == "replicates"].protein)), "only with replicates:", len(set(x[x.column == "replicates"].protein)-set(x[x.column == "group"].protein)))
else:
    h = pd.concat([pd.read_csv(p, sep="\t") for p in sorted(glob.glob(f"{d}/**/analyses-*.tsv", recursive=True))]); print(h.groupby(["n", "min_groups", "column", "status"]).size().to_string())
    if (h.status != "ok").any(): print(h[h.status != "ok"][["n", "run", "column", "min_groups", "message"]].to_string())
    h["pep_removed"] = h.pep_in-h.pep_out; h["prot_removed"] = h.prot_in-h.prot_out
    print("\nmean (95% half-width) over data sets"); print(h.groupby(["n", "min_groups", "column"])[["pep_in", "pep_removed", "prot_in", "prot_removed", "prot_qc"]].agg(lambda x: f"{x.mean():.1f} ({1.96*x.std(ddof=1)/np.sqrt(len(x)):.1f})").to_string())
    f = pd.concat([pd.read_csv(p, sep="\t") for p in sorted(glob.glob(f"{d}/**/features-*.tsv.gz", recursive=True))])
    f["only1"] = f.only.notna(); f["null"] = (f.delta == 0) & ~f.only1; f["chg"] = f.delta != 0; f["t"] = f.p.notna(); f["sig"] = f.adj < .05; f["p05"] = f.p < .05
    def one(x):
        c = x[x.chg]; n = x[x.null & x.t]; k = x[x.sig & ~x.only1]; o = x[x.only1]
        return pd.Series(dict(tested=x.t.sum(), called=x.sig.sum(), power=(c.sig & (np.sign(c.lfc) == np.sign(c.delta))).mean(), fdp=k.null.mean() if len(k) else 0., null_p05=n.p05.mean(), changed_not_tested=(~c.t).sum(),
            one_cond_before=o.before.sum(), one_cond_lost_step=(o.before & ~o.after).sum(), one_cond_qc=o.qc.sum(), one_cond_tested=o.t.sum(), only1obs_before=((x.observed_groups == 1) & x.before).sum(), only1obs_lost=((x.observed_groups == 1) & x.before & ~x.after).sum()))
    r = f.groupby(["n", "min_groups", "column", "run"]).apply(one); print(r.groupby(level=[0, 1, 2]).agg(ms).T.to_string())
    print("\npaired difference, group minus replicates"); w = r.unstack("column")
    for m in ["tested", "called", "power", "fdp", "null_p05"]: print(m, (w[m]["group"]-w[m]["replicates"]).groupby(level=[0, 1]).agg(ms).to_dict())
    for (n, mg), x in f.groupby(["n", "min_groups"]):
        k = ["run", "protein"]; R, G = x[x.column == "replicates"], x[x.column == "group"]
        m = R.merge(G, on=k, suffixes=("_r", "_g")); new = m[m.t_g & ~m.t_r]; gone = m[m.t_r & ~m.t_g]; nn = new[new.null_g]
        se = np.sqrt(.05*.95/max(len(nn), 1))
        print(n, mg, "tested only with group:", len(new), "changed", int(new.chg_g.sum()), "called", int(new.sig_g.sum()), "| unchanged", len(nn), "p<0.05 share", nn.p05_g.mean() if len(nn) else None, "se at 0.05", round(se, 4), "called", int(nn.sig_g.sum()), "| only with replicates:", len(gone), pairwise(R[k+["lfc", "p", "adj"]], G[k+["lfc", "p", "adj"]], k))
