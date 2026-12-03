# KIT-295: the counted-run preparation, generated from the redo's measured facts (counts and seconds only; no call counts).
# Writes: counted-plan.tsv (one row per script of a request), spend-restated-redo.tsv (one row per request), counted-predictions.tsv
# (one row per set and option), counted-requests/*.json (K295_SCORER=score; NOT pushed to run-tests until the freeze and the coordinator's word).
# Usage: python3 make-counted-requests.py <package_commit>
import csv, json, os, sys, collections
here = os.path.dirname(os.path.abspath(__file__))
PKG = sys.argv[1] if len(sys.argv) > 1 else "<FREEZE-COMMIT>"
MODE = sys.argv[2] if len(sys.argv) > 2 else "score"          # "score" (the counted requests) or "schema-check" (the full dress rehearsal: da-counts stay sealed)
PREFIX = {"score": "k295-counted", "sealed-score": "k295-sealed", "schema-check": "k295-reh"}[MODE]      # request names are lower case only (the dispatcher rejects others)
OUTDIR = {"score": "counted-requests", "sealed-score": "sealed-requests", "schema-check": "rehearsal-requests"}[MODE]
facts = list(csv.DictReader(open(os.path.join(here, "redo-cell-facts.tsv")), delimiter="\t"))
jour = {r["lifecycle"]: r for r in csv.DictReader(open(os.path.join(here, "redo-journey.tsv")), delimiter="\t")}
REF_N = {"cox": 6, "ion": 20, "tmt": 50, "tmttech": 150, "dia": 16, "limpa": 16, "trx": 8, "lipid": 12, "metab": 168}
FULL = "legacy_automatic,legacy_manual,groups_all_features,first_pass_nulls,supplied_controls,none"
NOSUP = "legacy_automatic,legacy_manual,groups_all_features,first_pass_nulls,none"
LIMPA = "legacy_covariates,legacy_correction,groups_all_features,first_pass_nulls,supplied_controls,none"
# set rows: request, ticket, family, route, set, ref lifecycle, extra, units token, opts, n2, designb, n units, samples per unit, design-A cells, N2 cells, design-B cells, prepare minutes
rows = [
 ("R1a-dia", "KIT-296", "proteomics", "160", "prot_dia", "p15 DIA", "dia", "datasets=p15", "p15-full", FULL, "", "", 1, 16, 6, 0, 0, 12),
 ("R1b-limpa", "KIT-296", "proteomics", "160", "prot_dia_limpa", "p15 DIA with limpa", "limpa", "datasets=p15", "p15-full", LIMPA, "", "", 1, 16, 6, 0, 0, 12),
 ("R2-lfq-tmt", "KIT-296", "proteomics", "161", "prot_lfq", "cox", "cox", "datasets=cox", "cox-full", FULL, "", "", 1, 6, 6, 0, 0, 6),
 ("R2-lfq-tmt", "KIT-296", "proteomics", "161", "prot_lfq_fragpipe", "ion1", "ion", "datasets=ion1", "ion1-full", FULL, "", "", 1, 20, 6, 0, 0, 6),
 ("R2-lfq-tmt", "KIT-296", "proteomics", "162", "prot_tmt", "tmt", "tmt", "datasets=tmt", "R0-full", FULL, "", "", 1, 50, 6, 0, 0, 8),
 ("R3-tmt-tech", "KIT-296", "proteomics", "162", "prot_tmt", "tmt_tech", "tmttech", "datasets=tmt_tech", "tmt_tech-full", "technical_replicates,none", "", "", 1, 150, 2, 0, 0, 8),
 ("R4a-trx-quartet-bal-pairs", "KIT-297", "transcriptomics", "163", "trx_screen", "Quartet RNA (qbal, qpair x12)", "trx", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^(qbal|qpair-)", NOSUP, "", "", 13, 6, 5, 0, 0, 8),
 ("R4b-trx-quartet-batch", "KIT-297", "transcriptomics", "163", "trx_screen", "Quartet RNA (qbatch x21)", "trx", "datasets=quartet_bal,quartet_pairs,quartet_batch", "re:^qbatch-", NOSUP, "", "", 21, 6, 5, 0, 0, 8),
 ("R5a-trx-airway-seqc", "KIT-297", "transcriptomics", "168", "trx_screen", "airway", "trx", "-", "airway-full", NOSUP, "", "", 1, 8, 5, 0, 0, 2),
 ("R5a-trx-airway-seqc", "KIT-297", "transcriptomics", "163", "trx_screen", "SEQC (6 sites)", "trx", "datasets=seqc", "re:^seqc", FULL, "", "", 6, 16, 6, 0, 0, 8),
 ("R5b-trx-schurch", "KIT-297", "transcriptomics", "163", "trx_screen", "Schurch (full + 10 draws)", "trx", "datasets=schurch_full,schurch_n6", "re:^schurch", NOSUP, "", "", 11, 12, 5, 0, 0, 8),
 ("R6a-metab-a15-c0", "KIT-298", "metabolomics", "166", "metab_lc", "T-L4 A15 and C0 (designs A and B)", "metab", "sets=A15,C,H;c_levels=0,2;c_n=10", "re:^(A15|C0_)", FULL, "", "technical_replicates,none", 11, 60, 6, 0, 2, 4),
 ("R6c-metab-c2", "KIT-298", "metabolomics", "166", "metab_lc", "T-L4 C2 (designs A and B)", "metab", "sets=A15,C,H;c_levels=0,2;c_n=10", "re:^C2_", FULL, "", "technical_replicates,none", 10, 60, 6, 0, 2, 4),
 ("R6b-metab-h", "KIT-298", "metabolomics", "166", "metab_lc", "T-L4 H (20 half-units, design A)", "metab", "sets=A15,C,H;c_levels=0,2;c_n=10", "re:^H[0-9]+[ab]$", FULL, "", "", 20, 84, 6, 0, 0, 4),
 ("R7-lipid-s01", "KIT-299", "lipidomics", "165", "lipid_canonical", "ST002402 lipid_s0 and lipid_s1 (20 units, N1 and N2)", "lipid", "datasets=lipid_s0,lipid_s1", "re:^lipid_s[01]-", FULL, NOSUP, "", 20, 12, 6, 6, 0, 5),
 ("R8-lipid-s23", "KIT-299", "lipidomics", "165", "lipid_canonical", "ST002402 lipid_s2 and lipid_s3 (20 units, N1 and N2)", "lipid", "datasets=lipid_s2,lipid_s3", "re:^lipid_s[23]-", FULL, NOSUP, "", 20, 12, 6, 6, 0, 5),
 ("R9-lipid-full", "KIT-299", "lipidomics", "165", "lipid_canonical", "ST002402 lipid_full (5 splits, N1 and N2)", "lipid", "datasets=lipid_full", "re:^lipid_full-", FULL, NOSUP, "", 5, 64, 6, 6, 0, 5),
]
def cells_seconds(life, design, variant, supplied=False, induced=("",)):
    s = 0.0
    for r in facts:
        if r["lifecycle"] == life and r["induced"] in induced and r["variant"] == variant and r["design"] == design and r["outcome"] in ("completed", "refused") and (r["option"] == "supplied_controls") == supplied:
            try: s += float(r["seconds"])
            except: pass
    return s
def parallel_gain(life):
    """wave 1's parallel gain in the redo: the sum of its cells' seconds over its wall clock (4 chunks)."""
    s1 = sum(float(r["seconds"]) for r in facts if r["lifecycle"] == life and r["induced"] in ("", "failure") and r["option"] != "supplied_controls" and r["seconds"])
    return s1 / float(jour[life]["wave1_wall_seconds"])
MEAS = {"R1a-dia": ([3832], 33), "R1b-limpa": ([4244], 60), "R2-lfq-tmt": ([1132, 1648, 1271], 109), "R3-tmt-tech": ([1270], 60),
        "R4a-trx-quartet-bal-pairs": ([5291], 1563), "R4b-trx-quartet-batch": ([5638], 1203), "R5a-trx-airway-seqc": ([218, 2183], 732),
        "R5b-trx-schurch": ([1345], 364), "R6a-metab-a15-c0": ([4379], 97), "R6b-metab-h": ([6546], 144), "R6c-metab-c2": ([2262], 50),
        "R7-lipid-s01": ([9123], 118), "R8-lipid-s23": ([11156], 143), "R9-lipid-full": ([2216], 104)}   # D4-05: seconds of the sealed rehearsal (scripts.tsv)
import math
SCORE_MIN = {k: v[1] / 60.0 for k, v in MEAS.items()}
SETUP, SCORE = 14.0, 2.0     # runner set-up (observed 12 to 15 minutes) and score-job
plan = []; req = collections.OrderedDict()
for (rq, kit, fam, tk, route, label, life, extra, units, opts, n2, dB, nu, ns, cA, cN2, cB, prep) in rows:
    s1a = cells_seconds(life, "A", "N1"); s2a = cells_seconds(life, "A", "N1", supplied=True); s1b = cells_seconds(life, "B", "N1")
    g = parallel_gain(life); ref = REF_N[life]
    sec1 = ns * s1a / ref * (2 if cN2 else 1) + (ns * s1b / ref if cB else 0)       # wave 1 cells (CPU seconds of all cells; the options of a variant and the designs)
    sec2 = ns * s2a / ref                                                          # wave 2: the supplied cells, in parallel (one wall clock of the largest)
    f = float(jour[life]["f"])
    minutes = nu * (sec1 / g + sec2) / 60.0 + prep
    # measured in the sealed-score rehearsal (counted-script seconds per script, in the order of the request's rows; the slowest run where a request ran more than once)
    k_idx = sum(1 for y in plan if y["request"] == rq)
    if rq in MEAS: minutes = MEAS[rq][0][k_idx] / 60.0
    sec_unit = sec1 + sec2
    only = f"counted;units={units};opts={opts}" + (f";n2={n2}" if n2 else "") + (f";designb={dB}" if dB else "")
    plan.append(dict(request=rq, ticket=kit, family=fam, kit=tk, route=route, set=label, units=units, n_units=nu, samples_per_unit=ns, reference_lifecycle=life,
                     f_measured=round(f, 2), parallel_gain=round(g, 2), unit_cell_seconds=round(sec_unit, 1), planned_script_minutes=round(minutes, 1), only=only, extra=extra))
    req.setdefault(rq, []).append(plan[-1])
os.makedirs(os.path.join(here, OUTDIR), exist_ok=True)
with open(os.path.join(here, "counted-plan.tsv"), "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(plan[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(plan)
tot = 0.0
with open(os.path.join(here, "spend-restated-redo.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["request", "scripts", "planned_job_minutes", "core_hours", "split_needed", "basis"])
    for rq, items in req.items():
        m = sum(x["planned_script_minutes"] for x in items) + SETUP + SCORE
        ch = m * 4 / 60; tot += ch
        w.writerow([rq, len(items), round(m, 1), round(ch, 2), "yes" if m > 260 else "no", "redo-measured f and cell seconds per sample (proportional to samples, unmeasured for the other sizes); set-up 14 min; score-job 2 min"])
        rqn = rq.lower()
        d = {"requested_by": (f"KIT-295 COUNTED {rq} on the frozen binding (score mode); NOT PUSHED until the freeze and the coordinator's word" if MODE == "score" else f"KIT-295 SEALED-SCORE REHEARSAL of counted {rq} (every measure computed in a private folder, counts only exported; ceiling 110 core-h for the eleven; VAL-537)" if MODE == "sealed-score" else f"KIT-295 FULL DRESS REHEARSAL of counted {rq} (schema-check mode: da-counts sealed; ceiling 95 core-h for the nine; VAL-537)"), "label": f"{PREFIX}-{rqn}",
             "package_commit": PKG, "base_commit": "none", "tools_ref": "", "tests": [], "shards": 1, "file_timeout_minutes": 45, "file_timeouts": {}, "extra_packages": ["sva", "lme4", "qvalue"],
             "env": {}, "check": False, "scripts": [], "fetch_refs": [], "blas": "reference", "os": "ubuntu-22.04"}
        env = {"OMP_NUM_THREADS": "1", "K295_SCORER": MODE}
        for i, x in enumerate(items):
            d["scripts"].append({"path": "docs/qa/workflow-execution/kit/kit-295/counted.R", "args": [x["family"], x["kit"], x["route"], "-", x["extra"], f"{PREFIX}-{rqn}-{i + 1}", x["only"]],
                                 "env": env, "out": f"{PREFIX}-{rqn}-{i + 1}", "out_pattern": "\\.(tsv|gz|json|txt|md|log)$", "timeout_minutes": min(280, math.ceil(x["planned_script_minutes"] * 1.5) + 10)})   # P2-14: 40 percent over the redo-measured minutes (the declared margin is at least 25 percent); real limits 280 per script, 360 per job
        SCORE_T = min(90, max(30, math.ceil(SCORE_MIN.get(rq, 30) * 3) + 10))   # D4-05: three times the measured score minutes plus 10, at least 30, at most 90
        d["scripts"].append({"path": "docs/qa/workflow-execution/kit/kit-295/score-job.R", "args": [f"{PREFIX}-{rqn}-score"], "env": env, "out": f"{PREFIX}-{rqn}-score", "out_pattern": "\\.(tsv|gz|json|txt|md|log)$", "timeout_minutes": SCORE_T})
        job_sum = sum(x["timeout_minutes"] for x in d["scripts"]) + 15
        assert job_sum <= 345, f"{rq}: script + score + set-up = {job_sum} minutes exceeds 345 (split the request)"   # D4-05: GitHub's job limit is 360
        json.dump(d, open(os.path.join(here, OUTDIR, f"{PREFIX}-{rqn}.json"), "w"), indent=2)
    w.writerow(["TOTAL", "", "", round(tot, 2), "", "no ceiling (VAL-471 (2))"])
print("requests", len(req), "planned core-h", round(tot, 1))

# counted-run predictions (D-06): per set and option, from the redo's lifecycle facts (outcome class, k, refusals); never from call counts.
pred = []
def fact(life, option, variant="N1", design="A"):
    for r in facts:
        if r["lifecycle"] == life and r["option"] == option and r["induced"] == "" and r["variant"] == variant and r["design"] == design:
            return r
    return None
for x in plan:
    life = x["reference_lifecycle"]
    opts = x["only"].split("opts=")[1].split(";")[0].split(",")
    variants = [("N1", "A")] + ([("N2", "A")] if "n2=" in x["only"] else []) + ([("N1", "B")] if "designb=" in x["only"] else [])
    for variant, design in variants:
        optlist = opts if (variant, design) == ("N1", "A") else (x["only"].split("n2=")[1].split(";")[0].split(",") if variant == "N2" else x["only"].split("designb=")[1].split(";")[0].split(","))
        if variant == "N2": optlist = optlist + ["supplied_controls"]
        for o in optlist:
            f = fact(life, o, variant, design) or fact(life, o)
            if f:
                outc, kk, why = f["outcome"], f["k"], f"redo cell of the {life} lifecycle"
                if f["outcome"] == "refused": why += f" (refused at {f['refusal_step']} with {f['refusal_class']})"
            else:
                outc, kk, why = "completed", "NA", f"no redo cell for this option; as the route"
            scaled = x["samples_per_unit"] != {"dia": 16, "limpa": 16, "cox": 6, "ion": 20, "tmt": 50, "tmttech": 150, "trx": 8, "lipid": 12, "metab": 168}[life]
            note = "outcome class predicted; k is the set's own (the redo's k is for the lifecycle unit); a refusal at a small unit (k above the limit) is possible and is read, not predicted" if scaled or x["n_units"] > 1 else ("the redo's unit is the lifecycle set `lc` (the same size, other mixes): k is the set's own" if life in ("dia", "limpa") else "same unit family as the redo cell")
            if o == "supplied_controls" and "^seqc" in x["units"]:   # D4-06: the declared gate (at least 20 ratio-1 ids after the expression filter); the rehearsal's coverage counts were 16 to 18 at every site
                outc, why = "not applicable (gate: fewer than 20 ratio-1 ERCC after the expression filter)", "KIT-297 3.3 gate; sealed rehearsal ratio-1 counts 16, 16, 17, 18, 18, 18 per site (coverage counts, not results)"
            pred.append([x["ticket"], x["set"], x["units"], x["route"], variant, design, o, outc, kk, why, note])
with open(os.path.join(here, "counted-predictions.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["ticket", "set", "units", "route", "variant", "design", "option", "predicted_outcome", "redo_k", "basis", "note"]); w.writerows(pred)
print("predictions", len(pred))
