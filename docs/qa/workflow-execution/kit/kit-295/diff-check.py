#!/usr/bin/env python3
"""KIT-295 declared diff check (lifecycle read 3 point 3b; made safe in read 4). NOT RUN yet: it is run when the
bound commit (the staging head after the KIT-285 and KIT-286 merges) is named in the declaration.

Rule (the safe direction, a one-time check): EVERY changed file reaches EVERY observed route, with two exceptions:
  - a file matching a `no_route` pattern of diff-check-rules.tsv (tests, documentation, workflow files);
  - a (file, route) pair recorded in unused-record.tsv: the changed file was read, by a named reader on a date,
    and found unused by that route, with the reason. File names never narrow a change (a shared file with an
    omic-specific name, such as func_lipid_da_model.R, utils_workflow_dia_state.R or func_lipid_norm_support_helpers.R,
    is used by other routes; lifecycle read 4).
A route with at least one reaching file is `re_observe`; with none, `carried_over`; a route that uses RUV-III-C is `re_observe` for its RUV-corrected outputs whatever the files (KIT-301, below).

For each observed lifecycle (route, package commit of its last valid request, from runs.tsv) the files changed
between that commit and the bound commit come from `git diff --name-only A..B`.

Usage (stdlib only; read-only git), from this folder:
  python3 -I diff-check.py <bound_commit> <repo_dir> <out.tsv>
"""
import csv, re, subprocess, sys

# route -> package commit of the request that observed it validly (from runs.tsv; to be confirmed at run time)
OBSERVED = {
    "prot_lfq": "2812711f337304e336e0bdea4dc79b72d5abd7e9",          # C-prot-core, with L-prot, L-prot-2
    "prot_lfq_fragpipe": "41d7fbff1b86fbe577508975614838b81d760956",  # C-ion
    "prot_tmt": "2812711f337304e336e0bdea4dc79b72d5abd7e9",           # C-tmt
    "trx_screen": "2812711f337304e336e0bdea4dc79b72d5abd7e9",         # C-trx-core
    "metab_lc": "cad6461f0e2781b67428eb655a364dc35aee05be",           # L-metab-4 (owner's send pending)
    # prot_dia, prot_dia_limpa: new items on the bound commit (Q-prot-001); lipid_canonical: owner's send pending
}

# Bound commit (VAL-486, 489, 491, 492, 493): the staging head after KIT-285, KIT-286, KIT-301 (C7), KIT-303 (legacy test fix and a
# refusal for formulas with terms outside RUV's replicate sets) and KIT-304 (the proteomics default becomes factors in the model).
# KIT-301 (C7, the RUV-III-C missing-value remedy, VAL-484; the owner's VAL-486 of 2026-12-02: it lands before the
# counted runs): its four RUV-III-C call sites count as changed for every route that uses RUV-III-C: proteomics (all
# routes, peptide level included), metabolomics and lipidomics. Transcriptomics is unaffected. Lifecycle evidence from
# before KIT-301 on these routes does not carry over for the RUV-corrected outputs, whatever the file list says.
KIT301_ROUTES = {"prot_dia", "prot_dia_limpa", "prot_lfq", "prot_lfq_fragpipe", "prot_tmt", "metab_lc", "lipid_canonical"}

def tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def main(bound, repo, out):
    no_route = [re.compile(r["pattern"]) for r in tsv("diff-check-rules.tsv") if r["effect"] == "no_route"]
    unused = {(r["file"], r["route"]) for r in tsv("unused-record.tsv")}
    rows = [("route", "lifecycle_commit", "bound_commit", "files_reaching_the_route", "files_recorded_unused", "files_no_route", "verdict", "kit301_note")]
    for route, commit in sorted(OBSERVED.items()):
        names = subprocess.run(["git", "-C", repo, "diff", "--name-only", f"{commit}..{bound}"],
                               capture_output=True, text=True, check=True).stdout.split()
        reach, skipped, none = [], [], []
        for n in names:
            if any(rx.search(n) for rx in no_route):
                none.append(n)
            elif (n, route) in unused:
                skipped.append(n)
            else:
                reach.append(n)
        rows.append((route, commit, bound, ";".join(reach), ";".join(skipped), ";".join(none),
                     "re_observe" if (reach or route in KIT301_ROUTES) else "carried_over",
                     "ruv_corrected_outputs_not_carried_over (KIT-301)" if route in KIT301_ROUTES else ""))
    with open(out, "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)

if __name__ == "__main__":
    main(*sys.argv[1:4])
