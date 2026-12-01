#!/usr/bin/env python3
"""KIT-295 declared diff check (lifecycle read 3, point 3b and the fourth dispatch). NOT RUN yet: it is run
when the bound commit (the staging head after the KIT-285 and KIT-286 merges) is named in the declaration.

For each observed lifecycle (a route, with the package commit of its last valid request, taken from runs.tsv),
list the files changed between that commit and the bound commit (`git diff --name-only A..B`), map them to
routes by route-map.tsv (first matching pattern wins; a file matching no pattern is reported "unmapped" and counts
for every route), and write `diff-check-record.tsv`: per route, the lifecycle commit, the changed files that map
to it, and the verdict `carried_over` (no changed file) or `re_observe` (at least one).

Usage (stdlib only; read-only git):
  python3 -I diff-check.py <bound_commit> <repo_dir> <out.tsv>
The observed lifecycles and their commits are the table OBSERVED below; amend it from runs.tsv before running.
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

def load_map(path):
    rules = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rules.append((re.compile(row["pattern"]), [] if row["routes"] == "-" else row["routes"].split(",")))
    return rules

def routes_of(path, rules):
    for rx, routes in rules:
        if rx.search(path):
            return routes, True
    return None, False

def main(bound, repo, out):
    rules = load_map("route-map.tsv")
    rows = [("route", "lifecycle_commit", "bound_commit", "changed_files_mapped", "unmapped_files", "verdict")]
    for route, commit in sorted(OBSERVED.items()):
        names = subprocess.run(["git", "-C", repo, "diff", "--name-only", f"{commit}..{bound}"],
                               capture_output=True, text=True, check=True).stdout.split()
        mapped, unmapped = [], []
        for n in names:
            routes, hit = routes_of(n, rules)
            if not hit:
                unmapped.append(n)
            elif route in routes:
                mapped.append(n)
        verdict = "re_observe" if (mapped or unmapped) else "carried_over"
        rows.append((route, commit, bound, ";".join(mapped), ";".join(unmapped), verdict))
    with open(out, "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)

if __name__ == "__main__":
    main(*sys.argv[1:4])
