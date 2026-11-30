#!/usr/bin/env bash
# KIT-237 r1.8: cuts the journey's checked tables out of the Windows job's log of a stage-journey run (the stage uploads
# nothing; its "Journey log" step prints each table between "@@@journey-table <name> <bytes> <sha256>" and
# "@@@journey-end <name>"). Usage: fetch-journey-log.sh <run id> <an existing, empty output folder>
# Writes one file per table, and log-index.tsv (name, bytes and sha256 as printed by the job, from the bytes on the
# runner: the cut-out file's own hash can differ in line endings and is not compared). Needs `gh` signed in.
set -euo pipefail
run="${1:?run id}"
out="${2:?output folder}"
[[ "$run" =~ ^[0-9]+$ ]] || { echo "the run id must be digits" >&2; exit 1; }
[ -d "$out" ] && [ -z "$(ls -A "$out")" ] || { echo "the output folder must exist and be empty" >&2; exit 1; }
job="$(gh run view "$run" --json jobs --jq '[.jobs[] | select(.name | startswith("Windows"))][0].databaseId')"
[[ "$job" =~ ^[0-9]+$ ]] || { echo "no Windows job in run $run" >&2; exit 1; }
gh api "repos/{owner}/{repo}/actions/jobs/$job/logs" \
  | tr -d '\r' \
  | sed -E 's/^\xEF\xBB\xBF//; s/^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9:.]+Z //' \
  | awk -v out="$out" '
      BEGIN { print "name\tbytes\tsha256_printed" > (out "/log-index.tsv") }
      /^@@@journey-table / {
        name = $2
        if (name !~ /^[A-Za-z0-9._-]+$/) { print "refused name: " name > "/dev/stderr"; skip = 1; next }
        print name "\t" $3 "\t" $4 >> (out "/log-index.tsv")
        file = out "/" name; printf "" > file; open = 1; skip = 0; next
      }
      /^@@@journey-end / { if (open) close(file); open = 0; next }
      /^@@@journey-skipped / { print > "/dev/stderr"; next }
      open && !skip { print >> file }
    '
ls -l "$out"
