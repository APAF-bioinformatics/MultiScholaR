#!/usr/bin/env bash
# KIT-237 r1.8: cuts the journey's checked tables out of the Windows job's log of a stage-journey run (the stage uploads
# nothing; its "Journey log" step prints each table between "@@@journey-table <name> <bytes> <sha256>" and
# "@@@journey-end <name>"). Usage: fetch-journey-log.sh <run id> <an existing, empty output folder>
# Writes one file per table, log-index.tsv (name, bytes and sha256 as printed by the job, from the bytes on the runner)
# and log-index-checked.tsv. Each cut-out table is compared with the printed SHA-256 in both line-ending forms, as cut
# (LF) and with CRLF restored; the form that matches is recorded (match_lf or match_crlf) and the printed byte count must
# equal that form's size. A table whose printed hash is "-" (the MSR- line blocks, which are filtered lines of the
# application logs, not files on the runner) is recorded not_compared. Exit 1 if the log cannot be read, holds no table,
# the folder is not empty, or any hashed table matches in neither form. No table content is edited. Needs `gh` signed in.
set -euo pipefail
run="${1:?run id}"
out="${2:?output folder}"
[[ "$run" =~ ^[0-9]+$ ]] || { echo "the run id must be digits" >&2; exit 1; }
[ -d "$out" ] && [ -z "$(ls -A "$out")" ] || { echo "the output folder must exist and be empty" >&2; exit 1; }
job="$(gh run view "$run" --json jobs --jq '[.jobs[] | select(.name | startswith("Windows"))][0].databaseId')"
[[ "$job" =~ ^[0-9]+$ ]] || { echo "no Windows job in run $run" >&2; exit 1; }
# The runner's echo of each step carries colour codes, which gh api refuses without the flag; the tables hold none, and
# nothing is stripped from them.
gh api --allow-escape-sequences "repos/{owner}/{repo}/actions/jobs/$job/logs" \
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
n="$(tail -n +2 "$out/log-index.tsv" | wc -l)"
[ "$n" -gt 0 ] || { echo "the log holds no journey table" >&2; exit 1; }
status=0
{
  printf 'name\tbytes\tsha256_printed\tmatch\n'
  tail -n +2 "$out/log-index.tsv" | while IFS=$'\t' read -r name bytes printed; do
    if [[ "$printed" =~ ^[0-9a-f]{64}$ ]]; then
      lf_hash="$(sha256sum < "$out/$name" | cut -d' ' -f1)"; lf_size="$(wc -c < "$out/$name" | tr -d ' ')"
      crlf_hash="$(sed 's/$/\r/' "$out/$name" | sha256sum | cut -d' ' -f1)"; crlf_size="$(sed 's/$/\r/' "$out/$name" | wc -c | tr -d ' ')"
      if [ "$lf_hash" = "$printed" ] && [ "$lf_size" = "$bytes" ]; then m=match_lf
      elif [ "$crlf_hash" = "$printed" ] && [ "$crlf_size" = "$bytes" ]; then m=match_crlf
      else m=differs; fi
    else
      m=not_compared
    fi
    printf '%s\t%s\t%s\t%s\n' "$name" "$bytes" "$printed" "$m"
  done
} > "$out/log-index-checked.tsv"
cut -f4 "$out/log-index-checked.tsv" | tail -n +2 | sort | uniq -c
if cut -f4 "$out/log-index-checked.tsv" | grep -qx differs; then
  echo "a hashed table matches in neither line-ending form:" >&2
  awk -F'\t' '$4 == "differs" { print "  " $1 }' "$out/log-index-checked.tsv" >&2
  status=1
fi
exit "$status"
