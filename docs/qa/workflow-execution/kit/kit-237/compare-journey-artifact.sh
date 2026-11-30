#!/usr/bin/env bash
# KIT-237 / KIT-284: downloads the stage journey's artifact `journey-windows` of a run (30 days; screenshots, step JSON,
# tables and logs the journey check kept; nothing built with the read token is in it) and compares it with the index.tsv
# inside it: every file the index lists must be present with the listed bytes and SHA-256, and no file may be present that
# the index does not list (index.tsv itself excepted: it cannot hold its own hash). Prints the number of files, which is the K
# of the job log's "KIT284 check ok: K files" (index.tsv's data rows plus 1). No secret is read or written.
# Usage: compare-journey-artifact.sh <run id> <an existing, empty folder>      Needs `gh` signed in.
set -euo pipefail
run="${1:?run id}"
out="${2:?output folder}"
[[ "$run" =~ ^[0-9]+$ ]] || { echo "the run id must be digits" >&2; exit 1; }
[ -d "$out" ] && [ -z "$(ls -A "$out")" ] || { echo "the output folder must exist and be empty" >&2; exit 1; }
gh run download "$run" --name journey-windows --dir "$out"
[ -f "$out/index.tsv" ] || { echo "no index.tsv in the artifact" >&2; exit 1; }
status=0
listed="$(mktemp)"; present="$(mktemp)"
tail -n +2 "$out/index.tsv" | tr -d '\r' | while IFS=$'\t' read -r path bytes sha; do
  if [ ! -f "$out/$path" ]; then echo "missing: $path" >&2; echo bad; continue; fi
  got="$(sha256sum < "$out/$path" | cut -d' ' -f1)"; size="$(wc -c < "$out/$path" | tr -d ' ')"
  if [ "$got" != "$sha" ] || [ "$size" != "$bytes" ]; then echo "differs: $path" >&2; echo bad; fi
done > "$listed"
if grep -q bad "$listed"; then status=1; fi
tail -n +2 "$out/index.tsv" | tr -d '\r' | cut -f1 | sort > "$listed"
( cd "$out" && find . -type f ! -name index.tsv | sed 's|^\./||' | sort ) > "$present"
extra="$(comm -13 "$listed" "$present")"
if [ -n "$extra" ]; then echo "in the artifact but not in index.tsv:" >&2; echo "$extra" >&2; status=1; fi
echo "files in the artifact: $(find "$out" -type f | wc -l) (index.tsv data rows + 1 = $(( $(tail -n +2 "$out/index.tsv" | wc -l) + 1 )))"
if [ "$status" = 0 ]; then echo "every listed file present with its bytes and SHA-256; no other file"; fi
exit "$status"
