#!/usr/bin/env bash
# KIT-347 (VAL-875, V2): bash stage-upload.sh <result dir> <marker file> <upload dir>
# The upload holds the result folder only when withhold.sh has run to the end (it writes the marker last, also when it found a secret and deleted the files).
# Without the marker nothing of the result folder is uploaded except a fixed list of files that hold no result: driver-exit.txt, runner.txt, units.tsv.
RES="${1:?result dir}"; MARK="${2:?marker}"; UP="${3:?upload dir}"
rm -rf "$UP"; mkdir -p "$UP"
if [ -f "$MARK" ]; then
  cp -a "$RES"/. "$UP"/ 2>/dev/null || true
else
  for f in driver-exit.txt runner.txt units.tsv; do [ -f "$RES/$f" ] && cp "$RES/$f" "$UP/$f"; done
  echo "the filter did not complete: only a fixed list of files is uploaded (no result)" > "$UP/UPLOAD-WITHHELD.txt"
fi
exit 0
