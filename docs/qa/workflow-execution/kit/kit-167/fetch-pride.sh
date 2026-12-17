#!/bin/bash
# KIT-167 V4 retrieval (owner decision VAL-1136, addendum evidence/v4-retrieval-addendum.md, VAL-1140).
# The 8 PRIDE files V4 needs, each fetched ONCE, strictly serial, one connection at a time:
#   ResultsB36|KPC2|BPH2900|HKU419.xlsx and txt/proteinGroups.txt of the four *_MQtxt.zip (byte ranges).
# Route order per file, the next route only after the current one failed at its back-off limit:
#   (i) ftp://ftp.pride.ebi.ac.uk   (ii) https://ftp.pride.ebi.ac.uk   (iii) Aspera: NOT in this script (no pinned,
#   verified ascp download is wired in; the file is then recorded as not retrieved and V4 falls back to option (a)).
# Spacing KIT167_GAP (300 s) between requests; a failed request waits KIT167_BACKOFFS (600 1200 2400 4800 s) before the
# next attempt (so 5 attempts per route); wall-clock ceiling KIT167_CEIL (10800 s). Output: <out>/copy/<name> and
# <out>/fetch-record.tsv (file, route, refusals, bytes, sha256, seconds). Usage: bash fetch-pride.sh <out dir> [selftest]
set -uo pipefail
out="${1:-k167-pride}"; mkdir -p "$out/copy" "$out/work"
GAP="${KIT167_GAP:-300}"; BACKOFFS="${KIT167_BACKOFFS:-600 1200 2400 4800}"; CEIL="${KIT167_CEIL:-10800}"
ROUTES="${KIT167_ROUTES:-ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07 https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07}"
START=$(date +%s); last=0; REFUSALS=0; CEILING_HIT=0
declare -A dia=([B36]=PXD016840 [KPC2]=PXD016672 [BPH2900]=PXD016504 [HKU419]=PXD016913)
declare -A dda=([B36]=PXD020545/Ecoli_B36_MQtxt.zip [KPC2]=PXD020839/Kpneumoniae_KPC2_MQtxt.zip
  [BPH2900]=PXD020791/Saureus_BPH2900_MQtxt.zip [HKU419]=PXD020863/Spyogenes_HKU419_MQtxt.zip)
# one request: rq <curl args ... url>. 0 ok; 1 refused at the back-off limit; 2 not found (next route at once); 3 ceiling
rq() {
  local w gap rc
  for w in $BACKOFFS ""; do
    gap=$(( last + GAP - $(date +%s) )); [ "$gap" -gt 0 ] && sleep "$gap"
    last=$(date +%s)
    curl -sS --max-time 900 "$@" 2> "$out/work/curl.err"; rc=$?
    [ "$rc" -eq 0 ] && return 0
    [ "$rc" -eq 22 ] || [ "$rc" -eq 78 ] && { echo "KIT167FETCH not_found curl_exit=$rc"; return 2; }
    REFUSALS=$((REFUSALS + 1))
    echo "KIT167FETCH refused curl_exit=$rc refusals=$REFUSALS t=$(( $(date +%s) - START ))"
    [ -z "$w" ] && return 1
    if [ $(( $(date +%s) - START + w )) -gt "$CEIL" ]; then CEILING_HIT=1; return 3; fi
    sleep "$w"
  done
}
rsize() { local h="$out/work/hdr"; rq -fI -o "$h" "$1" || return $?; RSIZE=$(tr -d '\r' < "$h" | awk 'tolower($1)=="content-length:"{v=$2} END{print v}'); [ -n "$RSIZE" ]; }
# whole small file
get_whole() { rq -fL -o "$2" "$1"; }
# the zip member into $2
get_member() {
  local url=$1 dest=$2 w="$out/work/zip" size tailn start off csize info
  mkdir -p "$w"; rsize "$url" || return $?; size=$RSIZE; tailn=$((4*1024*1024)); [ "$size" -lt "$tailn" ] && tailn=$size
  start=$((size - tailn)); rq -fL -r "$start-$((size-1))" -o "$w/tail.bin" "$url" || return $?
  : > "$w/sparse.zip"; truncate -s "$size" "$w/sparse.zip"
  dd if="$w/tail.bin" of="$w/sparse.zip" bs=1M seek="$start" oflag=seek_bytes conv=notrunc status=none
  info=$(unzip -Z -v "$w/sparse.zip" txt/proteinGroups.txt 2>/dev/null)
  off=$(printf '%s\n' "$info" | awk -F: '/offset of local header from start of archive/{gsub(/ /,"",$2); sub(/\(.*/,"",$2); print $2; exit}')
  csize=$(printf '%s\n' "$info" | awk -F: '/compressed size:/{gsub(/ bytes/,"",$2); gsub(/ /,"",$2); print $2; exit}')
  [ -n "$off" ] && [ -n "$csize" ] || { echo "KIT167FETCH member_not_found"; return 2; }
  rq -fL -r "$off-$((off + csize + 2048 - 1))" -o "$w/member.bin" "$url" || return $?
  dd if="$w/member.bin" of="$w/sparse.zip" bs=1M seek="$off" oflag=seek_bytes conv=notrunc status=none
  unzip -p "$w/sparse.zip" txt/proteinGroups.txt > "$dest" && head -1 "$dest" | grep -q 'Majority protein IDs'
}
printf 'file\troute\trefusals\tbytes\tsha256\tseconds\n' > "$out/fetch-record.tsv"
fetch() { # fetch <name> <relative path> <whole|member>
  local name=$1 rel=$2 kind=$3 route n=0 r0 rc
  for route in $ROUTES; do
    r0=$REFUSALS; rc=0
    if [ "$kind" = whole ]; then get_whole "$route/$rel" "$out/copy/$name"; rc=$?; else get_member "$route/$rel" "$out/copy/$name"; rc=$?; fi
    if [ "$rc" -eq 0 ] && [ -s "$out/copy/$name" ]; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "${route%%:*}" "$((REFUSALS - r0))" "$(stat -c %s "$out/copy/$name")" \
        "$(sha256sum "$out/copy/$name" | cut -d' ' -f1)" "$(( $(date +%s) - START ))" >> "$out/fetch-record.tsv"
      echo "KIT167FETCH file=$name route=${route%%:*} refusals_on_route=$((REFUSALS - r0))"; return 0
    fi
    rm -f "$out/copy/$name"; echo "KIT167FETCH file=$name route=${route%%:*} failed rc=$rc"
    [ "$rc" -eq 3 ] && return 3
  done
  printf '%s\tnot_retrieved\t%s\t\t\t%s\n' "$name" "$REFUSALS" "$(( $(date +%s) - START ))" >> "$out/fetch-record.tsv"; return 1
}
if [ "${2:-}" = selftest ]; then
  st="$out/selftest"; mkdir -p "$st/src/txt" "$st/src/pad"; head -c 5000000 /dev/urandom > "$st/src/pad/p.bin"
  printf 'Majority protein IDs\tx\nWP_1.1\t1\n' > "$st/src/txt/proteinGroups.txt"; printf 'xlsxbytes' > "$st/R.xlsx"
  (cd "$st/src" && zip -q -r ../t.zip pad txt)
  GAP=0; BACKOFFS="0 0"
  ROUTES="file://$PWD/$st/nonexistent file://$PWD/$st"
  fetch s.pg.txt t.zip member || { echo "selftest: member fetch failed" >&2; exit 1; }
  cmp "$out/copy/s.pg.txt" "$st/src/txt/proteinGroups.txt" || { echo "selftest: member differs" >&2; exit 1; }
  fetch R.xlsx R.xlsx whole || exit 1
  [ "$(awk -F'\t' '$1=="s.pg.txt"{print $2}' "$out/fetch-record.tsv")" = file ] || exit 1
  echo "KIT167FETCH selftest ok (route fallback, member read, record)"; exit 0
fi
bad=0
for s in B36 KPC2 BPH2900 HKU419; do
  fetch "$s.xlsx" "${dia[$s]}/Results$s.xlsx" whole; rc=$?; [ "$rc" -eq 3 ] && { bad=1; break; }; [ "$rc" -ne 0 ] && bad=1
  fetch "$s.pg.txt" "${dda[$s]}" member; rc=$?; [ "$rc" -eq 3 ] && { bad=1; break; }; [ "$rc" -ne 0 ] && bad=1
done
n=$(awk -F'\t' 'NR>1 && $2!="not_retrieved"' "$out/fetch-record.tsv" | wc -l)
echo "KIT167FETCH retrieved=$n of 8 refusals=$REFUSALS ceiling_hit=$CEILING_HIT seconds=$(( $(date +%s) - START ))"
cat "$out/fetch-record.tsv"
[ "$n" -eq 8 ]
