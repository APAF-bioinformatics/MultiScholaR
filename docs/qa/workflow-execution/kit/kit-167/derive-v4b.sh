#!/bin/bash
# KIT-167 V4 correction pass (K167M-07, D5): the items the first derivation (derive-v4.sh) lacked, again with shell
# tools only (curl, unzip, zcat, awk, grep, sort, comm, dd), independent of the parser under test (6.2):
#   dia_wp_two_digit_version_tokens   tokens WP_<n>.<two or more digits> in the DIA workbook (expected 0; the
#                                     one-digit token rule of derive-v4.sh then holds)
#   dia_wp_resolved_to_gff            distinct DIA WP_ tokens (token rule WP_[0-9]+.[0-9]+) that are a protein_id of a GFF CDS row
#   dia_wp_unresolved                 the remainder (listed in unresolved-<S>-dia.txt)
#   dda_majority_accessions           distinct accessions of the "Majority protein IDs" column of proteinGroups.txt
#                                     (CON__ and REV__ left out)
#   DDA join rule (coordinator ruling, fixed before the rerun, the same whatever the misses turn out to be):
#     dda_majority_resolved_to_gff        primary line: exact accession match to a GFF protein_id
#     dda_majority_resolved_stripped      second line, beside it and never replacing it: among the accessions not matched
#                                         exactly, a match after stripping a trailing version suffix (\.[0-9]+$) from both
#                                         sides, to exactly one protein_id
#     dda_majority_unresolved_ambiguous   one stripped accession maps to more than one protein_id (own category)
#     dda_majority_unresolved             the remainder (listed in unresolved-<S>-dda.txt; ambiguous ones in ambiguous-<S>-dda.txt)
#   geneid_in_both / geneid_count_only / geneid_annotation_only   the count table's GeneID against the gene keys of
#                                     the GFF (locus_tag of gene, pseudogene, CDS and exon rows), as joinGenesToCountTable
# The DDA member is read by byte ranges (the zip's tail and the member), PRIDE paced as in derive-v4.sh.
# Usage: bash derive-v4b.sh <out dir> [selftest]      Runner only.
set -euo pipefail
out="${1:-v4b-out}"; mkdir -p "$out/dl"
geo=https://ftp.ncbi.nlm.nih.gov/geo/series
pride=https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07
declare -A series=([B36]=GSE152966 [KPC2]=GSE152843 [BPH2900]=GSE152835 [HKU419]=GSE152824)
declare -A asm=([B36]=GCF_900622635.1 [KPC2]=GCF_900622645.1 [BPH2900]=GCF_900620235.1 [HKU419]=GCF_900619605.1)
declare -A dia=([B36]=PXD016840 [KPC2]=PXD016672 [BPH2900]=PXD016504 [HKU419]=PXD016913)
declare -A dda=([B36]=PXD020545/Ecoli_B36_MQtxt.zip [KPC2]=PXD020839/Kpneumoniae_KPC2_MQtxt.zip
  [BPH2900]=PXD020791/Saureus_BPH2900_MQtxt.zip [HKU419]=PXD020863/Spyogenes_HKU419_MQtxt.zip)

# curl with the PRIDE pacing and back-off of derive-v4.sh; $1 url, $2 out, $3 optional range "a-b"
pget() {
  local r=(); [ -n "${3:-}" ] && r=(-r "$3")
  case "$1" in
    *ftp.pride.ebi.ac.uk*)
      sleep 12; local w
      for w in 120 240 480 0; do
        curl -fsSL --max-time 600 "${r[@]}" -o "$2" "$1" && return 0
        [ "$w" = 0 ] && return 1
        sleep "$w"
      done ;;
    *) curl -fsSL --retry 3 --retry-delay 30 --max-time 600 "${r[@]}" -o "$2" "$1" ;;
  esac
}
# size of a remote or file:// object (header probe; PRIDE paced and retried with the same back-off as a download)
psize() {
  local w size
  case "$1" in
    file://*) stat -c %s "${1#file://}"; return 0 ;;
    *ftp.pride.ebi.ac.uk*)
      for w in 120 240 480 0; do
        sleep 12
        size=$(curl -fsSLI --max-time 120 "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}') && [ -n "$size" ] && { echo "$size"; return 0; }
        [ "$w" = 0 ] && return 1
        sleep "$w"
      done ;;
    *) curl -fsSLI --max-time 120 "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}' ;;
  esac
}
# one member of a remote zip into stdout by byte ranges: the tail (central directory) and the member's bytes
# are written into a sparse file of the full size, then unzip reads it
zip_member() {
  local url=$1 member=$2 work=$3 size tailn start off csize
  mkdir -p "$work"; size=$(psize "$url"); tailn=$((4*1024*1024)); [ "$size" -lt "$tailn" ] && tailn=$size
  start=$((size - tailn))
  pget "$url" "$work/tail.bin" "$start-$((size-1))"
  : > "$work/sparse.zip"; truncate -s "$size" "$work/sparse.zip"
  dd if="$work/tail.bin" of="$work/sparse.zip" bs=1M seek="$start" oflag=seek_bytes conv=notrunc status=none
  local info; info=$(unzip -Z -v "$work/sparse.zip" "$member" 2>/dev/null)
  off=$(printf '%s\n' "$info" | awk -F: '/offset of local header from start of archive/{gsub(/ /,"",$2); sub(/\(.*/,"",$2); print $2; exit}')
  csize=$(printf '%s\n' "$info" | awk -F: '/compressed size:/{gsub(/ bytes/,"",$2); gsub(/ /,"",$2); print $2; exit}')
  [ -n "$off" ] && [ -n "$csize" ] || { echo "member $member not found in $url" >&2; return 1; }
  pget "$url" "$work/member.bin" "$off-$((off + csize + 2048 - 1))"
  dd if="$work/member.bin" of="$work/sparse.zip" bs=1M seek="$off" oflag=seek_bytes conv=notrunc status=none
  unzip -p "$work/sparse.zip" "$member"
}

# DDA join: join_dda <majority list> <protein_id list> <out prefix>; writes <prefix>.exact/.stripped/.ambiguous/.unresolved
join_dda() {
  comm -12 "$1" "$2" > "$3.exact"
  comm -23 "$1" "$2" > "$3.rest"
  awk -F'\t' 'FNR==NR { s=$0; sub(/\.[0-9]+$/, "", s); if (!(($0 SUBSEP s) in seen)) { seen[$0,s]=1; n[s]++ } next }
    { s=$0; sub(/\.[0-9]+$/, "", s); c = (s in n) ? n[s] : 0
      if (c == 1) print $0 > "'"$3"'.stripped"; else if (c > 1) print $0 > "'"$3"'.ambiguous"; else print $0 > "'"$3"'.unresolved" }' "$2" "$3.rest"
  touch "$3.stripped" "$3.ambiguous" "$3.unresolved"
}

# mechanics self-test on a local zip through file:// (no network): the member must come back byte for byte
if [ "${2:-}" = selftest ] || [ "${KIT167_SELFTEST:-1}" = 1 ]; then
  st="$out/selftest"; mkdir -p "$st/src"; head -c 6000000 /dev/urandom > "$st/src/pad.bin"
  printf 'Majority protein IDs\tx\nWP_1.1;CON__K\t1\n' > "$st/src/pg.txt"
  mkdir -p "$st/src/txt"; cp "$st/src/pg.txt" "$st/src/txt/proteinGroups.txt"
  mkdir -p "$st/src/txt2"; cp "$st/src/pad.bin" "$st/src/txt2/pad.bin"
  (cd "$st/src" && zip -q -r ../t.zip txt2 txt)
  zip_member "file://$PWD/$st/t.zip" txt/proteinGroups.txt "$st/w" | cmp - "$st/src/pg.txt"
  echo "selftest: range-member read equal"
  printf 'WP_1.1\nWP_2.2\nWP_4.1\nWP_4.2\n' | sort > "$st/pid.txt"
  printf 'WP_1.1\nWP_2.1\nWP_3.1\nWP_4.3\nWP_9.1\n' | sort > "$st/maj.txt"
  join_dda "$st/maj.txt" "$st/pid.txt" "$st/j"
  [ "$(cat "$st/j.exact")" = "WP_1.1" ] && [ "$(cat "$st/j.stripped")" = "WP_2.1" ] \
    && [ "$(cat "$st/j.ambiguous")" = "WP_4.3" ] && [ "$(sort "$st/j.unresolved" | tr '\n' ' ')" = "WP_3.1 WP_9.1 " ] \
    || { echo "selftest: DDA join rule wrong" >&2; exit 1; }
  echo "selftest: DDA join rule (exact, stripped, ambiguous, unresolved) correct"
  [ "${2:-}" = selftest ] && exit 0
fi

: > "$out/expected-v4b.tsv"; printf 'item\texpected\n' > "$out/expected-v4b.tsv"; printf 'file\tbytes\tsha256\n' > "$out/v4b-inputs.tsv"
rec() { printf '%s\t%s\t%s\n' "$(basename "$1")" "$(stat -c %s "$1")" "$(sha256sum "$1" | cut -d' ' -f1)" >> "$out/v4b-inputs.tsv"; }
for s in B36 KPC2 BPH2900 HKU419; do
  g=${series[$s]}; a=${asm[$s]}
  base="$geo/${g:0:6}nnn/$g/suppl/${g}_${a}_${s}_genomic"
  pget "$base.gff.gz" "$out/dl/$s.gff.gz"; rec "$out/dl/$s.gff.gz"
  pget "$geo/${g:0:6}nnn/$g/suppl/${g}_gene_counts.txt.gz" "$out/dl/$s.counts.gz"; rec "$out/dl/$s.counts.gz"
  pget "$pride/${dia[$s]}/Results$s.xlsx" "$out/dl/$s.xlsx"; rec "$out/dl/$s.xlsx"
  zcat "$out/dl/$s.gff.gz" | awk -F'\t' '$0!~/^#/ && $3=="CDS" { at=";" $9 ";"; if (match(at, /;protein_id=[^;]*/)) print substr(at, RSTART+12, RLENGTH-12) }' | sort -u > "$out/dl/$s.pid"
  zcat "$out/dl/$s.gff.gz" | awk -F'\t' '$0!~/^#/ && ($3=="gene"||$3=="pseudogene"||$3=="CDS"||$3=="exon") { at=";" $9 ";"; if (match(at, /;locus_tag=[^;]*/)) print substr(at, RSTART+11, RLENGTH-11) }' | sort -u > "$out/dl/$s.keys"
  unzip -p "$out/dl/$s.xlsx" xl/sharedStrings.xml > "$out/dl/$s.ss.xml"
  grep -o 'WP_[0-9]*\.[0-9][0-9]*' "$out/dl/$s.ss.xml" | sort -u > "$out/dl/$s.dia"
  printf '%s.dia_wp_two_digit_version_tokens\t%s\n' "$s" "$(grep -c 'WP_[0-9]*\.[0-9][0-9][0-9]*' "$out/dl/$s.dia" || true)" >> "$out/expected-v4b.tsv"
  printf '%s.dia_wp_resolved_to_gff\t%s\n' "$s" "$(comm -12 "$out/dl/$s.dia" "$out/dl/$s.pid" | wc -l)" >> "$out/expected-v4b.tsv"
  comm -23 "$out/dl/$s.dia" "$out/dl/$s.pid" > "$out/unresolved-$s-dia.txt"
  printf '%s.dia_wp_unresolved\t%s\n' "$s" "$(wc -l < "$out/unresolved-$s-dia.txt")" >> "$out/expected-v4b.tsv"
  zip_member "$pride/${dda[$s]}" txt/proteinGroups.txt "$out/dl/$s.zipwork" > "$out/dl/$s.pg.txt"; rec "$out/dl/$s.pg.txt"
  col=$(head -1 "$out/dl/$s.pg.txt" | tr -d '\r' | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="Majority protein IDs") print i}')
  [ -n "$col" ] || { echo "no Majority protein IDs column for $s" >&2; exit 1; }
  awk -F'\t' -v c="$col" 'NR>1 {n=split($c, a, ";"); for(i=1;i<=n;i++) if (a[i]!="" && a[i] !~ /^(CON|REV)__/) print a[i]}' "$out/dl/$s.pg.txt" | sort -u > "$out/dl/$s.maj"
  printf '%s.dda_majority_accessions\t%s\n' "$s" "$(wc -l < "$out/dl/$s.maj")" >> "$out/expected-v4b.tsv"
  join_dda "$out/dl/$s.maj" "$out/dl/$s.pid" "$out/dl/$s.dda"
  printf '%s.dda_majority_resolved_to_gff\t%s\n' "$s" "$(wc -l < "$out/dl/$s.dda.exact")" >> "$out/expected-v4b.tsv"
  printf '%s.dda_majority_resolved_stripped\t%s\n' "$s" "$(wc -l < "$out/dl/$s.dda.stripped")" >> "$out/expected-v4b.tsv"
  printf '%s.dda_majority_unresolved_ambiguous\t%s\n' "$s" "$(wc -l < "$out/dl/$s.dda.ambiguous")" >> "$out/expected-v4b.tsv"
  cp "$out/dl/$s.dda.unresolved" "$out/unresolved-$s-dda.txt"; cp "$out/dl/$s.dda.ambiguous" "$out/ambiguous-$s-dda.txt"
  printf '%s.dda_majority_unresolved\t%s\n' "$s" "$(wc -l < "$out/unresolved-$s-dda.txt")" >> "$out/expected-v4b.tsv"
  gunzip -c "$out/dl/$s.counts.gz" > "$out/dl/$s.counts.txt"   # a file, not a pipe: head on a pipe ends zcat by SIGPIPE under pipefail
  gcol=$(head -1 "$out/dl/$s.counts.txt" | tr -d '\r' | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="GeneID") print i}')
  [ -n "$gcol" ] || { echo "no GeneID column for $s" >&2; exit 1; }
  awk -F'\t' -v c="$gcol" 'NR>1 {print $c}' "$out/dl/$s.counts.txt" | tr -d '\r' | sort -u > "$out/dl/$s.ids"
  printf '%s.geneid_in_both\t%s\n' "$s" "$(comm -12 "$out/dl/$s.ids" "$out/dl/$s.keys" | wc -l)" >> "$out/expected-v4b.tsv"
  printf '%s.geneid_count_only\t%s\n' "$s" "$(comm -23 "$out/dl/$s.ids" "$out/dl/$s.keys" | wc -l)" >> "$out/expected-v4b.tsv"
  printf '%s.geneid_annotation_only\t%s\n' "$s" "$(comm -13 "$out/dl/$s.ids" "$out/dl/$s.keys" | wc -l)" >> "$out/expected-v4b.tsv"
done
cat "$out/expected-v4b.tsv"; sha256sum "$out/expected-v4b.tsv"
