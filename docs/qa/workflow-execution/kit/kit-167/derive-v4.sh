#!/bin/bash
# KIT-167 V4: expected annotation counts derived from the GEO GFF/GTF and the DIA Results workbooks with
# shell tools only (zcat, awk, unzip, grep), independent of the parser under test (section 6.2). Writes
# <out>/expected-v4.tsv (item, expected) and <out>/v4-inputs.tsv (file, bytes, sha256). Runner only.
# Usage: bash derive-v4.sh <out dir>
set -euo pipefail
out="${1:-v4-out}"; mkdir -p "$out/dl"
geo=https://ftp.ncbi.nlm.nih.gov/geo/series
pride=https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07
declare -A series=([B36]=GSE152966 [KPC2]=GSE152843 [BPH2900]=GSE152835 [HKU419]=GSE152824)
declare -A asm=([B36]=GCF_900622635.1 [KPC2]=GCF_900622645.1 [BPH2900]=GCF_900620235.1 [HKU419]=GCF_900619605.1)
declare -A dia=([B36]=PXD016840 [KPC2]=PXD016672 [BPH2900]=PXD016504 [HKU419]=PXD016913)
: > "$out/expected-v4.tsv"; printf 'item\texpected\n' > "$out/expected-v4.tsv"; printf 'file\tbytes\tsha256\n' > "$out/v4-inputs.tsv"
get() {
  # PRIDE: requests 12 s apart, 4 attempts with back-offs of 120, 240 and 480 s (KIT-167 paced fetch); other hosts as before
  case "$1" in
    *ftp.pride.ebi.ac.uk*)
      sleep 12; local w
      for w in 120 240 480 0; do
        curl -fsSL --max-time 300 -o "$2" "$1" && break
        [ "$w" = 0 ] && return 1
        sleep "$w"
      done ;;
    *) curl -fsSL --retry 3 --retry-delay 30 --max-time 300 -o "$2" "$1" ;;
  esac
  printf '%s\t%s\t%s\n' "$(basename "$2")" "$(stat -c %s "$2")" "$(sha256sum "$2" | cut -d' ' -f1)" >> "$out/v4-inputs.tsv"
}
for s in B36 KPC2 BPH2900 HKU419; do
  g=${series[$s]}; a=${asm[$s]}
  base="$geo/${g:0:6}nnn/$g/suppl/${g}_${a}_${s}_genomic"
  get "$base.gff.gz" "$out/dl/$s.gff.gz"; get "$base.gtf.gz" "$out/dl/$s.gtf.gz"
  get "$pride/${dia[$s]}/Results$s.xlsx" "$out/dl/$s.xlsx"
  zcat "$out/dl/$s.gff.gz" | awk -F'\t' -v s="$s" 'BEGIN{OFS="\t"}
    $0!~/^#/ && $3=="CDS" { n++; at=";" $9 ";"; lt=""; pid="";
      if (match(at, /;locus_tag=[^;]*/)) lt=substr(at, RSTART+11, RLENGTH-11);
      if (match(at, /;protein_id=[^;]*/)) pid=substr(at, RSTART+12, RLENGTH-12);
      if (pid!="") { w++; if (!((pid SUBSEP lt) in seen)) { seen[pid,lt]=1; nlt[pid]++ } ; if (!(lt in haslt)) { haslt[lt]=1; ltp++ } } }
    END { for (p in nlt) { d++; if (nlt[p]>1) m++ }
      print s".gff_cds_rows", n; print s".gff_cds_with_protein_id", w; print s".gff_cds_without_protein_id", n-w;
      print s".gff_distinct_protein_ids", d; print s".gff_protein_ids_on_several_locus_tags", m+0; print s".gff_locus_tags_with_protein", ltp }' >> "$out/expected-v4.tsv"
  zcat "$out/dl/$s.gtf.gz" | awk -F'\t' -v s="$s" '$0!~/^#/ && $3=="CDS" {n++} END{print s".gtf_cds_rows", n}' | tr ' ' '\t' >> "$out/expected-v4.tsv"
  unzip -p "$out/dl/$s.xlsx" xl/sharedStrings.xml | grep -o 'WP_[0-9]*\.[0-9]' | sort -u | awk -v s="$s" 'END{print s".dia_distinct_wp", NR}' | tr ' ' '\t' >> "$out/expected-v4.tsv"
done
cat "$out/expected-v4.tsv"; sha256sum "$out/expected-v4.tsv"
