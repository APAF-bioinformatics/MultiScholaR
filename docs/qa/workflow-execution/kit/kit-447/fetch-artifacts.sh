#!/usr/bin/env bash
# KIT-447: the existing results the diagnosis reads, fetched on the runner only (nothing of them is uploaded again).
# fetch-artifacts.sh <destination> <omic|factor>
#   omic:   the counted DA tables of the freeze run, the association tables of the KIT-428 fits (freeze, matrix, rerun) and, when the
#           KIT-442 matrix summary holds any, of the KIT-442 fits
#   factor: the identity record of the freeze run's model
# Needs GH_TOKEN (actions: read) and GITHUB_REPOSITORY. Every zip is checked against its sha256 before a file is taken from it.
set -euo pipefail
dest="$1"; what="$2"
mkdir -p "$dest/zips"
FREEZE_RUN=49764803820
get() { # artifact id, sha256 ("" = the digest the API reports), file
  local id="$1" want="$2" out="$3"
  if [ -z "$want" ]; then want="$(gh api "repos/$GITHUB_REPOSITORY/actions/artifacts/$id" --jq '.digest')"; want="${want#sha256:}"; fi
  gh api "repos/$GITHUB_REPOSITORY/actions/artifacts/$id/zip" > "$out"
  echo "$want  $out" | sha256sum -c --quiet -
}
get 16985337643 afbf5fff50a7025bd6d974ed4f47dba499a4ea4ed9612c96c17ed00a448c3ecd "$dest/zips/int.zip"
unzip -p "$dest/zips/int.zip" integration/full-int-identity.tsv > "$dest/identity-stored.tsv"
test -s "$dest/identity-stored.tsv"
if [ "$what" = omic ]; then
  mkdir -p "$dest/da" "$dest/assoc/kit428/$FREEZE_RUN"
  unzip -p "$dest/zips/int.zip" integration/full-int-association.tsv > "$dest/assoc/kit428/$FREEZE_RUN/full-int-association.tsv"
  get 16987820377 e60d4a65cf033d9715c2d17e1b24427915f2d5215db1fdc0095757e4d94b6507 "$dest/zips/omes.zip"
  for o in proteomics transcriptomics lipidomics metabolomics; do
    unzip -p "$dest/zips/omes.zip" "da-full-$o.tsv" > "$dest/da/da-full-$o.tsv"
    test -s "$dest/da/da-full-$o.tsv"
  done
  for run in 49781643142 49817223958; do
    mkdir -p "$dest/assoc/kit428/$run"
    gh api "repos/$GITHUB_REPOSITORY/actions/runs/$run/artifacts" --paginate \
      --jq '.artifacts[] | select(.expired | not) | select(.name | test("^k347-(intcurve|intnull)")) | [.id, .digest] | @tsv' > "$dest/list-$run.tsv"
    while IFS=$'\t' read -r id digest; do
      get "$id" "${digest#sha256:}" "$dest/zips/a.zip"
      unzip -q -o -j "$dest/zips/a.zip" 'integration/*-association.tsv' -d "$dest/assoc/kit428/$run" || true
      rm -f "$dest/zips/a.zip"
    done < "$dest/list-$run.tsv"
    echo "run $run: $(wc -l < "$dest/list-$run.tsv") artifacts, $(find "$dest/assoc/kit428/$run" -name '*-association.tsv' | wc -l) association tables"
  done
  get 17078766860 6ca3c759ea723cc86de5121ae1aa89f77dc110878bac840ffe9167daacfcb1d8 "$dest/zips/s442.zip"
  n="$(unzip -Z1 "$dest/zips/s442.zip" | grep -c -- '-association\.tsv$' || true)"
  echo "KIT-442 matrix summary artifact: $n association tables"
  if [ "$n" -gt 0 ]; then
    mkdir -p "$dest/assoc/kit442/49943581685"
    unzip -q -o -j "$dest/zips/s442.zip" '*-association.tsv' -d "$dest/assoc/kit442/49943581685"
  fi
fi
rm -rf "$dest/zips"
