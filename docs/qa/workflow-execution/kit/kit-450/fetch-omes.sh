#!/usr/bin/env bash
# KIT-450: the counted run's results the checks read, fetched on the runner only (nothing of them is uploaded again).
# fetch-omes.sh <destination> <b|c>
# Only artifact 16987820377 (k347-freeze-omes, run 49764803820): the zip's sha256 is checked before any file is taken from it, then the four
# da-full-<ome>.tsv against their pinned sha256. Mode c also takes design-record.tsv (required) and uniprot-cache.tsv (when the artifact has it).
# Needs GH_TOKEN (actions: read) and GITHUB_REPOSITORY.
set -euo pipefail
dest="$1"; what="$2"
ID=16987820377
ZIP_SHA=e60d4a65cf033d9715c2d17e1b24427915f2d5215db1fdc0095757e4d94b6507
mkdir -p "$dest/zips" "$dest/da"
meta="$(gh api "repos/$GITHUB_REPOSITORY/actions/artifacts/$ID" --jq '[.name, .expired, .digest] | @tsv')"
echo "artifact $ID: $meta" | sed 's/\t/ /g'
[ "$(echo "$meta" | cut -f2)" = "false" ] || { echo "::error::artifact $ID has expired"; exit 1; }
[ "$(echo "$meta" | cut -f3)" = "sha256:$ZIP_SHA" ] || { echo "::error::artifact digest differs from the pin"; exit 1; }
gh api "repos/$GITHUB_REPOSITORY/actions/artifacts/$ID/zip" > "$dest/zips/omes.zip"
echo "$ZIP_SHA  $dest/zips/omes.zip" | sha256sum -c --quiet -
declare -A PIN=(
  [proteomics]=35d48b0caf6b67b8c11a1fd1a16c4210ac6f1d6c9536612016106860a8549e4e
  [transcriptomics]=107f6d940079ef516e1e28d58cb20745726b4bdbd0b35416a2facea549b80cd5
  [lipidomics]=cc5cc9b1ccd3771634f67a2cc058a7eaf188467bd29e419d36e065c06d7afcd0
  [metabolomics]=9de33a59e2a7a4aa238c31942d30fe0627b32f99a76134ccd542774036e8bb94 )
for o in proteomics transcriptomics lipidomics metabolomics; do
  unzip -p "$dest/zips/omes.zip" "da-full-$o.tsv" > "$dest/da/da-full-$o.tsv"
  test -s "$dest/da/da-full-$o.tsv"
  echo "${PIN[$o]}  $dest/da/da-full-$o.tsv" | sha256sum -c --quiet -
done
if [ "$what" = c ]; then
  p="$(unzip -Z1 "$dest/zips/omes.zip" | grep -E '(^|/)design-record[.]tsv$' | head -n 1 || true)"
  [ -n "$p" ] || { echo "::error::design-record.tsv is not in the artifact"; exit 1; }
  unzip -p "$dest/zips/omes.zip" "$p" > "$dest/da/design-record.tsv"
  u="$(unzip -Z1 "$dest/zips/omes.zip" | grep -E '(^|/)uniprot-cache[.]tsv$' | head -n 1 || true)"
  if [ -n "$u" ]; then unzip -p "$dest/zips/omes.zip" "$u" > "$dest/da/uniprot-cache.tsv"; else echo "uniprot-cache.tsv is not in the artifact"; fi
fi
rm -rf "$dest/zips"
echo "the four counted tables have their pinned sha256"
