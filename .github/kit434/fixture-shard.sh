#!/usr/bin/env bash
# KIT-434 (F434-09): the files of this shard, one process per file, each with a 20 minute limit.
# Usage: fixture-shard.sh shard nshards outdir [lifecycle]
set -u
shard=$1; nshards=$2; out=$3; mode=${4:-counted}
mkdir -p "$out"
cd tests/testthat
if [ "$mode" = lifecycle ]; then
  list="test-prot-07d-da-model-stats-shared.R test-tech-reps-limma.R"
else
  list=$( { grep -lE "duplicateCorrelation|consensus_correlation|uses_duplicate_correlation" test-*.R
            grep -lE "technical_replicate|tech_rep" test-*.R | xargs -r grep -lE "[dD]ifferentialAbundance|DaBaseModel|DaAssayModel|runOmicDa|DaModel|fitLipid|fitMetab|dpcDE|lmFit|runProtDa|OmicDa|DiaDa|DIADa"
            grep -lE "replay-base|gui-entry|integration/corpus|go-propagation" test-*.R; } | sort -u )
fi
cd ../..
echo "$list" | tr ' ' '\n' | sed '/^$/d' > "$out/all-files.txt"
i=0
while read -r f; do
  if [ $((i % nshards)) -eq $((shard - 1)) ]; then
    echo "== $f"
    timeout 1200 Rscript .github/kit434/fixture-one.R "tests/testthat/$f" "$out" > "$out/$f.log" 2>&1
    echo "exit $?  ($(tail -n 1 "$out/$f.log"))"
  fi
  i=$((i + 1))
done < "$out/all-files.txt"
