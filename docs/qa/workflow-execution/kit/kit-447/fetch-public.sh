#!/usr/bin/env bash
# KIT-447: the authors' public files, each checked against its recorded sha256: Tables S1 and S2 of Overmyer et al. 2021 (the
# publisher's file server) and the enrichment functions of their repository at a pinned commit (run as they are, not copied here).
# fetch-public.sh <destination>
set -euo pipefail
d="$1"; mkdir -p "$d"
get() { curl -fsSL --retry 3 --retry-delay 5 -o "$d/$1" "$2"; echo "$3  $d/$1" | sha256sum -c -; }
get mmc2.xlsx "https://ars.els-cdn.com/content/image/1-s2.0-S2405471220303719-mmc2.xlsx" 8b4fe75b901e40b671f9499b1fc583a0e7eccefec1458fee157289ea0614e5e1
get mmc3.xlsx "https://ars.els-cdn.com/content/image/1-s2.0-S2405471220303719-mmc3.xlsx" 4e6488d51dbfef12f8835775022a204f7b3b56108be33226619e9c044e95c64f
get 0_pathway_toolkit.R "https://raw.githubusercontent.com/ijmiller2/COVID-19_Multi-Omics/1b7e6f3eb3aa78529c8a2c28a58f4c2c0cbeeafa/eda/KAO/0_pathway_toolkit.R" 6e982cee4a2278d6846a03d9f4eca27a3a97d0327482c349ad256a4b1272edf6
