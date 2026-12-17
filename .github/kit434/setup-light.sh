#!/usr/bin/env bash
# KIT-434 (VAL-54 instrument fix, attempt 2: the snapshot of 2026-07-30 carries limpa 1.4.0, not the 1.4.2 first assumed): R 4.6.1 (Posit r-builds) and limma, statmod, limpa at the KIT-134 snapshot date (jammy binaries). No cache, no token.
set -euo pipefail
curl -fsSL -o "$RUNNER_TEMP/r.deb" "https://cdn.posit.co/r/ubuntu-2204/pkgs/r-4.6.1_1_amd64.deb"
sudo apt-get update -qq
sudo apt-get install -y --no-install-recommends "$RUNNER_TEMP/r.deb"
sudo chown -R "$(id -u):$(id -g)" /opt/R/4.6.1
echo "/opt/R/4.6.1/bin" >> "$GITHUB_PATH"
export PATH=/opt/R/4.6.1/bin:$PATH
sudo apt-get install -y --no-install-recommends libcurl4-openssl-dev libssl-dev libxml2-dev > /dev/null
Rscript --vanilla -e '
snapshot <- "2026-07-30"
options(HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version[["platform"]], R.version[["arch"]], R.version[["os"]])))
ppm <- "https://packagemanager.posit.co"
bioc <- sprintf("%s/bioconductor/__linux__/jammy/%s/packages/3.23", ppm, snapshot)
repos <- c(CRAN = sprintf("%s/cran/__linux__/jammy/%s", ppm, snapshot), BioCsoft = paste0(bioc, "/bioc"))
install.packages(c("statmod", "data.table", "limma", "limpa"), repos = repos, dependencies = c("Depends", "Imports", "LinkingTo"))
for (p in c("limma", "limpa", "statmod")) cat(p, as.character(packageVersion(p)), "\n")
stopifnot(as.character(packageVersion("limma")) == "3.68.4", as.character(packageVersion("limpa")) == "1.4.0")
'
