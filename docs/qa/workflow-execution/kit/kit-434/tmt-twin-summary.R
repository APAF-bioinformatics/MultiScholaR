# KIT-434: aggregate summaries of the real tmt_tech unit (the parameters of the simulated twin). Aggregates only.
# Usage: Rscript tmt-twin-summary.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
source(file.path(K317_DIR, "k317-cache-lib.R"))
source(file.path(K317_DIR, "harness", "k317-harness-lib.R"))
k317SetupCheck()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("docs/qa/workflow-execution/kit/kit-434/tmt-twin-writer.R")
env <- msrval::valTicketEnv("docs/qa/workflow-execution/kit/kit-162/prepare.R")
data_dir <- k295FetchTicket(162L)
utils::capture.output(prep <- env$prepareInputs(data_dir, file.path(k295Tmp(), "val-private", "prep-162-twin"), datasets = "tmt_tech"))
u <- prep$units[["tmt_tech-full"]]
q <- utils::read.delim(u$files$baseline_quant, check.names = FALSE, stringsAsFactors = FALSE)
acc <- q$Accession; Y <- log2(as.matrix(q[, -1L])); Y[!is.finite(Y)] <- NA
d <- u$design
stopifnot(identical(colnames(Y), d$sample))
cols <- data.frame(mixture = d$mixture, injection = d$injection, channel = d$channel,
                   ch = match(d$channel, TWIN_CHANNELS), group = d$group, stringsAsFactors = FALSE)
ups <- grepl("ups$", acc)
est <- twinEstimate(Y, cols, !ups)
a <- log2(TWIN_FMOL[d$group] / TWIN_REF_FMOL)
mu_h <- rowMeans(Y[!ups, , drop = FALSE], na.rm = TRUE)
mu_u <- rowMeans(sweep(Y[ups, , drop = FALSE], 2L, a), na.rm = TRUE)
pair_na <- vapply(seq_len(5L * 3L), \(k) {
    ix <- which(cols$mixture == (k - 1L) %/% 3L + 1L & cols$injection == (k - 1L) %% 3L + 1L)
    rowSums(!is.na(Y[, ix, drop = FALSE])) == 0L
}, logical(nrow(Y)))
pair_of <- (cols$mixture - 1L) * 3L + cols$injection
live <- !pair_na[, pair_of]
p_cell <- sum(is.na(Y) & live) / sum(live)
par <- c(n_hela = sum(!ups), n_ups = sum(ups),
         mu_hela_mean = mean(mu_h, na.rm = TRUE), mu_hela_sd = stats::sd(mu_h, na.rm = TRUE),
         mu_ups_mean = mean(mu_u, na.rm = TRUE), mu_ups_sd = stats::sd(mu_u, na.rm = TRUE),
         sd_e = est$sd_e, sd_u = est$sd_u, sd_mix = est$sd_mix, sd_sample = est$sd_sample,
         p_pair_missing = mean(pair_na), p_cell_missing = p_cell)
k295Write(data.frame(parameter = names(par), value = signif(unname(par), 6), stringsAsFactors = FALSE), file.path(out, "twin-params.tsv"))
k295Write(unique(d[, c("mixture", "channel", "group")])[order(unique(d[, c("mixture", "channel", "group")])$mixture), ], file.path(out, "twin-layout.tsv"))
k295Write(data.frame(item = c("rho_between_injections", "n_features", "n_samples"), value = c(est$rho, nrow(Y), ncol(Y))), file.path(out, "twin-derived.tsv"))
cat("twin summary written:", paste(names(par), signif(par, 4), collapse = "; "), "\n")
