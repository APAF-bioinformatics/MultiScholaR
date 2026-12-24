test_that("AIP settings tmt", {
  ch <- c("126", "127N", "128N", "129N"); col <- function(p, n) sprintf("Abundance: %s: %s, %s", p, ch, n)
  file <- function(api, heads) { t <- aipSeed(api); v <- as.matrix(t[grep("^Abundance", names(t))]); x <- as.data.frame(sapply(seq_along(heads), function(i) v[, (i - 1L) %% ncol(v) + 1L] * (1 + i / 10))); names(x) <- heads; aipWrite(api, "tmt.txt", cbind(t[!grepl("^Abundance", names(t))], x)) }
  base <- function(heads, answer) function(api) list(file = file(api, heads), fasta = aipF(api), set = list(sanitize_names = TRUE, mixed_species_fasta = FALSE), answer = answer)
  two <- c(col("F1", c("K1", "K2", "W1", "W2")), col("F2", c("K3", "K4", "W3", "W4"))); rep2 <- c(col("F1", c("K1", "K2", "W1", "W2")), col("F2", c("K1", "K2", "W1", "W2")))
  aipSettings("prot_tmt", base(c(two, "Abundance: F2: 131N"), "tmt_drop_channels"), list("channel left out again" = list(), "channel kept" = list(answer = "tmt_keep_channels"), "Cancel" = list(answer = "tmt_cancel_channels")))
  aipSettings("prot_tmt", base(c(two, "Abundance: 131N"), "tmt_drop_channels"), list("channel without F left out again" = list(), "channel without F kept: batches go" = list(answer = "tmt_keep_channels")))
  aipSettings("prot_tmt", base(rep2, "tmt_repeats_different"), list("different samples again" = list(), "same samples: refused" = list(answer = "tmt_repeats_same"), "names not cleaned" = list(set = list(sanitize_names = FALSE))))
  aipSettings("prot_tmt", base(c(rep2, "Abundance: F2: 131N"), list(list(tmt_repeats = "different_samples"), "tmt_drop_channels")), list("both questions, left out again" = list(), "both questions, kept" = list(answer = list(list(tmt_repeats = "different_samples"), "tmt_keep_channels")), "both questions, same samples" = list(answer = list(list(tmt_repeats = "same_samples"), "tmt_drop_channels"))))
})
