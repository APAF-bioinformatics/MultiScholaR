# Probe of the independent audit (not for merging): the RNA design check on designs where nobody marked a sample (and, on the head, on marked ones).
library(testthat)
say <- function(...) cat("AUDIT ", ..., "\n", sep = "", file = stderr())
test_that("check", {
    chk <- function(d, removed = NULL) { mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = as.character(d$Run)); r <- tryCatch(suppressMessages(trxDesignCheck(list(design_matrix = d, group_levels = NULL, excluded_runs = removed), mapping)), error = function(e) list(valid = "ERROR", errors = conditionMessage(e)))
        paste(r$valid, gsub("\\s*\\(trx_[a-z_]+\\)", "", paste(r$errors, collapse = " "))) }
    mk <- function(group, tech = NULL, role = NULL) { d <- data.frame(Run = paste0("S", seq_along(group)), group = group, factor1 = group, factor2 = NA_character_, replicates = ave(seq_along(group), group, FUN = seq_along), stringsAsFactors = FALSE); d$tech_rep_group <- if (is.null(tech)) d$Run else tech; if (!is.null(role)) d$sample_role <- role; d }
    set.seed(1); n <- 0; for (i in 1:300) { k <- sample(4:12, 1); g <- sample(c("Ctrl", "Trt", "Pool", "QC"), k, TRUE); u <- if (i %% 3) NULL else paste0(g, "_", sample(1:4, k, TRUE)); say("CHK unmarked ", i, " ", chk(mk(g, u))); if (exists("omicsOrdinaryRows", envir = asNamespace("MultiScholaR"))) { same <- identical(chk(mk(g, u)), chk(mk(g, u, rep("sample", k)))); n <- n + !same } }
    if (exists("omicsOrdinaryRows", envir = asNamespace("MultiScholaR"))) { say("CHKH all marked ordinary differs from unmarked in ", n, " of 300")
        s <- "sample"; p <- "pooled"; for (z in list(list("2/2 plus 1 pooled inside Trt", c("C","C","T","T","T"), NULL, c(s,s,s,s,p)), list("1 ordinary + 1 pooled in T", c("C","C","T","T"), NULL, c(s,s,s,p)), list("pool group of one", c("C","C","T","T","Pool"), NULL, c(s,s,s,s,p)), list("pool group of three in one set", c("C","C","T","T","Pool","Pool","Pool"), c("1","2","3","4","P","P","P"), c(s,s,s,s,p,p,p)),
            list("T: two technical runs of one unit + pool", c("C","C","C","T","T","T"), c("1","1","2","3","3","P"), c(s,s,s,s,s,p)), list("T: two units of two runs + pool", c("C","C","C","C","T","T","T","T","T"), c("1","1","2","2","3","3","4","4","P"), c(rep(s, 8), p)), list("one ordinary group and pools", c("C","C","Pool"), NULL, c(s,s,p)))) say("CHKH ", z[[1]], ": ", chk(mk(z[[2]], z[[3]], z[[4]]))) }
    expect_true(TRUE)
})
