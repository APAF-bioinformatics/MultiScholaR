# KIT-301 step 3 (section 7): timing of the proteomics S4 method on the checkpoint recipes `representative`
# (10,000 x 48) and `wide` (8,000 x 256) with 2 % MCAR missing values, k = 2, every protein a control, the same on the
# base and the head builds. Threads: the request sets OMP_NUM_THREADS (unset = the runner's default; 1 = one thread).
# Rows: the library's own call (the shipped call on this data) and the S4 method (on the head: the port; on the base:
# the library). The S4 method is limited to 1.5 x the rule's threshold + 30 s so that a run cannot exceed its ceiling; a
# fit that hits the limit is recorded as "limit". Output: timing-out/timing.tsv.
suppressMessages(library(MultiScholaR))
ProteinQuantitativeData <- utils::getFromNamespace("ProteinQuantitativeData", "MultiScholaR")
recipes <- list(representative = c(p = 10000, n = 48, groups = 8, seed = 902002), wide = c(p = 8000, n = 256, groups = 16, seed = 902004))
dir.create("timing-out", showWarnings = FALSE)
rows <- list()
add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)
threads <- Sys.getenv("OMP_NUM_THREADS", "default")
commit <- tryCatch(system("git rev-parse HEAD", intern = TRUE), error = \(e) NA_character_)
for (name in names(recipes)) {
    r <- recipes[[name]]
    set.seed(r[["seed"]])
    p <- r[["p"]]; n <- r[["n"]]
    samples <- sprintf("S%03d", seq_len(n))
    ids <- sprintf("P%05d", seq_len(p))
    group <- rep(sprintf("G%02d", seq_len(r[["groups"]])), each = n / r[["groups"]])
    values <- matrix(stats::rnorm(p, 22, 2), p, n, dimnames = list(ids, samples)) + outer(stats::rnorm(p, sd = 0.8), stats::rnorm(n)) +
        matrix(stats::rnorm(p * n, sd = 0.3), p, n)
    values[sample.int(p * n, round(0.02 * p * n))] <- NA
    table <- data.frame(Protein.Ids = ids, values, check.names = FALSE, row.names = NULL)
    object <- ProteinQuantitativeData(protein_quant_table = table, protein_id_column = "Protein.Ids", protein_id_table = table["Protein.Ids"],
        design_matrix = data.frame(Run = samples, group = group, replicates = rep(seq_len(n / r[["groups"]]), r[["groups"]])),
        sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list())
    ctrl <- stats::setNames(rep(TRUE, p), ids)
    Y <- t(values)
    M <- ruv::replicate.matrix(group)
    rownames(M) <- rownames(Y)
    t_lib <- unname(system.time(RUVIIIC::RUVIII_C_Varying(k = 2L, Y = Y, M = M, toCorrect = colnames(Y), potentialControls = ids,
        progress = FALSE))[["elapsed"]])
    add(commit = commit, recipe = name, threads = threads, step = "library_call", seconds = t_lib, status = "ok", threshold = NA_real_)
    threshold <- if (t_lib >= 60) 3 * t_lib else min(3 * t_lib, 60)
    limit <- 1.5 * threshold + 30
    status <- "ok"
    seconds <- tryCatch({
        setTimeLimit(elapsed = limit, transient = TRUE)
        unname(system.time(suppressMessages(suppressWarnings(
            ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = 2L, ctrl = ctrl))))[["elapsed"]])
    }, error = function(e) {
        status <<- if (grepl("elapsed time limit", conditionMessage(e), fixed = TRUE)) "limit" else paste("error:", conditionMessage(e))
        NA_real_
    })
    setTimeLimit(elapsed = Inf)
    add(commit = commit, recipe = name, threads = threads, step = "s4_method", seconds = seconds, status = status, threshold = threshold)
    cat(sprintf("KIT-301 timing %s threads=%s library=%.2f s s4=%s (%s) threshold=%.1f\n", name, threads, t_lib,
        format(seconds), status, threshold))
}
out <- do.call(rbind, rows)
utils::write.table(out, sprintf("timing-out/timing-%s.tsv", threads), sep = "\t", quote = FALSE, row.names = FALSE)
