# KIT-434 counted stage: the two-seed plumbing check, run as the first script of the first counted request. It draws two twin data
# sets through the overlay and checks what the counted cells will rely on; any failure writes the flag that counted.R reads and
# exits 1 (no cell runs). No analysis is run.
# Usage: Rscript tmt-twin-plumbing-check.R <out dir> <seed1> <seed2>
a <- commandArgs(trailingOnly = TRUE)
out <- a[[1L]]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
tmp <- Sys.getenv("RUNNER_TEMP", tempdir())
flag <- file.path(tmp, "k434-plumbing-failed")
res <- data.frame(check = character(), ok = logical(), stringsAsFactors = FALSE)
add <- function(check, ok) res[nrow(res) + 1L, ] <<- list(check, isTRUE(ok))
fail_out <- function(e) { add(paste("error:", substr(conditionMessage(e), 1L, 150)), FALSE); NULL }
tryCatch({
    Sys.setenv(K434_TWIN_SEEDS = paste(a[2:3], collapse = ","))
    source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
    source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
    source("docs/qa/workflow-execution/kit/kit-434/tmt-twin-writer.R")
    env <- twinPrepEnv("docs/qa/workflow-execution/kit/kit-434/twin-prepare.R")   # msrval::valTicketEnv when msrval is installed (the runner)
    prep <- env$prepareInputs(tmp, file.path(tmp, "k434-plumbing"))
    u <- prep$units; ids <- names(u)
    add("two units with distinct ids matching ^tmt_tech", length(ids) == 2L && !anyDuplicated(ids) && all(grepl("^tmt_tech", ids)))
    add("each design has 150 rows and its files exist", all(vapply(u, \(x) nrow(x$design) == 150L && all(file.exists(unlist(x$files))), NA)))
    h <- vapply(u, \(x) digest::digest(file = x$files$baseline_quant, algo = "sha256"), "")
    add("the two seeds give different data", !anyDuplicated(h))
    tr <- env$buildTruth(NULL)
    add("truth: six contrasts, 40 positives, 4593 nulls, same keys as the features",
        length(tr) == 6L && all(vapply(tr, \(t) sum(t$class == "changed") == 40L && sum(t$class == "null") == 4593L && identical(t$key, prep$features$feature_id), NA)))
    cfg <- k295PlanConfig("docs/qa/workflow-execution/kit/kit-295/plan-config.tsv")
    add("plan-config row found for each unit, truth id k162, batch column mixture",
        all(vapply(ids, \(i) { cf <- k295ConfigFor(cfg, i); !is.null(cf) && identical(cf$truth_ids, "k162") && identical(cf$batch_main, "mixture") }, NA)))
    add("featureKey maps every key (workflow arm)", all(env$featureKey(prep$features$feature_id, "workflow")$status == "ok"))
    add("workflowCall declares technical replicates", all(vapply(u, \(x) isTRUE(env$workflowCall(x)$technical_replicates), NA)))
}, error = fail_out)
utils::write.table(res, file.path(out, "plumbing-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
if (!all(res$ok)) { dir.create(dirname(flag), showWarnings = FALSE, recursive = TRUE); writeLines("failed", flag); quit(status = 1L) }
