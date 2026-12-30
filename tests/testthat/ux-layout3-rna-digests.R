# P-10: the RNA result tables are the same on this commit and on its base (run-tests script). The same synthetic
# project is normalised, tested and published by each package, and every table's digest compared.
base_commit <- "6e9ce4ca2"
head_dir <- getwd()
out <- file.path(head_dir, "rna-digests")
dir.create(out, showWarnings = FALSE)
base_dir <- tempfile("base-")
stopifnot(system2("git", c("worktree", "add", "--detach", base_dir, base_commit)) == 0L)
base_lib <- tempfile("base-lib-")
dir.create(base_lib)
stopifnot(system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs", paste0("--library=", base_lib),
    base_dir)) == 0L)

digests <- function(head_dir) {
    library(MultiScholaR)
    helpers <- new.env(parent = asNamespace("MultiScholaR"))
    # The workflow helpers only: other helpers define classes, which a script cannot do under the namespace.
    for (file in list.files(file.path(head_dir, "tests", "testthat"), pattern = "^helper-workflow-.*[.]R$", full.names = TRUE)) {
        sys.source(file, envir = helpers)
    }
    for (e in parse(file.path(head_dir, "tests", "testthat", "test-ux-fix-trx-session.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    local(envir = helpers, {
        root <- tempfile("digests-")
        dir.create(file.path(root, "corpus"), recursive = TRUE)
        design <- trxSessionCorpus(file.path(root, "corpus"))
        rows <- list()
        for (ruv in c(TRUE, FALSE)) {
            fixture <- trxSessionNormalised(file.path(root, if (ruv) "ruv" else "none"), file.path(root, "corpus"), design, ruv)
            runWorkflowOmicsPublicationInProcess(transcriptomicsDeclarationBinding, fixture$owner, "trx_ruv_publication",
                list(), fixture$paths)
            done <- trxSessionFinish(fixture$owner, fixture$workflow$contrasts_tbl, fixture$paths)
            values <- c(unlist(done$da_files), counts = done$counts, design = digest::digest(done$design),
                logcpm = digest::digest(file = file.path(fixture$paths$gene_qc_dir, "ruv_normalised_log_values.tsv"),
                    algo = "sha256"))
            rows <- c(rows, list(data.frame(ruv = ruv, table = names(values), digest = unname(values))))
        }
        do.call(rbind, rows)
    })
}

head_rows <- callr::r(digests, list(head_dir), show = TRUE)
base_rows <- callr::r(digests, list(head_dir), libpath = c(base_lib, .libPaths()), show = TRUE)
result <- merge(base_rows, head_rows, by = c("ruv", "table"), all = TRUE, suffixes = c("_base", "_head"))
result$same <- result$digest_base == result$digest_head
utils::write.table(result, file.path(out, "digests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(result)
if (!nrow(result) || !all(result$same %in% TRUE)) stop("an RNA result table differs from the base")
