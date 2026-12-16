# KIT-434 (a): the ticket environment of the simulated tmt_tech twin (overlay of kit-162/prepare.R, harness only).
# Loaded by msrval::valTicketEnv from counted.R and from every cell process when K434_TWIN_SEED is set. The unit keeps the real
# unit's id (tmt_tech-full) so that the plan-config row, the truth id (k162) and the cell runner are the real ones; only the data
# and the truth come from the writer. Parameters: kit-434/twin-params/ (aggregates of the real unit, committed).
.k434_kit <- file.path(Sys.getenv("K295_ROOT", "."), "docs/qa/workflow-execution/kit")
source(file.path(.k434_kit, "kit-162", "prepare.R"), local = TRUE)
source(file.path(.k434_kit, "kit-434", "tmt-twin-writer.R"), local = TRUE)
TWIN_STATE <- new.env()
.k434_keys_file <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-private", "twin-keys.txt")

prepareInputs <- function(data_dir, work_dir, datasets = "tmt_tech", ...) {
    # K434_TWIN_SEEDS (comma list): one unit `tmt_tech-full-s<seed>` per seed; K434_TWIN_SEED (one seed): the unit `tmt_tech-full`
    seeds <- as.integer(strsplit(Sys.getenv("K434_TWIN_SEEDS"), ",", fixed = TRUE)[[1L]])
    multi <- length(seeds) > 0L
    if (!multi) seeds <- as.integer(Sys.getenv("K434_TWIN_SEED"))
    if (anyNA(seeds) || !length(seeds) || anyDuplicated(seeds)) stop("the twin seeds are not distinct integers", call. = FALSE)
    pd <- file.path(.k434_kit, "kit-434", "twin-params")
    p <- twinReadParams(file.path(pd, "twin-params.tsv"), file.path(pd, "twin-absent-hist.tsv"))
    layout <- twinReadLayout(file.path(pd, "twin-layout.tsv"))
    ticket_env <- environment(prepareInputs)
    units <- list(); rec <- list()
    for (seed in seeds) {
        sim <- twinSimulate(seed, p, layout)
        id <- if (multi) sprintf("tmt_tech-full-s%d", seed) else "tmt_tech-full"
        sdir <- file.path(work_dir, sprintf("s%d", seed))
        w <- twinWrite(sim, sdir, ticket_env, p, unit_id = id, dataset_id = "tmt_tech")
        units[[id]] <- w$unit; rec[[id]] <- w$record
        if (is.null(TWIN_STATE$keys)) { TWIN_STATE$truth <- w$truth; TWIN_STATE$keys <- sim$acc }
        else stopifnot(identical(TWIN_STATE$keys, sim$acc), identical(TWIN_STATE$truth, w$truth))   # features and truth do not depend on the seed
        writeLines(c(sprintf("seed\t%d", seed), sprintf("n_features\t%d", sim$n_features), sprintf("n_ups\t%d", sum(sim$ups)),
                     sprintf("n_null\t%d", sum(!sim$ups)), sprintf("absent_share\t%.6f", mean(is.na(sim$y)))),
                   file.path(sdir, "twin-draw.tsv"))
    }
    dir.create(dirname(.k434_keys_file), recursive = TRUE, showWarnings = FALSE)
    writeLines(TWIN_STATE$keys, .k434_keys_file)
    list(units = units,
         features = data.frame(assay = "all", feature_id = TWIN_STATE$keys, stringsAsFactors = FALSE),
         counts = data.frame(item = "n_seeds", value = length(seeds)),
         fasta = list(path = units[[1L]]$files$fasta, source = "simulated", n_ups = p$n_ups, n_missing = 0L, missing = character()),
         record = rec)
}
buildTruth <- function(data_dir, ...) {
    if (is.null(TWIN_STATE$truth)) stop("the twin truth is built by prepareInputs in the same process", call. = FALSE)
    TWIN_STATE$truth
}
currentState <- function() NULL
universeKeys <- function(state) TWIN_STATE$keys %||% readLines(.k434_keys_file)
