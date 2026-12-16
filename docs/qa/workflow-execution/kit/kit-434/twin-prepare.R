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
    seed <- as.integer(Sys.getenv("K434_TWIN_SEED"))
    if (is.na(seed)) stop("K434_TWIN_SEED is not an integer", call. = FALSE)
    pd <- file.path(.k434_kit, "kit-434", "twin-params")
    p <- twinReadParams(file.path(pd, "twin-params.tsv"), file.path(pd, "twin-absent-hist.tsv"))
    sim <- twinSimulate(seed, p, twinReadLayout(file.path(pd, "twin-layout.tsv")))
    w <- twinWrite(sim, work_dir, environment(prepareInputs), p, unit_id = "tmt_tech-full", dataset_id = "tmt_tech")
    TWIN_STATE$truth <- w$truth
    TWIN_STATE$keys <- sim$acc
    dir.create(dirname(.k434_keys_file), recursive = TRUE, showWarnings = FALSE)
    writeLines(sim$acc, .k434_keys_file)
    writeLines(c(sprintf("seed\t%d", seed), sprintf("n_features\t%d", sim$n_features), sprintf("n_ups\t%d", sum(sim$ups)),
                 sprintf("n_null\t%d", sum(!sim$ups)), sprintf("absent_pairs_share\t%.6f", mean(is.na(sim$y)))),
               file.path(work_dir, "twin-draw.tsv"))
    list(units = list("tmt_tech-full" = w$unit),
         features = data.frame(assay = "all", feature_id = sim$acc, stringsAsFactors = FALSE),
         counts = data.frame(item = c("seed", "n_features"), value = c(seed, sim$n_features)),
         fasta = list(path = w$unit$files$fasta, source = "simulated", n_ups = sum(sim$ups), n_missing = 0L, missing = character()),
         record = w$record)
}
buildTruth <- function(data_dir, ...) {
    if (is.null(TWIN_STATE$truth)) stop("the twin truth is built by prepareInputs in the same process", call. = FALSE)
    TWIN_STATE$truth
}
currentState <- function() NULL
universeKeys <- function(state) TWIN_STATE$keys %||% readLines(.k434_keys_file)
