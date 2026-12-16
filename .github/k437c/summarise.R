# KIT-437 Series C: the measurement tables (new code, base R only; no patient-level data is read or written).
#   Rscript summarise.R unit    --res <result dir> --out <dir>                        (in each run job: one row per unit and one per step)
#   Rscript summarise.R summary --in <dir of the jobs' artifacts> --out <dir> --mode lifecycle|counted
# Measures per unit (the unit is one R process, a child of the driver): the child's VmHWM (the maximum over the unit's steps), the process-tree
# peak (resident memory of the driver and the child, sampled at 1 s, the rows labelled with the unit's steps), and the wall (the sum of the unit's
# step walls without the spacing of online calls). The "setup" context (the UniProt annotation cache, built once in the driver) is not a unit.
args <- commandArgs(trailingOnly = TRUE)
mode <- args[[1L]]
opt <- function(name, default = NA_character_) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[[i + 1L]] }
rd <- function(f) if (file.exists(f)) utils::read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA") else NULL
wr <- function(x, f) utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
rng <- function(x, f) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
size_of <- function(kind, n) ifelse(kind == "all", "all", as.character(2L * as.integer(n)))
UNIT_FILES <- c("runner.txt", "units.tsv", "units-status.tsv", "unfinished-units.txt", "driver-exit.txt", "input-hashes.tsv", "unit-design.tsv",
    "step0/step0-checks.tsv", "step0/analysis-set-counts.tsv", "step0/features-per-view.tsv", "step0/all-set-counts.tsv", "step0/all-set-cross.tsv",
    "measurement/measurement-unit.tsv", "measurement/measurement-steps.tsv")

if (mode == "unit") {
    res <- opt("res"); out <- opt("out"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
    units <- rd(file.path(res, "units.tsv")); status <- rd(file.path(res, "units-status.tsv")); design <- rd(file.path(res, "unit-design.tsv"))
    steps <- rd(file.path(res, "measure", "steps.tsv")); tree <- rd(file.path(res, "measure", "tree.tsv"))
    if (is.null(steps)) steps <- data.frame(job = character(), context = character(), step = character(), status = character(), wall_s_excl_spacing = numeric(), wall_s_total = numeric(), vmhwm_mib = numeric())
    rows <- lapply(seq_len(nrow(units)), function(i) {
        u <- units$unit[[i]]
        st <- steps[steps$context == u, , drop = FALSE]
        tr <- if (is.null(tree)) NULL else tree[startsWith(as.character(tree$label), paste0(u, "|")), , drop = FALSE]
        ds <- if (is.null(design)) NULL else design[design$unit == u, , drop = FALSE]
        s <- if (is.null(status)) NULL else status$status[status$unit == u]
        data.frame(job = if (nrow(steps)) steps$job[[1L]] else NA_character_, unit = u, ome = units$omes[[i]], kind = units$kind[[i]],
            size = size_of(units$kind[[i]], units$n[[i]]), repeat_no = suppressWarnings(as.integer(sub("^.*-r([0-9]+)$", "\\1", u))), limit_s = units$limit_s[[i]],
            n_samples = if (!is.null(ds) && nrow(ds)) ds$n_samples[[1L]] else NA_integer_, group1 = if (!is.null(ds) && nrow(ds)) ds$group1[[1L]] else NA_character_,
            n1 = if (!is.null(ds) && nrow(ds)) ds$n1[[1L]] else NA_integer_, n2 = if (!is.null(ds) && nrow(ds)) ds$n2[[1L]] else NA_integer_,
            status = if (length(s)) s[[length(s)]] else "no_status", steps_run = nrow(st),
            last_step = if (nrow(st)) st$step[[nrow(st)]] else NA_character_, last_step_status = if (nrow(st)) st$status[[nrow(st)]] else NA_character_,
            vmhwm_max_mib = if (nrow(st)) max(st$vmhwm_mib, na.rm = TRUE) else NA_real_,
            tree_peak_mib = if (!is.null(tr) && nrow(tr)) max(tr$tree_rss_mib, na.rm = TRUE) else NA_real_,
            wall_s = if (nrow(st)) sum(st$wall_s_excl_spacing, na.rm = TRUE) else NA_real_, wall_s_incl_spacing = if (nrow(st)) sum(st$wall_s_total, na.rm = TRUE) else NA_real_,
            stringsAsFactors = FALSE)
    })
    wr(do.call(rbind, rows), file.path(out, "measurement-unit.tsv"))
    keep <- steps[steps$context %in% units$unit, intersect(c("job", "context", "step", "status", "wall_s_total", "spacing_s", "wall_s_excl_spacing", "vmhwm_mib", "vmrss_mib", "gc_max_used_mib"), names(steps)), drop = FALSE]
    wr(keep, file.path(out, "measurement-steps.tsv"))
    cat("measurement rows:", length(rows), "units,", nrow(keep), "steps\n")
} else if (mode == "summary") {
    inp <- opt("in"); out <- opt("out"); run_mode <- opt("mode"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
    jobs <- list.dirs(inp, recursive = FALSE, full.names = TRUE); jobs <- jobs[startsWith(basename(jobs), "k437c-")]
    if (!length(jobs)) stop("no job artifacts")
    kv <- function(f) { l <- if (file.exists(f)) readLines(f) else character(); stats::setNames(sub("^[^:]*:[ ]*", "", l), sub(":.*$", "", l)) }
    meas <- list(); hosts <- list(); lic <- list(); step0 <- list()
    for (d in jobs) {
        m <- rd(file.path(d, "measurement", "measurement-unit.tsv")); r <- kv(file.path(d, "runner.txt"))
        files <- list.files(d, recursive = TRUE, all.files = TRUE)
        lic[[length(lic) + 1L]] <- data.frame(job = sub("^k437c-", "", basename(d)), file = files, allowed = files %in% UNIT_FILES, stringsAsFactors = FALSE)
        if (is.null(m)) next
        h <- data.frame(job = sub("^k437c-", "", basename(d)), image = r[["image"]], vcpu = r[["vcpu"]], mem_total_kb = r[["mem_total_kb"]], cpu_model = r[["cpu_model"]], r_version = r[["R"]], commit = r[["commit"]], stringsAsFactors = FALSE)
        hosts[[length(hosts) + 1L]] <- h
        meas[[length(meas) + 1L]] <- cbind(m[, setdiff(names(m), "job")], job = h$job, cpu_model = h$cpu_model, stringsAsFactors = FALSE)
        step0[[length(step0) + 1L]] <- vapply(c("all-set-counts.tsv", "all-set-cross.tsv", "analysis-set-counts.tsv", "features-per-view.tsv", "input-hashes.tsv"), function(f) if (file.exists(file.path(d, "step0", f))) paste(readLines(file.path(d, "step0", f)), collapse = "\n") else if (file.exists(file.path(d, f))) paste(readLines(file.path(d, f)), collapse = "\n") else NA_character_, "")
    }
    meas <- do.call(rbind, meas); hosts <- do.call(rbind, hosts); lic <- do.call(rbind, lic)
    wr(meas, file.path(out, "measurement.tsv")); wr(hosts, file.path(out, "hosts.tsv")); wr(lic, file.path(out, "artifact-files.tsv"))
    # the step-0 tables are the same in every job (the same input bytes): one copy, and whether the jobs agree
    first <- jobs[[1L]]
    for (f in c("all-set-counts.tsv", "all-set-cross.tsv", "analysis-set-counts.tsv", "features-per-view.tsv")) if (file.exists(file.path(first, "step0", f))) file.copy(file.path(first, "step0", f), file.path(out, f), overwrite = TRUE)
    if (file.exists(file.path(first, "input-hashes.tsv"))) file.copy(file.path(first, "input-hashes.tsv"), file.path(out, "input-hashes.tsv"), overwrite = TRUE)
    agree <- length(unique(vapply(step0, function(x) paste(x, collapse = "|"), ""))) == 1L
    writeLines(paste("step-0 tables identical in every job:", agree), file.path(out, "step0-agreement.txt"))
    # per ome and size: every repeat is a row of measurement.tsv; here the median and the range over the completed repeats
    key <- paste(meas$ome, meas$size, sep = "|")
    by <- lapply(unique(key), function(k) {
        x <- meas[key == k, , drop = FALSE]; ok <- x[x$status == "completed", , drop = FALSE]
        data.frame(ome = x$ome[[1L]], size = x$size[[1L]], n_samples = paste(sort(unique(x$n_samples)), collapse = ";"), repeats = nrow(x), completed = nrow(ok),
            not_completed = paste(sort(unique(x$status[x$status != "completed"])), collapse = ";"),
            vmhwm_median_mib = med(ok$vmhwm_max_mib), vmhwm_min_mib = rng(ok$vmhwm_max_mib, min), vmhwm_max_mib = rng(ok$vmhwm_max_mib, max),
            tree_median_mib = med(ok$tree_peak_mib), tree_min_mib = rng(ok$tree_peak_mib, min), tree_max_mib = rng(ok$tree_peak_mib, max),
            wall_median_s = med(ok$wall_s), wall_min_s = rng(ok$wall_s, min), wall_max_s = rng(ok$wall_s, max),
            cpu_models = length(unique(x$cpu_model)), stringsAsFactors = FALSE)
    })
    by <- do.call(rbind, by)
    by <- by[order(match(by$ome, c("proteomics", "transcriptomics", "lipidomics", "metabolomics")), match(by$size, c("12", "24", "48", "100", "all"))), ]
    wr(by, file.path(out, "by-size.tsv"))
    if (run_mode == "lifecycle") {
        g <- function(gate, ok, detail) data.frame(gate = gate, result = if (isTRUE(ok)) "PASS" else "FAIL", detail = detail, stringsAsFactors = FALSE)
        u <- function(id) meas[meas$unit == id, , drop = FALSE]
        full <- meas[meas$unit != "l6-proteomics-all-60s", , drop = FALSE]
        has_rows <- !is.na(full$vmhwm_max_mib) & !is.na(full$tree_peak_mib) & !is.na(full$wall_s)
        omes <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
        a_ok <- vapply(omes, function(o) { x <- u(paste0("l6-", o, "-all")); nrow(x) == 1L && x$status == "completed" && identical(x$group1, "COVID") && x$n1 >= 10L && x$n2 >= 10L }, NA)
        h_ok <- vapply(omes, function(o) { x <- u(paste0("l6-", o, "-100")); nrow(x) == 1L && x$n_samples == 100L && x$n1 == 50L && x$n2 == 50L }, NA)
        p12 <- u("l6-proteomics-12"); lim <- u("l6-proteomics-all-60s")
        ac <- rd(file.path(out, "all-set-counts.tsv"))
        res <- rbind(
            g("every unit completed with a VmHWM, a tree peak and a wall (all but the 60 s unit)", nrow(full) == 9L && all(full$status == "completed") && all(has_rows), paste(sum(full$status == "completed"), "of", nrow(full), "completed")),
            g("(i) proteomics size 12 completed with 12 samples", nrow(p12) == 1L && p12$status == "completed" && p12$n_samples == 12L, if (nrow(p12)) p12$status else "no row"),
            g("(ii) the all set completed for the four omes with the COVID against non-COVID design", all(a_ok), paste(names(a_ok), a_ok, collapse = "; ")),
            g("(iii) n = 100 returns 100 patients, 50 per group, for the four omes", all(h_ok), paste(names(h_ok), h_ok, collapse = "; ")),
            g("(v) proteomics all with a 60 s limit is recorded stopped: time limit", nrow(lim) == 1L && lim$status == "stopped: time limit", if (nrow(lim)) lim$status else "no row"),
            g("the artifact holds only the listed files", all(lic$allowed), paste(sum(!lic$allowed), "unlisted file(s)")),
            g("the all-set count table has four omes, each with at least 10 per group", !is.null(ac) && nrow(ac) == 4L && all(ac$valid), if (is.null(ac)) "missing" else paste(ac$ome, ac$covid, ac$noncovid, sep = "=", collapse = "; ")))
        wr(res, file.path(out, "l6-gates.tsv"))
    }
    cat("by-size:\n"); print(by, row.names = FALSE)
} else stop("mode must be unit or summary")
