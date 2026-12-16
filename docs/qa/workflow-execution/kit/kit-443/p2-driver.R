# KIT-443 P2 (R10-01, R433-01, K443P-04, K443P-09, K443P-10): the runner-side driver of the sepsis S. aureus BPH2900
# transcriptomics and metabolomics per-omic analyses and their integration inputs. Runs on a GitHub runner only (run-tests
# `scripts`), from the package root after the package under test is installed.
#
# It does NOT read, fetch or touch the DIA proteomics data: that is the laptop step (VAL-1065, VAL-1078).
#
# What it does, in one process (the in-process branch: workflow workers do not inherit R options, so nothing here is handed to one):
#   1. sets options(MultiScholaR.reference_mapping = TRUE) itself, before the module starts (R10-01);
#   2. transcriptomics: counts import, then ONE mapping action through the import panel's own button (the strain FASTA mapped
#      to UP000008816 by DIAMOND at the pin of inst/extdata/diamond-pin.tsv, then the GFF3 matched to it, one pair, R433-01),
#      design from the BPA CKAN table (VAL-755 applied) with the batch `day1`..`day6`, formula `~ 0 + group + batch`,
#      QC, normalisation, DA, RUVIII export, Summary save; then the integration input is written by trxWriteIntegrationInput in this
#      same process;
#   3. metabolomics: the two MAF assays (GC-MS, LC-MS; the metabolights_maf reader; internal standards by the table's own flag),
#      design from the CKAN table, QC, ITSD, normalisation, DA, then writeOmicsIntegrationInput in this process;
#   4. the instrument gate: the residual degrees of freedom the DA recorded (`da_residual_df`) equal the expected value (4 for
#      RNA: 11 - 7; the laptop's proteomics gate is 5: 12 - 7). A numeric batch column gives 8 and is an instrument FAIL;
#   5. the checks (checks.tsv): the integration features carry reference_accession_used, map_status and one reference_upid
#      UP000008816; one mapping pair in the log; the mapping record's sha256; the manifests' biological-sample column; every
#      output file's sha256 (outputs-sha256.tsv); a sample-match.tsv (omic view, run, biological sample `<medium>_<n>`).
#
# Usage: Rscript p2-driver.R <out_dir> [--mode fixture|real] [--omics rna,metab] [--batch day|numeric]
#        [--negative-control] [--expected-df-rna 4] [--design-table <p0-design-bph2900.tsv>] [--type-rna transcriptomics-hiseq] [--type-gc metabolomics-gcms]
#        [--type-lc metabolomics-lcms] [--strain BPH2900] [--maf-format metabolights_maf] [--is-pattern <regex>] [--maf-gc <url>|<sha256>] [--maf-lc <url>|<sha256>]
#   fixture: small synthetic inputs in the sepsis shape (11 RNA samples: 6 RPMI + 5 Sera, Sera_4 absent; 12 per MAF assay;
#            6 preparation days); the public strain FASTA is cut to 300 entries (PXD020791, sha256 checked).
#   real:    the public deposits by their MANIFEST sha256 (GEO count table and GFF, PXD020791 FASTA, the MAFs given by --maf-*),
#            the design from --design-table. NOT run before the BIND (P2 itself).
#   real run (BIND; the MAF rows are data/benchmark/public/MANIFEST.tsv, run 49927885240 of P0): the MAFs hold the samples of all five
#   strains, so the driver keeps the annotation columns and the strain's 12 runs of the CKAN design before importing. The MAFs have
#   no `metabolite` and no `is_internal_standard` column (P0 output): the import format and the internal-standard pattern of the real
#   run (`--maf-format`, `--is-pattern`) are fixed by the coordinator at the BIND; the fixture uses the flag-column reader.
#   --negative-control: the RNA run up to the DA; passes (exit 0) only if the gate FIRES. Finding of the dry runs (49927243544,
#            49930857043): with the batch NOT in the model the gate fires (residual_df 9 against 4); numeric batch labels do NOT fire it in
#            transcriptomics, because the app turns the batch column into a factor (ruvBatchFactorDesign), so `--batch numeric` gives 4 and is NOT a bad design. The control is `--negative-control` alone (batch left out of the model; expected gate FIRE, formula ~ 0 + group).
# Exit status 0 when every check passes (with --negative-control: when the gate fired); otherwise 1.

argv <- commandArgs(trailingOnly = TRUE)
opt <- list(mode = "fixture", omics = "rna,metab", batch = "day", negative_control = FALSE,
    expected_df_rna = "4", design_table = NA_character_, type_rna = "transcriptomics-hiseq", type_gc = "metabolomics-gcms", type_lc = "metabolomics-lcms", strain = "BPH2900",
    maf_format = "metabolights_maf", is_pattern = NA_character_,
    maf_gc = NA_character_, maf_lc = NA_character_)
out_dir <- if (length(argv)) argv[[1L]] else "p2-out"
i <- 2L
while (i <= length(argv)) {
    if (identical(argv[[i]], "--negative-control")) { opt$negative_control <- TRUE; i <- i + 1L; next }
    opt[[gsub("-", "_", sub("^--", "", argv[[i]]))]] <- argv[[i + 1L]]
    i <- i + 2L
}
omics <- strsplit(opt$omics, ",", fixed = TRUE)[[1L]]
stopifnot(opt$mode %in% c("fixture", "real"), opt$batch %in% c("day", "numeric"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_dir <- normalizePath(out_dir)
work <- tempfile("p2-"); dir.create(work)
suppressPackageStartupMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
`%||%` <- function(a, b) if (is.null(a)) b else a
steps_log <- file.path(out_dir, "steps.log")
say <- function(...) { line <- paste0(format(Sys.time(), "%H:%M:%S "), sprintf(...)); cat(line, "\n"); cat(line, "\n", file = steps_log, append = TRUE) }
checks <- list()
note <- function(name, ok, detail = "") {
    checks[[length(checks) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail)[[1L]], stringsAsFactors = FALSE)
    say("%s %s %s", if (isTRUE(ok)) "PASS" else "FAIL", name, detail)
}
sha <- function(path) digest::digest(file = path, algo = "sha256")

# R10-01: the option is set by the driver, in this process, before anything of the package runs
options(MultiScholaR.reference_mapping = TRUE)
note("option_set_by_driver", isTRUE(getOption("MultiScholaR.reference_mapping")), "MultiScholaR.reference_mapping = TRUE in the driver process")

# --- constants: the public inputs (data/benchmark/public/MANIFEST.tsv rows 141 to 144) -----------------------------------------
GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835/suppl/"
SRC <- list(
    counts = list(url = paste0(GEO, "GSE152835_gene_counts.txt.gz"), sha256 = "c19dc404431d415abf8b06edcb66a897a9128c528940b9174df06d6411013ad1"),
    gff = list(url = paste0(GEO, "GSE152835_GCF_900620235.1_BPH2900_genomic.gff.gz"), sha256 = "46f5b166e1d3d572cda14fd4b268c9254a6c1f3eb461f99e05aa5e7f0df5920b"),
    fasta = list(url = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07/PXD020791/BPA_SEP_BPH2900_Contaminants.fasta",
        sha256 = "0ab6a83cd0f15bb201c807df28a85088fd0860fbea1dfdcc6b1e81dc4b8b9abe"))
UPID <- "UP000008816"
# VAL-755: run 50480 is Sera_5 and 50481 is Sera_6 (Sera_4, run 50479, is the missing RNA sample)
VAL755 <- c(`50480` = "5", `50481` = "6")
# a transport timeout is retried (dry run 49934223639: one PRIDE FTP SSL timeout, no result); the sha256 check is not relaxed
download_retry <- function(url, dest, tries = 4L) {
    for (i in seq_len(tries)) {
        res <- tryCatch(curl::curl_download(url, dest, quiet = TRUE, handle = curl::new_handle(connecttimeout = 60, timeout = 600)), error = function(e) e)
        if (!inherits(res, "error")) return(invisible(dest))
        say("download attempt %d of %d failed: %s", i, tries, conditionMessage(res)); Sys.sleep(10 * i)
    }
    stop(res)
}
fetch_verified <- function(src, dest) {
    download_retry(src$url, dest)
    ok <- identical(sha(dest), src$sha256)
    note(paste0("source_sha256_", basename(dest)), ok, sprintf("%s bytes, sha256 %s", file.size(dest), sha(dest)))
    if (!ok) stop("sha256 of ", basename(dest), " differs from the MANIFEST row")
    dest
}

# --- DIAMOND at the pin (as KIT-443 PRE-4's check) -----------------------------------------------------------------------------
setup_diamond <- function() {
    pin <- get("readDiamondPin", ns)(); pin <- pin[pin$platform == "linux", ]
    archive <- file.path(work, "diamond.tar.gz")
    download_retry(pin$archive_url, archive)
    note("diamond_archive_sha256", identical(sha(archive), pin$archive_sha256), pin$version)
    utils::untar(archive, exdir = file.path(work, "diamond"))
    exe <- file.path(work, "diamond", pin$executable_path); Sys.chmod(exe, "0755")
    Sys.setenv(MSR_DIAMOND = exe); get("resetDiamondCheck", ns)()
}

# --- the design: from the BPA CKAN table (p0-design-bph2900.tsv), VAL-755 applied ------------------------------------------------
medium_of <- function(x) {
    x <- tolower(x)
    ifelse(grepl("sera|serum", x), "Sera", ifelse(grepl("rpmi", x), "RPMI", NA_character_))
}
read_design <- function(path, type_pattern, val755 = FALSE) {
    d <- utils::read.delim(path, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
    d <- d[grepl(type_pattern, d$type, ignore.case = TRUE) & d$strain == opt$strain, , drop = FALSE]
    d$run <- sub(".*?([0-9]{4,}).*", "\\1", d$sample, perl = TRUE)
    d$group <- medium_of(d$growth_media)
    if (anyNA(d$group)) stop("unknown growth_media: ", paste(unique(d$growth_media[is.na(d$group)]), collapse = " | "))
    fix <- val755 & d$group == "Sera" & d$run %in% names(VAL755)
    changed <- fix & d$replicate != VAL755[d$run]
    d$replicate[fix] <- VAL755[d$run[fix]]
    say("design %s: %d records; VAL-755 changed %d replicate number(s)", type_pattern, nrow(d), sum(changed, na.rm = TRUE))
    d$rep <- as.integer(d$replicate)
    d$key <- paste0(d$group, "_", d$rep)
    d[order(d$group, d$rep), c("run", "group", "rep", "key"), drop = FALSE]
}
batch_label <- function(rep) if (identical(opt$batch, "numeric")) as.character(rep) else paste0("day", rep)

# --- fixtures (synthetic, in the sepsis shape) ------------------------------------------------------------------------------
fixture_design <- function() {
    rna_runs <- c(RPMI = 50470:50475, Sera = c(50476, 50477, 50478, 50480, 50481))
    rna_reps <- c(1:6, 1, 2, 3, 5, 6)
    rna <- data.frame(record_id = paste0("rec", seq_along(rna_runs)), type = "arp-transcriptomics-hiseq", sample = as.character(rna_runs),
        growth_media = rep(c("RPMI", "Pooled sera"), c(6, 5)), replicate = as.character(rna_reps), stringsAsFactors = FALSE)
    gc <- data.frame(record_id = paste0("gc", 1:12), type = "arp-metabolomics-gcms", sample = as.character(60000 + 1:12),
        growth_media = rep(c("RPMI", "Pooled sera"), each = 6), replicate = as.character(rep(1:6, 2)), stringsAsFactors = FALSE)
    lc <- gc; lc$record_id <- paste0("lc", 1:12); lc$type <- "arp-metabolomics-lcms"
    d <- rbind(rna, gc, lc); d$strain <- "BPH2900"; d$license_id <- "CC-BY-4.0-AU"; d$private <- "False"
    d
}
fixture_maf <- function(path, runs, itsd, seed) {
    set.seed(seed)
    n <- 40L
    medium <- rep(c(0, 1), each = 6)
    base <- rnorm(n, 10, 1.5)
    values <- vapply(seq_along(runs), function(j) exp(base + rnorm(n, 0, 0.15) + 0.5 * medium[[j]] * (seq_len(n) %% 3 == 0)), numeric(n))
    maf <- data.frame(metabolite = sprintf("M%03d", seq_len(n)), metabolite_identification = sprintf("compound %d", seq_len(n)),
        database_identifier = NA_character_, chemical_formula = NA_character_, is_internal_standard = seq_len(n) %in% seq_len(itsd),
        stringsAsFactors = FALSE)
    maf <- cbind(maf, stats::setNames(as.data.frame(values), runs))
    utils::write.table(maf, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}
fixture_rna <- function(counts_path, fasta_path, gff_path, full_fasta) {
    # the first 300 strain entries of the public FASTA (PXD020791) and a GFF3 of 300 genes whose CDS name those proteins
    entries <- get("readStrainProteinFasta", ns)(full_fasta)
    classed <- get("classifyStrainHeaders", ns)(entries)$entries
    keep <- which(classed$selected)[seq_len(300L)]
    lines <- unlist(lapply(keep, function(k) c(paste0(">", entries$header[[k]]), entries$sequence[[k]])))
    writeLines(lines, fasta_path)
    accession <- classed$accession[keep]
    tags <- sprintf("FIX_%04d", seq_along(keep))
    writeLines(c("##gff-version 3", unlist(lapply(seq_along(tags), function(j) c(
        sprintf("NZ_X.1\tRefSeq\tgene\t%d\t%d\t.\t+\t.\tID=gene-%s;gbkey=Gene;gene_biotype=protein_coding;locus_tag=%s", j * 1000, j * 1000 + 299, tags[j], tags[j]),
        sprintf("NZ_X.1\tProtein Homology\tCDS\t%d\t%d\t.\t+\t0\tID=cds-%s;locus_tag=%s;protein_id=%s", j * 1000, j * 1000 + 299, accession[j], tags[j], accession[j]))))), gff_path)
    set.seed(20261217L)
    runs <- c(50470:50475, 50476, 50477, 50478, 50480, 50481)
    medium <- rep(c(0, 1), c(6, 5))
    base <- exp(rnorm(300L, 5, 1.2))
    effect <- ifelse(seq_len(300L) %% 7 == 0, 1.2, 0)
    mu <- outer(base, rep(1, length(runs))) * exp(outer(effect, medium))
    counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 12), nrow = 300L)
    table <- data.frame(GeneID = tags, GeneName = tags, counts, check.names = FALSE, stringsAsFactors = FALSE)
    names(table)[-(1:2)] <- as.character(runs)
    utils::write.table(table, counts_path, sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(counts_path)
}
real_maf <- function(path, runs, out_path) {
    # the MetaboLights MAFs of MTBLS1898 hold the samples of all five strains (60 columns): keep the non-sample columns and the strain's runs
    header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
    number <- ifelse(grepl("[0-9]{4,}", header), sub(".*?([0-9]{4,}).*", "\\1", header, perl = TRUE), NA_character_)
    keep <- which(is.na(number) | number %in% runs)
    t <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "", colClasses = "character", na.strings = character())
    utils::write.table(t[keep], out_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    say("MAF %s: %d of %d columns kept (%d sample columns of the strain)", basename(path), length(keep), length(header), sum(number[keep] %in% runs, na.rm = TRUE))
    out_path
}
real_counts <- function(gz_path, out_path, design_rna) {
    t <- utils::read.delim(gzfile(gz_path), check.names = FALSE, stringsAsFactors = FALSE)
    say("GEO count table: %d rows; columns: %s", nrow(t), paste(names(t), collapse = " | "))
    run <- sub(".*?([0-9]{4,}).*", "\\1", names(t), perl = TRUE)
    use <- which(run %in% design_rna$run)
    if (length(use) != nrow(design_rna)) stop(sprintf("the count table has %d of the %d CKAN RNA samples", length(use), nrow(design_rna)))
    out <- data.frame(GeneID = as.character(t[[1L]]), GeneName = as.character(t[[1L]]), t[use], check.names = FALSE, stringsAsFactors = FALSE)
    names(out)[-(1:2)] <- run[use]
    utils::write.table(out, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
    out_path
}

# --- the shiny drivers (the 2026-12-08 sepsis drivers' machinery, on the package's own test helpers) --------------------------
load_helper <- function(file, names, envir) {
    for (e in as.list(parse(file, keep.source = FALSE))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-")) && as.character(e[[2L]])[[1L]] %in% names) eval(e, envir)
    }
}
HENV <- new.env(parent = ns)
load_helper("tests/testthat/helper-gui-entry.R", "guiEntryInstallBrowserDouble", HENV)
load_helper("tests/testthat/helper-workflow-omics-residency.R", "omicsUiInputDefaults", HENV)
install_doubles <- function(log) {
    fenv <- new.env(parent = HENV); fenv$log <- log
    b <- body(HENV$guiEntryInstallBrowserDouble)
    for (k in 2:length(b)) {
        e <- b[[k]]
        if (is.call(e) && any(grepl("local_mocked_bindings|getNamespaceImports|imported", deparse(e)))) next
        eval(e, fenv)
    }
    bindings <- fenv$bindings
    put <- function(where, name, fn) if (exists(name, envir = where, inherits = FALSE)) {
        unlockBinding(name, where); assign(name, fn, envir = where); lockBinding(name, where)
    }
    shns <- asNamespace("shiny"); imp <- parent.env(ns)
    for (n in names(bindings)) { put(shns, n, bindings[[n]]); put(imp, n, bindings[[n]]) }
    if ("package:shiny" %in% search()) for (n in names(bindings)) put(as.environment("package:shiny"), n, bindings[[n]])
}

drive_module <- function(spec) {
    root <- file.path(work, spec$name); dir.create(root, recursive = TRUE)
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true", http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
        HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "")
    withr::local_options(warn = 1, MultiScholaR.ruv_design_panel = TRUE)  # as MULTISCHOLAR_TEST_FEATURES=1 sets it (the owner's app)
    withr::local_seed(20261217L)
    project_dirs <- suppressMessages(setupDirectories(base_dir = file.path(root, "project"), omic_types = spec$omic, label = NULL,
        force = TRUE, reuse_existing = TRUE))
    old <- get0("project_dirs", envir = globalenv(), inherits = FALSE)
    assign("project_dirs", project_dirs, envir = globalenv())
    on.exit(if (is.null(old)) rm("project_dirs", envir = globalenv()) else assign("project_dirs", old, envir = globalenv()), add = TRUE)
    LOG <- new.env(parent = emptyenv()); LOG$updates <- list(); LOG$notes <- list(); LOG$modals <- integer(); LOG$choices <- list()
    install_doubles(LOG)
    SCRATCH <- file.path(root, "inputs"); dir.create(SCRATCH, showWarnings = FALSE)
    drop <- shiny::onUnhandledError(function(e) {
        say("UNHANDLED app error: %s | call %s", conditionMessage(e), paste(deparse(conditionCall(e), nlines = 1L), collapse = " "))
        st <- tryCatch(utils::capture.output(shiny::printStackTrace(e, full = TRUE), type = "message"), error = function(x) conditionMessage(x))
        cat(c("---- stack ----", st, "---- end ----"), sep = "\n", file = steps_log, append = TRUE)
    })
    on.exit(drop(), add = TRUE)
    shiny::testServer(spec$server, args = list(id = spec$id, project_dirs = project_dirs, omic_type = spec$omic, experiment_label = spec$name), {
        DROOT <- session$rootScope(); DPFX <- paste0(spec$id, "-")
        DAPPLY <- function() for (n in seq_len(50L)) {
            if (!length(LOG$updates)) return(invisible())
            pending <- LOG$updates; LOG$updates <- list()
            values <- stats::setNames(lapply(pending, `[[`, "value"), vapply(pending, `[[`, "", "id"))
            do.call(DROOT$setInputs, values[!duplicated(names(values), fromLast = TRUE)])
        }
        A <- list(
            set = function(values) { names(values) <- paste0(DPFX, names(values)); do.call(DROOT$setInputs, values); DAPPLY() },
            defaults = function(ui_fn, id) {
                v <- HENV$omicsUiInputDefaults(ui_fn(id))
                if (length(v)) { names(v) <- paste0(DPFX, names(v)); do.call(DROOT$setInputs, v); DAPPLY() }
            },
            upload = function(id, path) {
                copy <- file.path(SCRATCH, basename(path)); file.copy(path, copy, overwrite = TRUE)
                v <- stats::setNames(list(data.frame(name = basename(path), size = file.size(copy), type = "", datapath = copy, stringsAsFactors = FALSE)), paste0(DPFX, id))
                do.call(DROOT$setInputs, v); DAPPLY()
            },
            choices = function(id) LOG$choices[[paste0(DPFX, id)]] %||% character(),
            manager = function() shiny::isolate(workflow_data$state_manager),
            wf = workflow_data, paths = project_dirs, log = LOG)
        A$describe <- function(step) {
            session$flushReact()
            m <- A$manager(); head <- tryCatch(shiny::isolate(m$current_state), error = function(e) NULL) %||% "<none>"
            notes <- vapply(LOG$notes, function(n) paste0("[", n$type %||% "", "] ", gsub("\\s+", " ", gsub("<[^>]+>", " ", n$message))), ""); LOG$notes <- list()
            say("STEP %s -> head %s; notes: %s", step, head, if (length(notes)) paste(substr(notes, 1, 500), collapse = " || ") else "none")
        }
        A$run <- function(id, tab, fn) {
            A$set(stats::setNames(list(tab), spec$tabs))
            t0 <- Sys.time()
            r <- tryCatch({ fn(A); NULL }, error = function(e) e)
            if (!is.null(r)) { say("STEP %s ERROR: %s | call %s", id, conditionMessage(r), paste(deparse(conditionCall(r), nlines = 2L), collapse = " ")); note(paste0("step_", id), FALSE, conditionMessage(r)) }
            A$describe(id); say("   %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs")))
            invisible(is.null(r))
        }
        spec$steps(A)
        tryCatch(shiny::isolate(get("closeDIAStateAdapter", ns)(workflow_data$state_manager)), error = function(e) say("(close adapter: %s)", conditionMessage(e)))
    })
    invisible(TRUE)
}

# the design builder: factors, metadata per group with the corrected replicate numbers, the preparation-day batch, contrast, formula
design_steps <- function(A, des, formula, contrast = c("Sera", "RPMI")) {
    bn <- function(n) paste0("design-builder-", n)
    runs <- A$choices("design-builder-selected_runs")
    k <- sub(".*?([0-9]{4,}).*", "\\1", runs, perl = TRUE)
    DES <- data.frame(sample = runs, group = des$group[match(k, des$run)], rep = des$rep[match(k, des$run)], stringsAsFactors = FALSE)
    say("runs offered by the design builder (%d): %s", length(runs), paste(runs, collapse = ", "))
    say("run -> group, replicate: %s", paste(k, DES$group, DES$rep, sep = ":", collapse = ", "))
    if (anyNA(DES$group)) stop("runs without a CKAN record: ", paste(runs[is.na(DES$group)], collapse = ", "))
    groups <- unique(DES$group)
    for (g in seq_along(groups)) { A$set(stats::setNames(list(groups[[g]]), bn("new_factor"))); A$set(stats::setNames(list(g), bn("add_factor"))) }
    clicks <- 0L
    assign_group <- function(samples, group, start) {
        A$set(stats::setNames(list(samples, group, "", "", as.integer(start)), bn(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
        clicks <<- clicks + 1L
        A$set(stats::setNames(list(clicks), bn("assign_metadata")))
    }
    for (g in groups) assign_group(DES$sample[DES$group == g], g, 1L)
    # VAL-755: runs whose replicate number differs from the builder's 1..n sequence are re-assigned one by one
    sequence <- stats::ave(seq_along(DES$sample), DES$group, FUN = seq_along)
    for (j in which(DES$rep != sequence)) { assign_group(DES$sample[[j]], DES$group[[j]], DES$rep[[j]]); say("   VAL-755 reassigned %s -> %s replicate %d", DES$sample[[j]], DES$group[[j]], DES$rep[[j]]) }
    batches <- 0L
    for (r in sort(unique(DES$rep))) {
        A$set(stats::setNames(list(DES$sample[DES$rep == r], batch_label(r)), bn(c("selected_runs", "batch_value"))))
        batches <- batches + 1L
        A$set(stats::setNames(list(batches), bn("assign_batch")))
    }
    A$set(stats::setNames(list(contrast[[1L]], contrast[[2L]], formula), bn(c("contrast_group1", "contrast_group2", "formula_string"))))
    A$set(stats::setNames(list(1L), bn("add_contrast")))
    A$set(stats::setNames(list(1L), bn("save_results")))
    DES
}

# the gate: the DA record's residual degrees of freedom and formula
da_gate <- function(A, omic, expected_df, expected_formula = NULL) {
    record <- tryCatch(shiny::isolate(get("buildWorkflowAnalysisRecord", ns)(A$manager())), error = function(e) { say("record failed: %s", conditionMessage(e)); NULL })
    model <- record$analyses$differential_abundance$model
    entries <- get("daResidualDfEntries", ns)(model)
    df <- vapply(entries, function(e) as.integer(e$residual_df %||% NA_integer_), integer(1))
    formula <- model$formula_used %||% NA_character_
    if (!length(df)) {
        say("da_gate %s: the DA record holds no residual_df entry", omic)
        return(list(gate = data.frame(), ok = FALSE))
    }
    gate <- data.frame(omic = omic, assay = names(df), formula_used = paste(unlist(formula), collapse = " ; "),
        residual_df = unname(df), expected = if (is.na(expected_df)) NA_integer_ else as.integer(expected_df), stringsAsFactors = FALSE)
    gate$pass <- if (is.na(expected_df)) NA else gate$residual_df == as.integer(expected_df)
    utils::write.table(gate, file.path(out_dir, sprintf("gate-%s.tsv", omic)), sep = "\t", quote = FALSE, row.names = FALSE)
    print(gate, row.names = FALSE)
    formula_ok <- is.null(expected_formula) || identical(gsub("\\s+", "", paste(unlist(formula), collapse = "")), gsub("\\s+", "", expected_formula))
    note(paste0("formula_realised_", omic), formula_ok, paste(unlist(formula), collapse = " ; "))
    list(gate = gate, ok = nrow(gate) > 0L && !is.na(expected_df) && all(gate$pass))
}

keyed_design <- function(type_pattern, val755) read_design(file.path(out_dir, "design-table-used.tsv"), type_pattern, val755 = val755)

# --- main -------------------------------------------------------------------------------------------------------------------
main <- function() {
    say("driver start: mode %s, omics %s, batch %s, negative control %s", opt$mode, opt$omics, opt$batch, opt$negative_control)
    say("package %s; R %s", as.character(utils::packageVersion("MultiScholaR")), R.version.string)
    if (identical(opt$mode, "fixture")) design_all <- fixture_design() else {
        if (is.na(opt$design_table)) stop("--design-table is required in real mode")
        design_all <- utils::read.delim(opt$design_table, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
    }
    design_file <- file.path(out_dir, "design-table-used.tsv")
    utils::write.table(design_all, design_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    note("design_table_sha256", TRUE, sha(design_file))
    result_integration <- list()

    if ("rna" %in% omics) {
        des <- read_design(design_file, opt$type_rna, val755 = TRUE)
        full_fasta <- fetch_verified(SRC$fasta, file.path(work, "PXD020791.fasta"))
        if (identical(opt$mode, "fixture")) {
            counts <- file.path(work, "counts.tsv"); fasta <- file.path(work, "strain-fixture.fasta"); gff <- file.path(work, "fixture.gff")
            fixture_rna(counts, fasta, gff, full_fasta)
        } else {
            fasta <- full_fasta
            gff <- fetch_verified(SRC$gff, file.path(work, basename(SRC$gff$url)))
            counts <- real_counts(fetch_verified(SRC$counts, file.path(work, basename(SRC$counts$url))), file.path(work, "counts.tsv"), des)
        }
        if (!opt$negative_control) setup_diamond()
        counter <- new.env(); counter$runReferenceMappingImport <- 0L; counter$runReferenceGenesImport <- 0L
        if (!opt$negative_control) for (fn in c("runReferenceMappingImport", "runReferenceGenesImport")) {
            traced <- tryCatch({ suppressMessages(trace(fn, tracer = substitute(assign(F, get(F, envir = E) + 1L, envir = E), list(F = fn, E = counter)),
                print = FALSE, where = ns)); TRUE }, error = function(e) { say("trace of %s failed: %s", fn, conditionMessage(e)); FALSE })
            if (!traced) counter[[fn]] <- NA_integer_
        }
        cfg <- get("omicGuiConfig", ns)("transcriptomics")
        UI <- function(fn, group = NULL) function(id) fn(id, if (is.null(group)) cfg else cfg[[group]])
        state <- new.env()
        steps <- function(A) {
            A$run("import", "import", function(A) {
                A$defaults(UI(get("mod_omic_import_ui", ns)), "import")
                A$upload("import-assay1_file_std", counts)
                A$set(list(`import-process_import` = 1L))
            })
            if (!opt$negative_control) A$run("mapping", "import", function(A) {
                # ONE mapping action (R433-01): the strain FASTA and the GFF3 together, the import panel's own button, once
                A$upload("import-refmap_annotation", gff)
                A$upload("import-refmap_strain_fasta", fasta)
                A$set(list(`import-refmap_reference` = UPID))
                state$clicks <- 1L
                A$set(list(`import-refmap_run` = 1L))
                m <- A$manager()
                genes <- tryCatch(get("readReferenceGenes", ns)(m), error = function(e) NULL)
                stored <- tryCatch(get("readReferenceMapping", ns)(m), error = function(e) NULL)
                note("gene_table_stored", !is.null(genes) && nrow(genes) > 0L, if (is.null(genes)) "none" else sprintf("%d genes", nrow(genes)))
                note("mapping_stored", !is.null(stored), if (is.null(stored)) "none" else sprintf("%d strain proteins", nrow(stored$mapping)))
                if (!is.null(stored)) {
                    utils::write.table(stored$record, file.path(out_dir, "mapping-record.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
                    state$mapping_sha256 <- stored$record$value[stored$record$field == "mapping_sha256"]
                    note("mapping_sha256_recorded", length(state$mapping_sha256) == 1L && !is.na(state$mapping_sha256), paste(state$mapping_sha256, collapse = ","))
                }
                if (!is.null(genes)) say("gene table: %s", paste(names(table(genes$map_status)), table(genes$map_status), collapse = " "))
            })
            A$run("design", "design", function(A) { state$des <- design_steps(A, des, "~ 0 + group + batch") })
            A$run("qc_filter", "qc", function(A) { A$defaults(get("mod_trx_qc_filter_ui", ns), "qc-filter"); A$set(list(`qc-filter-apply_filter` = 1L)) })
            A$run("qc_finalize", "qc", function(A) { A$defaults(UI(get("mod_omic_qc_finalize_ui", ns)), "qc-s4_finalize"); A$set(list(`qc-s4_finalize-finalize_qc` = 1L)) })
            A$run("norm", "norm", function(A) {
                A$defaults(UI(get("mod_omic_norm_ui", ns), "norm"), "norm")
                # transcriptomics takes the declared batch into the model through the RUV design option `batch_in_model`
                # (no removal of unwanted variation; the formula the DA realises is ~ 0 + group + batch): the dry run 49927243544
                # showed that the design builder's formula box alone leaves the DA at ~ 0 + group
                # negative control (VAL-54 correction of the mis-specified numeric-batch control): the batch is left OUT of the model,
                # so the DA realises ~ 0 + group (residual_df 9 against the expected 4) and the gate must FIRE
                if (!opt$negative_control) A$set(list(`norm-ruv_design` = "batch_in_model"))
                A$set(list(`norm-run_normalization` = 1L))
            })
            A$run("da", "de", function(A) { A$defaults(UI(get("mod_omic_da_ui", ns), "da"), "de"); A$set(list(`de-run_da_analysis` = 1L)) })
            g <- da_gate(A, "transcriptomics", as.integer(opt$expected_df_rna), if (opt$negative_control) "~ 0 + group" else "~ 0 + group + batch")
            state$gate <- g
            if (opt$negative_control) return(invisible())
            A$run("summary_ruviii", "summary", function(A) {
                A$defaults(UI(get("mod_omic_summary_ui", ns), "summary"), "summary")
                A$set(list(`summary-ruviii_m_source` = "group")); A$set(list(`summary-run_ruviii_export` = 1L))
            })
            A$run("summary_save", "summary", function(A) {
                A$set(list(`summary-experiment_label` = "sepsis_trx", `summary-description` = "KIT-443 P2 driver"))
                A$set(list(`summary-save_workflow_args` = 1L))
            })
            # R10-01: the integration input is written here, in this process, with the option set
            target <- file.path(out_dir, "integration", "transcriptomics")
            written <- tryCatch(get("trxWriteIntegrationInput", ns)(get("transcriptomicsDeclarationBinding", ns), A$manager(), target), error = function(e) e)
            note("rna_integration_input_written", isTRUE(as.vector(written)), if (inherits(written, "error")) conditionMessage(written) else "trxWriteIntegrationInput")
            state$target <- target
        }
        drive_module(list(name = "rna", omic = "transcriptomics", server = get("mod_transcriptomics_server", ns), id = "transcriptomics_workflow",
            tabs = "transcriptomics_tabs", steps = steps))
        if (opt$negative_control) {
            # passes only when the gate FIRED on the bad design
            gate <- state$gate
            note("negative_control_gate_fired", !is.null(gate) && nrow(gate$gate) > 0L && !gate$ok,
                if (is.null(gate)) "no gate result" else sprintf("EXPECTED: gate fires (batch not in the model, ~ 0 + group, residual_df 9 against %s); observed residual_df %s",
                    opt$expected_df_rna, paste(gate$gate$residual_df, collapse = ",")))
        } else {
            note("df_gate_rna", state$gate$ok, if (!is.null(state$gate)) paste(state$gate$gate$residual_df, collapse = ",") else "no gate result")
            counts_called <- vapply(c("runReferenceMappingImport", "runReferenceGenesImport"), function(f) counter[[f]], integer(1))
            utils::write.table(data.frame(action = names(counts_called), calls = unname(counts_called)), file.path(out_dir, "call-log.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
            note("one_mapping_pair", (all(is.na(counts_called)) && identical(state$clicks, 1L)) || all(counts_called == 1L, na.rm = TRUE) && !any(counts_called > 1L, na.rm = TRUE),
                paste(names(counts_called), counts_called, sep = "=", collapse = ", "))
            if (!is.null(state$target) && dir.exists(state$target)) {
                input <- tryCatch(get("readIntegrationInput", ns)(state$target), error = function(e) e)
                if (inherits(input, "error")) note("rna_integration_input_valid", FALSE, conditionMessage(input)) else {
                    f <- input$views[[1L]]$features
                    cols <- c("reference_accession_used", "map_status", "reference_upid")
                    note("rna_features_have_mapping_columns", all(cols %in% names(f)), paste(intersect(cols, names(f)), collapse = ","))
                    if (all(cols %in% names(f))) {
                        note("rna_reference_upid_filled", !anyNA(f$reference_upid) && all(f$reference_upid == UPID),
                            sprintf("%d features; reference_upid %s; map_status %s", nrow(f), paste(unique(f$reference_upid), collapse = "/"),
                                paste(names(table(f$map_status)), table(f$map_status), collapse = " ")))
                    }
                    keys <- keyed_design(opt$type_rna, TRUE)
                    bio <- as.character(input$samples[[input$manifest$biological_sample_column]])
                    run <- sub(".*?([0-9]{4,}).*", "\\1", as.character(input$samples[[input$manifest$sample_id_column]]), perl = TRUE)
                    note("rna_biological_sample_keys", identical(bio, keys$key[match(run, keys$run)]), paste(bio, collapse = ","))
                    result_integration$rna <- list(manifest = input$manifest, samples = input$samples, dir = state$target)
                }
            }
        }
    }

    if ("metab" %in% omics && !opt$negative_control) {
        design_gc <- read_design(design_file, opt$type_gc)
        design_lc <- read_design(design_file, opt$type_lc)
        if (identical(opt$mode, "fixture")) {
            gc_file <- fixture_maf(file.path(work, "m_gc_maf.tsv"), as.character(60000 + 1:12), 2L, 1L)
            lc_file <- fixture_maf(file.path(work, "m_lc_maf.tsv"), as.character(60000 + 1:12), 3L, 2L)
        } else {
            parse_src <- function(x) { p <- strsplit(x, "|", fixed = TRUE)[[1L]]; list(url = p[[1L]], sha256 = p[[2L]]) }
            gc_file <- real_maf(fetch_verified(parse_src(opt$maf_gc), file.path(work, basename(parse_src(opt$maf_gc)$url))), design_gc$run, file.path(work, "gc_maf_strain.tsv"))
            lc_file <- real_maf(fetch_verified(parse_src(opt$maf_lc), file.path(work, basename(parse_src(opt$maf_lc)$url))), design_lc$run, file.path(work, "lc_maf_strain.tsv"))
            note("derived_maf_sha256", TRUE, paste(sha(gc_file), sha(lc_file), sep = " / "))
        }
        des <- rbind(design_gc, design_lc[!design_lc$run %in% design_gc$run, ])
        cfg <- get("omicGuiConfig", ns)("metabolomics")
        ui <- function(name) get(paste0("mod_metab_", name, "_ui"), envir = ns)
        state <- new.env()
        steps <- function(A) {
            A$run("import", "import", function(A) {
                A$defaults(ui("import"), "import")
                A$set(list(`import-assay1_name` = "GC-MS", `import-vendor_format` = opt$maf_format))
                if (!is.na(opt$is_pattern)) A$set(list(`import-is_pattern` = opt$is_pattern))
                A$upload("import-assay1_file_std", gc_file)
                A$set(list(`import-assay2_name` = "LC-MS"))
                A$upload("import-assay2_file_std", lc_file)
                A$set(list(`import-sanitize_names` = FALSE))
                A$set(list(`import-process_import` = 1L))
            })
            A$run("design", "design", function(A) { state$des <- design_steps(A, des, "~ 0 + group + batch") })
            A$run("qc_intensity", "qc", function(A) { A$defaults(ui("qc_intensity"), "qc-intensity"); A$set(list(`qc-intensity-apply_filter` = 1L)) })
            A$run("qc_duplicates", "qc", function(A) {
                A$defaults(ui("qc_duplicates"), "qc-duplicates")
                A$set(list(`qc-duplicates-detect_duplicates` = 1L)); A$set(list(`qc-duplicates-resolve_duplicates` = 1L))
            })
            A$run("qc_itsd", "qc", function(A) { A$defaults(ui("qc_itsd"), "qc-itsd"); A$set(list(`qc-itsd-analyze_is` = 1L)) })
            A$run("qc_finalize", "qc", function(A) { A$defaults(ui("qc_s4"), "qc-s4_finalize"); A$set(list(`qc-s4_finalize-finalize_qc` = 1L)) })
            A$run("norm", "norm", function(A) {
                A$defaults(ui("norm"), "norm")
                A$set(list(`norm-run_normalization` = 1L))
                texts <- vapply(A$log$notes, function(n) gsub("\\s+", " ", n$message), "")
                used <- grep("Internal-standard normalisation used", texts, value = TRUE)
                say("ITSD notice: %s", paste(used, collapse = " || "))
                state$itsd_notice <- paste(used, collapse = " || ")
            })
            A$run("correlation", "norm", function(A) { A$set(list(`norm-apply_correlation_filter` = 1L)) })
            A$run("session_export", "norm", function(A) A$set(list(`norm-export_session` = 1L)))
            A$run("da_load", "de", function(A) A$set(list(`de-load_filtered_session` = 1L)))
            A$run("da", "de", function(A) {
                A$set(list(`de-formula_string` = "~ 0 + group + batch", `de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 0))
                A$set(list(`de-run_da_analysis` = 1L))
            })
            state$gate <- da_gate(A, "metabolomics", NA_integer_, "~ 0 + group + batch")
            target <- file.path(out_dir, "integration", "metabolomics")
            written <- tryCatch(get("writeOmicsIntegrationInput", ns)(get("metabolomicsDeclarationBinding", ns), A$manager(), target), error = function(e) e)
            note("metab_integration_input_written", isTRUE(as.vector(written)), if (inherits(written, "error")) conditionMessage(written) else "writeOmicsIntegrationInput")
            state$target <- target
        }
        drive_module(list(name = "metab", omic = "metabolomics", server = get("mod_metabolomics_server", ns), id = "metabolomics_workflow",
            tabs = "metabolomics_tabs", steps = steps))
        if (!is.null(state$target) && dir.exists(state$target)) {
            input <- tryCatch(get("readIntegrationInput", ns)(state$target), error = function(e) e)
            if (inherits(input, "error")) note("metab_integration_input_valid", FALSE, conditionMessage(input)) else {
                note("metab_views", length(input$views) == 2L, paste(names(input$views), collapse = ","))
                keys <- keyed_design(opt$type_gc, FALSE)
                bio <- as.character(input$samples[[input$manifest$biological_sample_column]])
                run <- sub(".*?([0-9]{4,}).*", "\\1", as.character(input$samples[[input$manifest$sample_id_column]]), perl = TRUE)
                note("metab_biological_sample_keys", identical(bio, keys$key[match(run, keys$run)]), paste(bio, collapse = ","))
                # the standards are used and removed by the normalisation (the step's notice names them); the input holds none
                note("metab_internal_standards_used", grepl("used 2 \\(GC-MS\\) and 3 \\(LC-MS\\) rows", state$itsd_notice %||% "") || identical(opt$mode, "real"),
                    state$itsd_notice %||% "no notice")
                result_integration$metab <- list(manifest = input$manifest, samples = input$samples, dir = state$target)
            }
        }
    }

    # sample-match.tsv: the integration's own sample match table (omic view, run, biological sample `<medium>_<n>`)
    match_rows <- list()
    keyed <- list(rna = read_design(design_file, opt$type_rna, val755 = TRUE), metab = rbind(read_design(design_file, opt$type_gc), read_design(design_file, opt$type_lc)))
    for (name in names(result_integration)) {
        r <- result_integration[[name]]
        views <- vapply(r$manifest$views, function(v) v$name, "")
        runs <- as.character(r$samples[[r$manifest$sample_id_column]])
        k <- sub(".*?([0-9]{4,}).*", "\\1", runs, perl = TRUE)
        d <- keyed[[name]]
        for (v in views) match_rows[[length(match_rows) + 1L]] <- data.frame(omic = v, run = runs, biological_sample = d$key[match(k, d$run)], stringsAsFactors = FALSE)
    }
    if (length(match_rows)) {
        match_table <- do.call(rbind, match_rows)
        utils::write.table(match_table, file.path(out_dir, "sample-match.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        note("sample_match_complete", !anyNA(match_table$biological_sample), sprintf("%d rows", nrow(match_table)))
    }
    # every output file with its sha256 (the laptop checks them after the copy)
    files <- list.files(out_dir, recursive = TRUE)
    files <- files[!files %in% c("outputs-sha256.tsv", "checks.tsv", "steps.log")]
    if (length(files)) utils::write.table(data.frame(file = files, bytes = file.size(file.path(out_dir, files)),
        sha256 = vapply(file.path(out_dir, files), sha, ""), stringsAsFactors = FALSE), file.path(out_dir, "outputs-sha256.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    all <- do.call(rbind, checks)
    utils::write.table(all, file.path(out_dir, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    if (opt$negative_control) all$ok[all$check == "df_gate_rna"] <- TRUE
    ok <- all(all$ok)
    say("RESULT %s: %d of %d checks pass", if (ok) "PASS" else "FAIL", sum(all$ok), nrow(all))
    ok
}
result <- tryCatch(main(), error = function(e) {
    say("DRIVER ERROR: %s", conditionMessage(e))
    note("driver_completed", FALSE, conditionMessage(e))
    utils::write.table(do.call(rbind, checks), file.path(out_dir, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    FALSE
})
quit(status = if (isTRUE(result)) 0L else 1L)
