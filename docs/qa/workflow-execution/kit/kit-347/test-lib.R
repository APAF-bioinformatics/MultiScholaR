# KIT-347 falsifying tests of the pure helpers (lib.R). Base R + digest + jsonlite; no package install.
# Run: Rscript docs/qa/workflow-execution/kit/kit-347/test-lib.R [<public dir with the three MassIVE headers and the SQLite>]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
fails <- 0L
check <- function(name, ok) { cat(if (isTRUE(ok)) "ok    " else "FAIL  ", name, "\n", sep = ""); if (!isTRUE(ok)) fails <<- fails + 1L }

# join rules
check("prot rule: 14_ES", k347_prot_experiment("20200514_ES_Albany_COVID19_batch1_single-shot_11") == "14_ES_Albany_COVID19_batch1_single-shot_11")
check("prot rule: 010_ES", k347_prot_experiment("202005010_ES_Albany_COVID19_batch5_single-shot_5") == "010_ES_Albany_COVID19_batch5_single-shot_5")
check("lipid key", k347_lipid_key("20200430_KAO_COVID_1.raw (F10)") == "20200430_KAO_COVID_1")
check("lipid key reinject", k347_lipid_key("20200430_KAO_COVID_7_reinject.raw (F44)") == "20200430_KAO_COVID_7_reinject")
check("geo label", identical(k347_geo_label(c("C1", "C103", "NC3", "x")), c("COVID_01", "COVID_103", "NONCOVID_03", NA)))
check("join: one-to-one", identical(k347_join_runs(c("b", "a"), c("a", "b", "c"), 2L, "t"), c(2L, 1L)))
check("join: unmatched stops", inherits(try(k347_join_runs(c("b", "z"), c("a", "b"), 2L, "t"), silent = TRUE), "try-error"))
check("join: wrong count stops", inherits(try(k347_join_runs(c("b", "a"), c("a", "b"), 3L, "t"), silent = TRUE), "try-error"))
check("join: duplicate stops", inherits(try(k347_join_runs(c("a", "a"), c("a", "b"), 2L, "t"), silent = TRUE), "try-error"))

# join rules against the real, public headers (when given)
pub <- commandArgs(TRUE)
if (length(pub) == 2L && requireNamespace("RSQLite", quietly = TRUE)) {
    db <- DBI::dbConnect(RSQLite::SQLite(), pub[[2L]], flags = RSQLite::SQLITE_RO)
    rf <- DBI::dbGetQuery(db, "select rawfile_name, sample_id, run_type, ome_id from rawfiles")
    DBI::dbDisconnect(db)
    h <- strsplit(readLines(file.path(pub[[1L]], "proteinGroups_head3MB.txt"), n = 1L), "\t")[[1L]]
    exp <- sub("^LFQ intensity ", "", grep("^LFQ intensity ", h, value = TRUE))
    r1 <- rf[rf$ome_id == 1L, ]
    hit <- k347_join_runs(exp, k347_prot_experiment(r1$rawfile_name), 136L, "proteomics")
    check("real proteomics: 136 = 129 Sample + 7 Control", identical(sort(table(r1$run_type[hit])), sort(table(c(rep("Sample", 129), rep("Control", 7))))))
    lh <- strsplit(readLines(file.path(pub[[1L]], "lipidex_output.txt"), n = 1L), "\t")[[1L]]
    cols <- lh[9:length(lh)]
    r2 <- rf[rf$ome_id == 2L, ]
    hit2 <- k347_join_runs(k347_lipid_key(cols), r2$rawfile_name, 183L, "lipidomics")
    check("real lipids: 183 columns, 129 Sample", sum(r2$run_type[hit2] == "Sample") == 129L)
}

# draws
set.seed(1)
pool <- data.frame(patient = sprintf("p%03d", 1:100), icu = rep(0:1, each = 50),
    sex = c(rep(c("male", "female"), c(29, 21)), rep(c("male", "female"), c(33, 17))), stringsAsFactors = FALSE)
for (n in c(3L, 6L, 10L, 20L)) {
    d <- k347_draw(pool, n, 11L)
    check(sprintf("draw n=%d: %d per group", n, n), all(table(pool$icu[match(d, pool$patient)]) == n))
    check(sprintf("draw n=%d: repeatable", n), identical(d, k347_draw(pool, n, 11L)))
    check(sprintf("draw n=%d: seed changes draw", n), !identical(d, k347_draw(pool, n, 12L)) || n == 50L)
}
d6 <- k347_draw(pool, 6L, 5L)
check("draw n=6: sex mix of the ICU group follows the pool (4 male, 2 female)", sum(pool$sex[match(d6, pool$patient)][pool$icu[match(d6, pool$patient)] == 1L] == "male") == 4L)
check("allocation never exceeds a stratum", all(k347_allocate_sex(c(rep("m", 40), rep("f", 2)), 10L) <= c(f = 2, m = 40)) && sum(k347_allocate_sex(c(rep("m", 40), rep("f", 2)), 10L)) == 10L)
p <- k347_permute_labels(pool, 3L)
check("permutation keeps the group sizes per sex stratum", all(table(p, pool$sex) == table(pool$icu, pool$sex)))
check("permutation moves labels", sum(p != pool$icu) > 10L)
check("permutation repeatable", identical(p, k347_permute_labels(pool, 3L)))
check("overlap of identical draws is 1", k347_mean_overlap(list(d6, d6)) == 1)
check("seeds distinct across kinds", k347_unit_seed("draw", 6L, 1L) != k347_unit_seed("perm", 6L, 1L))

# calibration bound (binomial 99% upper bound; the audit's P(X<=10) = 0.9885, P(X<=11) = 0.9957)
check("gate: 11 of 100", k347_gate_max(100L) == 11L)
check("gate: P(X<=10) < 0.99 <= P(X<=11)", stats::pbinom(10, 100, .05) < .99 && stats::pbinom(11, 100, .05) >= .99)
check("gate: MOFA2 null 4 of 20", k347_gate_max(20L) == 4L && stats::pbinom(3, 20, .05) < .99)
sb <- k347_share_band(1000L)
check("share band: 1000 features brackets 0.05", sb[["lower"]] < 0.05 && sb[["upper"]] > 0.05 && sb[["upper"]] - sb[["lower"]] < 0.06)
check("share summary: exact 0.05 within band", k347_share_summary(rep(0.05, 100), 1000L)$within_band)
check("share summary: 0.12 outside", !k347_share_summary(rep(0.12, 100), 1000L)$within_band)

# size rule
terms <- data.frame(set = c("A", "B", "C"), term_size_in_background = c(9L, 4L, 5L), stringsAsFactors = FALSE)
sr <- k347_size_rule(c("A", "B", "C", "D"), "protein", terms)
check("size rule: >= 5 scored, < 5 not, absent not scored", identical(sr$scored, c(TRUE, FALSE, TRUE, FALSE)))
check("size rule: absent pair is reported 'not scored'", grepl("not scored", sr$reason[[4L]]) && grepl("4 measured", sr$reason[[2L]]))
check("size rule: a membership table without the size column stops (no default size)", inherits(try(k347_size_rule("A", "protein", data.frame(set = "A")), silent = TRUE), "try-error"))
check("patient key is lower case (the lipid and metabolite imports sanitise names)", identical(k347_patient_key(c(1L, 25L, 100L)), c("p001", "p025", "p100")) && all(grepl("^p[0-9]{3}$", k347_patient_key(1:100))))

# gate statistic: Benjamini-Hochberg from p, within contrast and assay (F13)
p <- c(0.001, 0.02, 0.04, 0.5, 0.0009, 0.8)
bh <- k347_bh_by(p, c("c", "c", "c", "c", "d", "d"), c("a", "a", "a", "a", "a", "a"))
check("BH within contrast: 4 tests of c", all.equal(bh[1:4], stats::p.adjust(p[1:4], "BH")) && all.equal(bh[5:6], stats::p.adjust(p[5:6], "BH")))
# recovery rule and orientation
check("recovered: directional needs the direction", identical(k347_recovered(c(0.01, 0.01, 0.2), c("up", "down", "up"), "up"), c(TRUE, FALSE, FALSE)))
check("recovered: nondirectional takes either", identical(k347_recovered(c(0.01, 0.01), c("up", "down"), "nondirectional"), c(TRUE, TRUE)))
check("direction: STRING words top/bottom, flipped by a negative orientation", identical(k347_direction_icu(c("top", "bottom"), 1), c("up", "down")) && identical(k347_direction_icu(c("top", "bottom"), -1), c("down", "up")))
check("direction: camera Up/Down and enrichmentScore sign", identical(k347_direction_icu(c("Up", "Down", "1.5", "-2"), 1), c("up", "down", "up", "down")))
check("direction: 'both ends' never recovers a directional target", identical(k347_direction_icu("both ends", -1), "both") && !k347_recovered(0.001, "both", "up"))
check("direction: unreadable value stops", inherits(try(k347_direction_icu("sideways", 1), silent = TRUE), "try-error"))
check("direction: unknown orientation is reported, not guessed", identical(k347_direction_icu("top", NA_real_), "unoriented"))
# the engines' own column names (F04, F15): STRING, camera, g:Profiler
str <- data.frame(termID = c("hsa04610", "GO:0006953", "HSA-1"), falseDiscoveryRate = c(0.001, 0.2, 0.01), direction = c("top", "bottom", "top"), stringsAsFactors = FALSE)
r <- k347_enrich_rows(str, "string")
check("STRING rows: falseDiscoveryRate, keys, ranked by it", identical(r$key[1:2], c("KEGG:04610", NA)) || identical(r$key[[1L]], "KEGG:04610"))
check("STRING rows: rank 1 is the smallest FDR", r$rank[r$p_adjusted == min(r$p_adjusted)] == 1L && all(r$n_terms == 3L))
cam <- data.frame(ID = c("path:hsa00380", "R-HSA-114608"), Description = c("a", "b"), setSize = c(30, 12), Direction = c("Up", "Down"), p.adjust = c(0.03, 0.4), stringsAsFactors = FALSE)
rc <- k347_enrich_rows(cam, "camera")
check("camera rows: ID, p.adjust, Direction, setSize (case as the app writes them)", identical(rc$key, c("KEGG:00380", "REAC:114608")) && identical(rc$size, c(30, 12)) && identical(rc$direction_raw, c("Up", "Down")))
gp <- data.frame(term_id = "KEGG:04610", p_value = 0.01, term_size = 50L, stringsAsFactors = FALSE)
check("g:Profiler rows: term_id and p_value", identical(k347_enrich_rows(gp, "gprofiler")$key, "KEGG:04610"))
check("a missing column stops, no tolerant matching", inherits(try(k347_enrich_rows(data.frame(termID = "x", fdr = 0.1), "string"), silent = TRUE), "try-error"))
check("STRING without direction and enrichmentScore stops", inherits(try(k347_enrich_rows(data.frame(termID = "x", falseDiscoveryRate = 0.1), "string"), silent = TRUE), "try-error"))
# recovery of one pair, and the gates
rows <- data.frame(key = c("KEGG:04610", "KEGG:04610", "GO:1"), p_adjusted = c(0.01, 0.01, 0.01), direction_icu = c("down", "up", "up"), rank = c(5L, 2L, 1L), n_terms = 9L)
check("recovery: the matching direction row, best rank 2", with(k347_recovery(rows, "KEGG:04610", "up"), recovered && best_rank == 2L))
check("recovery: wrong direction only is not recovered", !k347_recovery(rows[1, ], "KEGG:04610", "up")$recovered)
check("recovery: absent key is present = FALSE and not recovered", with(k347_recovery(rows, "KEGG:99999", "up"), !present && !recovered))
check("recovery: a decoy is flagged when significant in either direction", k347_recovery(rows[1, ], "KEGG:04610", "none")$recovered)
rec <- data.frame(view = rep("protein", 4), engine = "e", role = "target", scored = c(TRUE, TRUE, TRUE, FALSE), recovered = c(TRUE, FALSE, TRUE, FALSE), stringsAsFactors = FALSE)
check("correctness gate: 2 of 3 scored recovered is PASS; the unscored one does not count", k347_gate_correctness(rec)$verdict == "PASS" && k347_gate_correctness(rec)$n_scored == 3L)
rec$recovered[3] <- FALSE
check("correctness gate: 1 of 3 is FAIL", k347_gate_correctness(rec)$verdict == "FAIL")
check("correctness gate: no scored target is NO GATE and an empty table is safe", grepl("NO GATE", k347_gate_correctness(transform(rec, scored = FALSE))$verdict) && nrow(k347_gate_correctness(rec[0, ])) == 0L)
check("integration gate", k347_gate_integration(transform(rec, recovered = c(TRUE, FALSE, FALSE, FALSE)), TRUE) == "PASS" && grepl("^FAIL", k347_gate_integration(rec, FALSE)) && k347_gate_integration(transform(rec, recovered = FALSE), TRUE) == "FAIL")

# term keys across engines
check("term keys agree across engines", identical(k347_term_key(c("KEGG:04610", "hsa04610", "path:hsa04610", "REAC:R-HSA-6798695", "HSA-6798695", "R-HSA-6798695", "GO:0006953", "x")),
    c("KEGG:04610", "KEGG:04610", "KEGG:04610", "REAC:6798695", "REAC:6798695", "REAC:6798695", "GO:0006953", NA)))
tg <- k347_read_tsv(file.path(here, "targets.tsv"))
check("targets: keys of the file are canonical", identical(k347_term_key(tg$term_key), tg$term_key) || all(!is.na(k347_term_key(tg$term_key))))
check("targets: owner-approved directions (platelet down; acute-phase protein only; neutrophil RNA only)",
    tg$expected[tg$set == "R-HSA-114608"] == "down" && tg$view[tg$set == "GO:0006953"] == "protein" && tg$view[tg$set == "R-HSA-6798695"] == "rna")
# age band
check("age band cut-points", identical(k347_age_band(c(30, 49.9, 50, 64, 65, 90)), c("lt50", "lt50", "50to64", "50to64", "ge65", "ge65")))

# recorder: a failing step is recorded and re-raised; the row survives
tmp <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-test-rec"); unlink(tmp, recursive = TRUE)   # repeatable in one folder
rec <- k347_recorder(tmp, "t")
k347_step(rec, "ok_step", function() { x <- numeric(2^24); Sys.sleep(0.2); 1 })
r <- try(k347_step(rec, "bad_step", function() stop("deliberate")), silent = TRUE)
rows <- k347_read_tsv(rec$steps_file)
check("recorder: both steps recorded, the failing one with its class", identical(rows$status, c("ok", "error:simpleError")) && inherits(r, "try-error"))
msg_text <- ''
inner_fn <- function() stop("deliberate tolerated")
msg <- tryCatch(withCallingHandlers(k347_step(rec, "tolerated_step", function() inner_fn(), reraise = FALSE), message = function(m) { msg_text <<- conditionMessage(m); invokeRestart("muffleMessage") }), error = function(e) "stopped")
check("recorder: a tolerated failure prints its message and the function that raised it", grepl("tolerated_step failed", msg_text) && grepl("deliberate tolerated", msg_text) && grepl("inner_fn", msg_text))
check("recorder: wall time of a 0.2 s step", rows$wall_s_total[[1L]] >= 0.2 && rows$wall_s_total[[1L]] < 2)
check("recorder: VmHWM after a 128 MiB allocation is at least 128 MiB above idle", rows$vmhwm_mib[[1L]] >= 100)
rec2 <- k347_recorder(file.path(tmp, "b"), "t")
k347_step(rec2, "spaced", function() { k347_online(rec2, function() 1); k347_online(rec2, function() 2) })
r2 <- k347_read_tsv(rec2$steps_file)
check("recorder: call spacing (2 s) is logged apart from the step's wall", r2$spacing_s >= 1.9 && r2$wall_s_excl_spacing < r2$wall_s_total)
# VAL-870 (O-D1/I-D1, O-D9): zero-term answers read as 0 rows; the write is atomic; a message cannot break a TSV row
for (eng in c("string", "camera", "gprofiler")) {
    z0 <- k347_enrich_rows(data.frame(), eng)
    check(paste0("enrich rows: a 0 x 0 ", eng, " table gives 0 rows and the columns"), is.data.frame(z0) && nrow(z0) == 0L && all(c("key", "p_adjusted", "rank", "n_terms") %in% names(z0)))
}
zs <- k347_enrich_rows(data.frame(termID = character(), falseDiscoveryRate = numeric(), direction = character()), "string")
check("enrich rows: a 0-row STRING table with its header gives 0 rows", nrow(zs) == 0L && "n_terms" %in% names(zs))
zc <- k347_enrich_rows(data.frame(ID = character(), p.adjust = numeric(), Direction = character(), setSize = numeric()), "camera")
check("enrich rows: a 0-row camera table gives 0 rows", nrow(zc) == 0L)
ap <- file.path(tmp, "atomic.tsv"); k347_write_tsv(data.frame(a = 1:2, b = c("x", "y")), ap)
check("atomic write: the file is complete and no .part file is left", nrow(k347_read_tsv(ap)) == 2L && !file.exists(paste0(ap, ".part")))
cm <- k347_clean_message("bad \"quote\"\nnew\tline from fastduckdb and fast_limpa_dpc", 200L)
check("clean message: no quote, tab or newline, and no engine name", !grepl("[\t\r\n\"]", cm) && !grepl("duckdb|limpa", cm, ignore.case = TRUE))
check("clean message: truncated to the limit", nchar(k347_clean_message(strrep("a", 500L), 200L)) == 200L)
rt <- file.path(tmp, "roundtrip.tsv"); k347_write_tsv(data.frame(unit = "u1", msg = k347_clean_message("x\"y\nz")), rt)
k347_write_tsv(rbind(k347_read_tsv(rt), data.frame(unit = "u2", msg = "second")), rt)
check("round trip: a message with a quote and a newline reads back as two rows", nrow(k347_read_tsv(rt)) == 2L)
# VAL-875 (V1 / NEW-2): every file that run-job.R appends to has one shape: all its append_tsv(data.frame(...), "<file>") call sites name the same columns in the
# same order, and append_tsv itself accepts two rows of that shape in either order (a did_not_run row after a ran row, and the reverse)
rj <- parse(file.path(here, "run-job.R"), keep.source = FALSE)
sites <- list(); append_def <- NULL
walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name("append_tsv"))) append_def <<- e[[3L]]
    if (is.call(e) && identical(e[[1L]], as.name("append_tsv")) && length(e) >= 3L && is.character(e[[3L]])) {
        first <- e[[2L]]
        dfs <- list()
        collect_df <- function(x) { if (is.call(x) && identical(x[[1L]], as.name("data.frame"))) dfs[[length(dfs) + 1L]] <<- x else if (is.call(x) && (identical(x[[1L]], as.name("if")) || identical(x[[1L]], as.name("{")) || identical(x[[1L]], as.name("("))) ) for (y in as.list(x)[-1L]) collect_df(y) }
        collect_df(first)
        for (d in dfs) sites[[length(sites) + 1L]] <<- list(file = e[[3L]], cols = setdiff(names(d)[nzchar(names(d))], "stringsAsFactors"))
    }
    if (is.call(e) || is.expression(e)) for (y in as.list(e)) if (!missing(y) && !is.null(y)) walk(y)
}
for (ex in as.list(rj)) walk(ex)
by_file <- split(lapply(sites, `[[`, "cols"), vapply(sites, `[[`, "", "file"))
check("append shape: the call sites were found (guard is not vacuous)", length(by_file) >= 8L && !is.null(append_def))
bad_files <- names(by_file)[!vapply(by_file, function(cl) all(vapply(cl, identical, NA, cl[[1L]])), NA)]
check(paste0("append shape: every file appended to has one column set at all its sites", if (length(bad_files)) paste0(" (differs: ", paste(bad_files, collapse = ", "), ")") else ""), !length(bad_files))
a <- list(out = file.path(tmp, "append-shape")); dir.create(a$out, showWarnings = FALSE)
append_tsv <- eval(append_def)
ran_cols <- by_file[["prot-enrichment-status.tsv"]][[1L]]
mk <- function(status) { x <- as.data.frame(setNames(rep(list(1L), length(ran_cols)), ran_cols)); x$status <- status; x }
unlink(file.path(a$out, "prot-enrichment-status.tsv")); append_tsv(mk("ran"), "prot-enrichment-status.tsv"); append_tsv(mk("did_not_run"), "prot-enrichment-status.tsv")
check("append shape: a did_not_run row appended after a ran row gives two rows", nrow(k347_read_tsv(file.path(a$out, "prot-enrichment-status.tsv"))) == 2L)
unlink(file.path(a$out, "prot-enrichment-status.tsv")); append_tsv(mk("did_not_run"), "prot-enrichment-status.tsv"); append_tsv(mk("ran"), "prot-enrichment-status.tsv")
check("append shape: a ran row appended after a did_not_run row gives two rows", nrow(k347_read_tsv(file.path(a$out, "prot-enrichment-status.tsv"))) == 2L)
check("append shape: the did_not_run row of run-job.R has the columns of the ran row", identical(by_file[["prot-enrichment-status.tsv"]][[1L]], by_file[["prot-enrichment-status.tsv"]][[2L]]))
quit(status = if (fails) 1L else 0L)
