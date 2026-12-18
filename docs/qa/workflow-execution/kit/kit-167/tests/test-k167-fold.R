# The mapping audit's fold-ins (K167M-01, 02, 03, 10, 13, 15), written to fail on the code before them
# (shown in the same run by the split against the commit before the fold-ins).

sc <- k167Source("score-k167.R")
ck <- k167Source("checks.R")
gen <- k167Source("construct-v8.R")

test_that("T-M01-1: a construction's truth class carries the rate and the indel of each divergent protein", {
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    main <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = gen$k167Groups(elig))
    tr <- main$truth
    kind <- sub("\\|.*$", "", tr$class)
    div <- kind %in% c("a", "b", "c_orig", "c_copy", "e", "f", "grp")
    expect_true(any(kind == "a") && any(kind == "c_orig"))
    expect_identical(sc$k167ClassRate(tr$class[div]), tr$rate[div])
    expect_identical(sc$k167ClassIndel(tr$class[div]), as.integer(tr$indel[div]))
    expect_true(all(is.na(sc$k167ClassRate(tr$class[kind == "d"]))))
    expect_identical(sub("^.*\\|", "", tr$class), tr$source)
})

test_that("T-M01-2: E8a and E8c count only the rates up to 10 percent; the per-rate rows carry the 20 percent", {
    calls <- data.frame(
        key = sprintf("s%d", 1:6),
        class = c("a|r02|i0|P1", "a|r10|i1|P2", "a|r20|i0|P3", "a|r20|i1|P4", "c_orig|r05|i0|P5", "a|r05|i0|P6"),
        called = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE), partner = c("P1", "Q", "Q", "P4", "P5", NA),
        pident = c(99, 90, 70, 70, 95, NA), status = "x", cand = NA, stringsAsFactors = FALSE)
    a <- sc$k167E8a(calls)
    expect_identical(c(a$calls, a$wrong), c(3L, 1L))                 # r02, r10, c_orig r05; not the two r20 calls
    expect_identical(a$fields[["calls_r20"]], 2L)
    expect_identical(a$fields[["wrong_r20"]], 1L)
    expect_identical(a$fields[["calls_i1"]], 1L)                      # indel rows: rates up to 10 percent
    c1 <- sc$k167E8c(calls)
    expect_identical(c(c1$n, c1$right), c(4L, 2L))                    # r02, r10, r05 and the uncalled r05; not r20
    expect_identical(c1$fields[["n_r20"]], 2L)
    expect_identical(c1$fields[["right_r20"]], 1L)
    st <- sc$k167FieldText(a$fields)
    expect_match(st, "calls_r20=2;wrong_r20=1")
    expect_identical(unname(sc$k167ParseCounts(paste0("calls=3;wrong=1;events=1;", st))[["wrong_r20"]]), 1L)
})

test_that("T-M02-1: in the disjoint construction members of identical and contained groups are class grp, outside E8h", {
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    groups <- gen$k167Groups(elig)
    seen_grp <- FALSE
    for (seed in 20261124:20261140) {
        d <- gen$k167Construct(ref, seed = seed, kind = "disjoint", groups = groups)
        kind <- sub("\\|.*$", "", d$truth$class)
        src <- sub("^.*\\|", "", d$truth$class)
        expect_false(any(kind == "h1" & src %in% groups$accession))
        expect_true(all(kind[src %in% groups$accession] == "grp"))
        seen_grp <- seen_grp || any(kind == "grp")
        calls <- data.frame(key = d$truth$key, class = d$truth$class, called = TRUE, partner = "R1", pident = 99,
                            status = "one_to_one", cand = NA, stringsAsFactors = FALSE)
        expect_identical(sc$k167E8h(calls)$n, sum(kind == "h1"))
    }
    expect_true(seen_grp)                                             # the check is not vacuous
})

test_that("T-M10-1: the V8 kernel carries map_status (and a candidate top hit) in call_statistic; E8d reads it", {
    env <- k167Source("checks.R")
    env$k167ReferenceList <- function(...) list()
    seen <- NULL
    env$k167Map <- function(strain_faa, reference, header_classes = NULL, ...) {
        seen <<- header_classes
        list(mapping = data.frame(
            strain_accession = c("s1", "s2", "s3"), map_status = c("one_to_one", "below_threshold", "many_to_one"),
            reference_accession_used = c("P1", NA, "P2"), pident = c(90, NA, 80),
            top_hit_is_candidate = c(TRUE, FALSE, TRUE), stringsAsFactors = FALSE))
    }
    env$k167AccOrder <- sc$k167AccOrder
    out <- env$k167KernelV8("s.faa", "r.faa", "x")
    expect_identical(out$call_statistic, c("one_to_one|cand", "below_threshold", "many_to_one|cand"))
    expect_identical(seen, "plain")                                   # V8's constructions have plain headers (K167M-03)
    rows <- data.frame(key = c("s1", "s2", "s3"), class = c("c_orig|r05|i0|X", "f|r05|i0|Y", "c_copy|r05|i0|X"),
                       estimate = c(1L, NA, 2L), called_own = out$called_own, p = out$p,
                       call_statistic = out$call_statistic, stringsAsFactors = FALSE)
    calls <- sc$k167RowsToCalls(rows)
    expect_identical(calls$status, c("one_to_one", "below_threshold", "many_to_one"))
    expect_identical(calls$cand, c(TRUE, FALSE, TRUE))
    d <- sc$k167E8d(calls)
    expect_identical(sum(d$n), 3L)
    expect_identical(sum(d$n_as_expected), 3L)                        # c_orig one_to_one, f below_threshold, c_copy many_to_one
})

test_that("T-M03-1: k167Map leaves the header classes to the package unless an arm names them", {
    got <- list()
    fake <- function(...) { got[[length(got) + 1L]] <<- names(list(...)); "ok" }
    ck$k167Map("s.faa", list(), resolver = fake)
    ck$k167Map("s.faa", list(), header_classes = "uniprot", resolver = fake)
    expect_false("header_classes" %in% got[[1L]])
    expect_true("header_classes" %in% got[[2L]])
})

test_that("T-M13-1: V1 (ii) excludes the contained protein only; a container that is not self-paired is counted", {
    prot <- data.frame(accession = c("P4", "P5"), length = c(90L, 100L), stringsAsFactors = FALSE)
    groups <- data.frame(accession = c("P4", "P5"), group = "CP4", kind = "contained", stringsAsFactors = FALSE)
    mp <- data.frame(strain_accession = c("P4", "P5"), reference_accession = c("P5", NA),
                     reference_accession_used = c("P5", NA), map_status = c("one_to_one", "many_to_one"),
                     stringsAsFactors = FALSE)
    v <- ck$k167V1(mp, groups, prot)
    expect_identical(v$self_missing, 1L)             # P5, the container, is not one_to_one with itself
    expect_identical(v$wrong_partner, 1L)            # P4 (contained) is paired with P5: a wrong partner, outside (ii)
})

test_that("T-M15-1: V9's control restores the caller's random state", {
    set.seed(99)
    before <- .Random.seed
    ref_order <- sprintf("L%02d", 1:40)
    pairs <- data.frame(strain = sprintf("S%02d", 1:40), ref = ref_order, stringsAsFactors = FALSE)
    invisible(sc$k167V9Control(pairs, sprintf("S%02d", 1:40), ref_order, seed = 5L))
    expect_identical(.Random.seed, before)
})

test_that("T-M10-2: the counted units table has 40 units and no seed 0; the lifecycle table holds only SF370 seed 0", {
    cu <- gen$k167CountedUnits()
    lu <- gen$k167LifecycleUnits()
    expect_identical(nrow(cu), 40L)
    expect_false(any(cu$seed_index == 0L))
    expect_identical(anyDuplicated(cu$unit), 0L)
    expect_identical(sort(unique(cu$reference)), sort(gen$K167_V8_REFERENCES))
    expect_identical(lu$unit, c("UP000000750_s0_main", "UP000000750_s0_disjoint"))
    expect_identical(length(intersect(cu$unit, lu$unit)), 0L)
    expect_identical(gen$k167ConstructionSeed(4L, 0L), 20261163L)
})

test_that("T-M10-3: a construction has four LF-byte hashed files, the arm check passes on a regeneration and stops on a changed byte", {
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    g <- gen$k167Groups(elig)
    con <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g)
    h <- gen$k167ConstructionHashes(con, "UP000000750", 2L, "main")
    expect_identical(h$role, c("strain", "reference", "truth", "removed"))
    expect_identical(h$file[[1L]], "UP000000750_s2_main.strain.faa")
    expect_false(any(grepl("\r", unlist(gen$k167ConstructionText(con)), fixed = TRUE)))
    expect_identical(h$sha256, gen$k167ConstructionHashes(
        gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g), "UP000000750", 2L, "main")$sha256)
    expect_silent(gen$k167VerifyConstruction(con, h, "UP000000750", 2L, "main"))
    con$truth$class[[1L]] <- paste0(con$truth$class[[1L]], "x")
    expect_error(gen$k167VerifyConstruction(con, h, "UP000000750", 2L, "main"), "truth")
    d <- tempfile()
    w <- gen$k167WriteConstruction(gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g), d,
                                   "UP000000750", 2L, "main")
    expect_identical(unname(vapply(file.path(d, w$file), function(f) digest::digest(file = f, algo = "sha256"), "")),
                     w$sha256)
})

test_that("T-M10-4: k167E8Decide takes its units from the counted units table", {
    f7 <- k167Source("gate-f7.R")
    tab <- tempfile(fileext = ".tsv")
    utils::write.table(data.frame(unit = c("u01", "u02")), tab, sep = "\t", quote = FALSE, row.names = FALSE)
    p <- tempfile(fileext = ".tsv")
    one <- function(u, c_right) data.frame(unit = u, metric = c("e8a", "e8c", "e8b"),
        status = c("calls=100;wrong=0;events=0", sprintf("n=100;right=%d", c_right), "n=100;called=1"),
        stringsAsFactors = FALSE)
    rows <- rbind(one("u01", 99L), one("u02", 98L), one("u99", 10L))
    utils::write.table(rows, p, sep = "\t", quote = FALSE, row.names = FALSE)
    a <- f7$k167E8Decide(p, units = tab)
    b <- f7$k167E8Decide(p, units = c("u01", "u02"))
    expect_identical(a$e8c$n, 200L)
    expect_identical(a$e8c$x, b$e8c$x)
})

test_that("T-M04-1: the tantan arm replaces exactly the masking and extension values of the package's search vector", {
    ck <- k167Source("checks.R")
    shipped <- c("blastp", "--query", "q", "--ultra-sensitive", "--masking", "none", "--ext", "full",
                 "--comp-based-stats", "1", "--evalue", "1e-05")
    out <- ck$k167TantanArguments(shipped)
    expect_identical(which(out != shipped), c(6L, 8L))
    expect_identical(out[c(6L, 8L)], c("tantan", "banded-slow"))
    expect_error(ck$k167TantanArguments(c("blastp", "--ext", "full")), "--masking")
})

test_that("T-M04-2: the arm restores the package binding after the call, also when the mapping fails", {
    skip_if_not_installed("MultiScholaR")
    ck <- k167Source("checks.R")
    ns <- asNamespace("MultiScholaR")
    before <- get("diamondSearchArguments", envir = ns)
    expect_error(ck$k167MapTantan("/nonexistent.faa", list(fasta = "/nonexistent")))
    expect_identical(get("diamondSearchArguments", envir = ns), before)
    expect_true(bindingIsLocked("diamondSearchArguments", ns))
})

test_that("T-M05-1: V9 is decided by valJackknife (key_block) and valClassify under the registered regime, and fails closed without one", {
    g9 <- k167Source("gate-v9.R")
    reg <- data.frame(request = "x", regime = "K167-V9", method = "jackknife", class = "threshold_count",
                      form = "key_block", design = NA_character_, transform = NA_character_, n = 20L,
                      level = 0.95, status = "pass", coverage = 0.95, mc_se = 0.005, source = "ticket",
                      statistic = NA_character_, coverage_min = 0.94, stringsAsFactors = FALSE)
    tight <- list(share = 0.95, deletions = 0.95 + seq(-0.001, 0.001, length.out = 20L))
    ok <- g9$k167V9Decide(tight, reg)
    expect_identical(ok$decision, "pass")
    expect_identical(ok$regime, "K167-V9")
    expect_gte(ok$ci_low, 0.80)
    wide <- list(share = 0.82, deletions = 0.82 + seq(-0.05, 0.05, length.out = 20L))
    expect_identical(g9$k167V9Decide(wide, reg)$decision, "fail")
    none <- g9$k167V9Decide(tight, reg[0L, ])
    expect_identical(none$decision, "no_decision")
    expect_match(none$reason, "no passing coverage regime")
    nan <- g9$k167V9Decide(list(share = 0.9, deletions = c(NA, rep(0.9, 19L))), reg)
    expect_identical(nan$decision, "no_decision")
})

test_that("T-M09-1: the E8 reader keeps valClassify's answer (or its refusal message) beside the frozen decision", {
    f7 <- k167Source("gate-f7.R")
    r <- f7$k167E8Interval(c("calls=1000;wrong=0;events=0", "calls=1000;wrong=0;events=0"), "e8a")
    expect_true(r$interval_pass)
    expect_true(is.list(r$classify) || (is.character(r$classify) && length(r$classify) == 1L))
    expect_true("classify" %in% names(r))
})

test_that("T-M08-1: V5 rewrites UniParc headers to tr|UPI|UPI and sorts the population into categories that sum", {
    ck <- k167Source("checks.R")
    fa <- withr::local_tempfile(fileext = ".fasta")
    writeLines(c(">UPI0000000001 status=active", "MKV", "LL", ">UPI000000000A status=active", "MAA"), fa)
    ref <- ck$k167V5Reference(fa)
    expect_identical(readLines(ref$fasta), c(">tr|UPI0000000001|UPI0000000001", "MKV", "LL", ">tr|UPI000000000A|UPI000000000A", "MAA"))
    expect_identical(utils::read.delim(ref$xref, colClasses = "character", check.names = FALSE)$Entry,
                     c("UPI0000000001", "UPI000000000A"))
    mp <- data.frame(strain_accession = c("s1", "s2", "s3", "s4", "s5"),
                     reference_accession_used = c("UPI1", "UPI9", NA, "UPI4", "UPI5"),
                     map_status = c("one_to_one", "one_to_one", "no_hit", "tie", "one_to_one"), stringsAsFactors = FALSE)
    hits <- data.frame(strain_accession = c("s1", "s2", "s3", "s4", "s6", "s5"),
                       authors_accession = c("A1", "A2", "A3", "A4", "A6", "AX"), stringsAsFactors = FALSE)
    au <- data.frame(accession = c("A1", "A2", "A3", "A4", "A6"), upi = c("UPI1", "UPI2", "UPI3", "UPI4", "UPI6"),
                     stringsAsFactors = FALSE)
    v <- ck$k167V5Categories(mp, hits, au)
    got <- stats::setNames(v$categories$n, v$categories$category)
    expect_identical(sum(got), 6L)
    expect_identical(got[["same_partner"]], 1L)
    expect_identical(got[["different_partner"]], 1L)
    expect_identical(got[["status_no_hit"]], 1L)
    expect_identical(got[["status_tie"]], 1L)
    expect_identical(got[["no_mapping_row"]], 1L)
    expect_identical(got[["authors_unresolved"]], 1L)
    expect_false(v$evaluable)                       # 5 of 6 resolved is 83 percent
    expect_true(v$ci_low < v$same_share && v$same_share < v$ci_high)
})

test_that("T-M14-1: V7 lines carry eight decision hashes per platform, and a missing, duplicated or malformed line is no result", {
    ck <- k167Source("checks.R")
    mp <- data.frame(strain_accession = c("b", "a"), reference_accession = c("R2", "R1"),
                     reference_accession_used = c("R2", "R1"), map_status = c("one_to_one", "one_to_one"),
                     pident = c(99.123456789012345, 80), stringsAsFactors = FALSE)
    lines <- unlist(lapply(ck$K167_V7_STRAINS, function(s) unlist(lapply(ck$K167_V7_THREADS, function(th)
        ck$k167V7Lines(mp, "linux", s, th, cpu_model = "AMD EPYC 7763", avx512f = FALSE)))))
    expect_length(lines, 4L * 2L * 6L)
    expect_match(lines[[1L]], "^KIT167 linux B36 1 decision_sha256 [0-9a-f]{64}$")
    expect_identical(ck$k167DecisionHash(mp), ck$k167DecisionHash(mp[2:1, ]))     # radix order by accession
    mp2 <- mp
    mp2$pident[[1L]] <- mp2$pident[[1L]] + 1e-12
    expect_identical(ck$k167DecisionHash(mp2), ck$k167DecisionHash(mp))           # the decision columns do not carry pident
    expect_false(identical(ck$k167FullHash(mp2), ck$k167FullHash(mp)))            # the numeric column does
    a <- ck$k167V7Read(lines, "linux")
    expect_true(a$ok)
    expect_identical(ck$k167V7Compare(a, ck$k167V7Read(sub("linux", "win", lines), "win"))$result, "identical")
    expect_false(ck$k167V7Read(lines[-3L], "linux")$ok)                           # missing
    expect_false(ck$k167V7Read(c(lines, lines[[1L]]), "linux")$ok)                # duplicated
    expect_false(ck$k167V7Read(c(lines, "KIT167 linux B36 1 rows"), "linux")$ok)  # malformed
    expect_identical(ck$k167V7Compare(ck$k167V7Read(lines[-3L], "linux"), a)$result, "no_result")
    diff <- sub("(KIT167 linux KPC2 4 decision_sha256 )[0-9a-f]{64}", paste0("\\1", strrep("0", 64)), lines)
    expect_identical(ck$k167V7Compare(ck$k167V7Read(diff, "linux"), a)$result, "different")
})

test_that("T-M18-1: the blastp arguments are the specified set and the reciprocal pairs apply the coverage rule and drop ties", {
    ck <- k167Source("checks.R")
    a <- ck$k167BlastArgs("q.faa", "db", "o.tsv", threads = 4L)
    expect_true(all(c("-seg", "yes", "-soft_masking", "true", "-use_sw_tback", "-evalue", "1e-5") %in% a))
    expect_match(a[[length(a)]], "qstart qend qlen sstart send slen")
    h <- function(q, s, bits, qs = 1, qe = 100, ql = 100, ss = 1, se = 100, sl = 100, ev = 1e-10)
        data.frame(qseqid = q, sseqid = s, pident = 90, length = 100, qstart = qs, qend = qe, qlen = ql, sstart = ss,
                   send = se, slen = sl, evalue = ev, bitscore = bits, stringsAsFactors = FALSE)
    fwd <- rbind(h("s1", "r1", 200), h("s2", "r2", 200), h("s3", "r3", 200), h("s4", "r4", 200, qe = 50),
                 h("s5", "r5", 200), h("s5", "r6", 200))
    rev <- rbind(h("r1", "s1", 200), h("r2", "s9", 200), h("r3", "s3", 200), h("r4", "s4", 200),
                 h("r5", "s5", 200), h("r6", "s5", 150))
    p <- ck$k167BlastPairs(fwd, rev)
    expect_identical(sort(p$strain_accession), c("s1", "s3"))
})

test_that("T-M21-1: the same raw key in two units stays distinct once the unit prefixes it, in the truth and in the arm table", {
    gen <- k167Source("construct-v8.R")
    ck <- k167Source("checks.R")
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    g <- gen$k167Groups(elig)
    c1 <- gen$k167Construct(ref, seed = 20261124L, kind = "main", groups = g)
    c2 <- gen$k167Construct(ref, seed = 20261125L, kind = "main", groups = g)
    expect_true("M000001" %in% c1$truth$key && "M000001" %in% c2$truth$key)          # the raw key repeats
    t1 <- gen$k167UnitTruth(c1, "UP000000750_s1_main")
    t2 <- gen$k167UnitTruth(c2, "UP000000750_s2_main")
    expect_identical(length(intersect(t1$key, t2$key)), 0L)
    expect_identical(anyDuplicated(c(t1$key, t2$key)), 0L)
    expect_identical(sub("^[^|]*\\|", "", t1$key), c1$truth$key)
    expect_identical(gen$k167UnitKey("u", "M000001"), "u|M000001")
})

# ---- B7 audit fold-ins (K167B-01..11, 13) ----
b7_repo <- function() {
    normalizePath(file.path(k167Dir(), "..", "..", "..", "..", ".."), mustWork = FALSE)
}
b7_text <- function(rel) paste(readLines(file.path(b7_repo(), rel), warn = FALSE), collapse = "\n")

test_that("T-B01-1: the plan job's sparse checkout holds the kit-167 requests folder", {
    wf <- b7_text(".github/workflows/distributable.yml")
    expect_match(wf, "kit-237/requests\n\\s+docs/qa/workflow-execution/kit/kit-167/requests\n", fixed = FALSE)
})

test_that("T-B02-1: the stage's inputs.tsv files are read byte for byte (-text)", {
    ga <- b7_text("docs/qa/workflow-execution/kit/kit-167/.gitattributes")   # nested: the root file is part of the product tree
    expect_match(ga, "**/inputs.tsv -text", fixed = TRUE)
})

test_that("T-B11-1: the plan's jq test ties inputs_path to its run, refuses '..', and binds code_commit, trailing newlines", {
    skip_if(!nzchar(Sys.which("jq")), "jq not available")
    wf <- b7_text(".github/workflows/distributable.yml")
    m <- regmatches(wf, regexpr("jq -e '\\(\\.run == \"lifecycle\".*?' \"\\$req\"", wf))
    expect_length(m, 1L)
    filter <- sub("^jq -e '", "", sub("' \"\\$req\"$", "", m))
    sha <- strrep("a", 64L); c40 <- strrep("b", 40L)
    ok <- list(run = "lifecycle", commit_under_test = c40, code_commit = c40,
               inputs_path = "docs/qa/workflow-execution/kit/kit-167/validation/lifecycle/inputs.tsv", inputs_sha256 = sha,
               timeout_minutes = 120)
    accepts <- function(x) {
        f <- tempfile(fileext = ".json"); on.exit(unlink(f))
        writeLines(jsonlite::toJSON(x, auto_unbox = TRUE), f)
        system2("jq", c("-e", shQuote(filter), f), stdout = FALSE, stderr = FALSE) == 0L
    }
    expect_true(accepts(ok))
    expect_false(accepts(modifyList(ok, list(run = "counted"))))                                   # path is the lifecycle's
    expect_false(accepts(modifyList(ok, list(inputs_path = "docs/qa/workflow-execution/kit/kit-167/../../../x/lifecycle/inputs.tsv"))))
    expect_false(accepts(ok[names(ok) != "code_commit"]))
    expect_false(accepts(modifyList(ok, list(code_commit = paste0(c40, "\n")))))                   # trailing newline
    expect_false(accepts(modifyList(ok, list(inputs_sha256 = paste0(sha, "\n")))))
})

test_that("T-B04-1: the V7 reader ignores the DIAMOND step's three-token KIT167 line but still catches a malformed line of its stage", {
    mp <- data.frame(strain_accession = c("a", "b"), reference_accession = c("X", "Y"), map_status = c("one_to_one", "no_hit"),
                     reference_accession_used = c("X", NA), pident = c(99, 80), stringsAsFactors = FALSE)
    lines <- unlist(lapply(ck$K167_V7_STRAINS, function(s) unlist(lapply(ck$K167_V7_THREADS, function(th)
        ck$k167V7Lines(mp, "win", s, th, cpu_model = "AMD EPYC 7763", avx512f = FALSE)))))
    log <- c("KIT167 executable_sha256 0123456789abcdef", lines, "KIT167 construction SF370s0 0 strain_sha256 ab")
    expect_true(ck$k167V7Read(log, "win")$ok)
    expect_false(ck$k167V7Read(c(log, "KIT167 win B36 1 rows"), "win")$ok)
})

test_that("T-B03-1: the Windows leg's lifecycle run maps only the blind construction under 'win-lc'; the counted run keeps 'win'", {
    b7 <- b7_text("docs/qa/workflow-execution/kit/kit-167/b7-windows.R")
    expect_match(b7, "k167V7ConstructionLines(con, file.path(work, \"construction\"), \"win-lc\"", fixed = TRUE)
    expect_match(b7, "k167VerifyConstruction(con, K167_CONSTRUCTIONS", fixed = TRUE)
    lc <- sub("\\nfor \\(s in names\\(strains\\)\\).*$", "", sub("^.*if \\(identical\\(run, \"lifecycle\"\\)\\) \\{", "", b7))
    expect_false(grepl("mapStrainToReference", lc))                       # the lifecycle branch never maps a real strain
    expect_match(b7, "\"win\", s, th", fixed = TRUE)
})

test_that("T-B05-1/B06/B07/B08/B10/B13: the code binding, one use, concurrency, early check, timeout and size format are written", {
    wf <- b7_text(".github/workflows/distributable.yml")
    b7 <- b7_text("docs/qa/workflow-execution/kit/kit-167/b7-windows.R")
    expect_match(wf, "git diff --quiet $codeCommit HEAD", fixed = TRUE)
    expect_match(wf, "[ \"$(git log --format=%H -- \"$req\")\" = \"$GITHUB_SHA\" ]", fixed = TRUE)
    expect_match(wf, "inputs.stage != 'kit167-validate' && github.ref != 'refs/heads/run-k167-counted-r14'", fixed = TRUE)
    expect_match(wf, "KIT-167 validate: the package commit is the request's commit under test (early check)", fixed = TRUE)
    expect_match(b7, "options(timeout = 3600", fixed = TRUE)
    expect_match(b7, "format(file.size(dest), scientific = FALSE)", fixed = TRUE)
})

# ---- B7 re-audit fold-ins (K167B-16..19) ----
test_that("T-B16-1: a lifecycle run stops when the pinned construction file is absent", {
    b7 <- b7_text("docs/qa/workflow-execution/kit/kit-167/b7-windows.R")
    expect_match(b7, "if (!file.exists(pinned_file)) stop(", fixed = TRUE)
    expect_false(grepl("if (file.exists(pinned_file))", b7, fixed = TRUE))
})

test_that("T-B17-1: the Linux side prints the seed-0 SF370 lines at threads 1 and 4 in the V7 grammar, readable against win-lc", {
    ck <- k167Source("checks.R")
    gen <- k167Source("construct-v8.R")
    for (nm in ls(gen)) assign(nm, get(nm, gen), envir = ck)
    ref <- toyReference()
    elig <- ref[nchar(ref$sequence) >= 30L, ]
    con <- gen$k167Construct(ref, seed = 20261163L, kind = "main", groups = gen$k167Groups(elig))
    stub_map <- function(strain, reference, header_classes, threads) {
        expect_identical(header_classes, "plain")
        list(mapping = data.frame(strain_accession = c("a", "b"), reference_accession = c("X", "Y"),
                                  map_status = c("one_to_one", "no_hit"), reference_accession_used = c("X", NA),
                                  pident = c(99, 80), stringsAsFactors = FALSE))
    }
    wd <- tempfile("b17-")
    lin <- ck$k167V7ConstructionLines(con, wd, "linux-lc", cpu_model = "x", avx512f = FALSE,
                                      map = stub_map, reflist = function(upid, faa) list(upid = upid, faa = faa))
    win <- sub("^KIT167 linux-lc ", "KIT167 win-lc ", lin)
    expect_length(lin, 12L)
    expect_match(lin[[1L]], "^KIT167 linux-lc SF370s0 1 decision_sha256 [0-9a-f]{64}$")
    a <- ck$k167V7Read(lin, "linux-lc", strains = "SF370s0")
    b <- ck$k167V7Read(win, "win-lc", strains = "SF370s0")
    expect_true(a$ok && b$ok)
    expect_identical(ck$k167V7Compare(a, b)$result, "identical")
    expect_true(file.exists(file.path(wd, "UP000000750_s0_main.strain.faa")))
})

test_that("T-B18/19: the code-commit diff is in the early step; the reader matches the stage name literally", {
    wf <- b7_text(".github/workflows/distributable.yml")
    early <- sub("^.*early check\\)\"", "", sub("- name: \"Install the library: snapshot binaries, the source builds, the internal packages attempted.*$", "", wf))
    expect_match(early, "git diff --quiet $codeCommit HEAD", fixed = TRUE)
    ck <- k167Source("checks.R")
    expect_identical(ck$k167V7Read(c("KIT167 w.n B36 1 rows 5"), "w.n")$table$stage, "w.n")
    expect_length(ck$k167V7Read(c("KIT167 winn B36 1 rows 5"), "w.n")$table$stage, 0L)
})
