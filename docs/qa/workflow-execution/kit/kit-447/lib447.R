# KIT-447: helpers of the post hoc, descriptive diagnosis of the Overmyer 2021 benchmark. Diagnostic code only: nothing here is
# part of the package, and nothing here scores or changes a pre-registered result.
# Needs: data.table, digest, limma, edgeR, fgsea, BiocParallel, DBI, RSQLite (the loaders), readxl (the workbooks).

`%||%` <- function(a, b) if (is.null(a)) b else a

K447 <- list(seed = 20261217L, alpha = 0.05, min_set = 5L, max_set = 500L, eps = 1e-50,
    cat_k = c(10L, 20L, 50L, 100L, 200L, 500L, 1000L), coexpr_min = 15L, coexpr_max = 500L, shuffles = 9999L)

k447_env <- new.env()
k447_env$universe <- character()   # lower-case identifiers of the run: features, symbols, accessions, names, patients
k447_env$tokens <- character()     # the words of those identifiers (two characters or more, with a letter)
k447_env$terms <- character()      # the term names a table may carry (membership answers, the authors' term list)
k447_env$failed <- character()
k447_env$log <- NULL
k447_env$instrument <- list()

# --- what leaves the runner -------------------------------------------------------------------------------------------------
K447_PATTERNS <- c(
    uniprot = "(^|[^A-Za-z0-9_])([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})([^A-Za-z0-9_]|$)",
    ensembl = "(^|[^A-Za-z0-9_])ENS[A-Z]*[GTP][0-9]{6,}",
    patient = "(^|[^A-Za-z0-9])p[0-9]{3}([^0-9A-Za-z]|$)")
K447_TERM_ID <- "^(GO:[0-9]{7}|KEGG:[0-9]{5}|REAC:R-HSA-[0-9]+|REAC:[0-9]+|map[0-9]{5}|hsa[0-9]{5})$"

k447_add_universe <- function(x) {
    x <- tolower(trimws(as.character(x))); x <- x[!is.na(x) & nchar(x) >= 2L & grepl("[a-z]", x)]   # a number is never an identifier here
    k447_env$universe <- unique(c(k447_env$universe, x))
    tok <- unique(unlist(strsplit(x, "[^a-z0-9_.:-]+")))
    k447_env$tokens <- unique(c(k447_env$tokens, tok[nchar(tok) >= 2L & grepl("[a-z]", tok)]))
    invisible(NULL)
}
k447_clean <- function(x) gsub("[\t\r\n\"]+", " ", as.character(x))
k447_add_terms <- function(x) { k447_env$terms <- unique(c(k447_env$terms, k447_clean(x[!is.na(x)]))); invisible(NULL) }

#' TRUE for each value that may not leave the runner: an identifier pattern, or a value equal (case ignored) to an identifier of the run.
k447_refused <- function(x) {
    x <- as.character(x)
    bad <- rep(FALSE, length(x))
    for (p in K447_PATTERNS) bad <- bad | (!is.na(x) & grepl(p, x))
    bad | (!is.na(x) & tolower(trimws(x)) %in% k447_env$universe)
}

#' A line for the job log: every word that is an identifier of the run, a word of one, or looks like one is replaced by [x];
#' a line that still matches an identifier pattern is withheld whole.
k447_safe_line <- function(line) {
    line <- gsub("[\t\r\n]+", " ", paste(as.character(line), collapse = " "))
    tokens <- unique(unlist(strsplit(line, "[^A-Za-z0-9_.:-]+"))); tokens <- tokens[nzchar(tokens)]
    bare <- tolower(sub("[.:]+$", "", tokens))
    bad <- tokens[k447_refused(tokens) | bare %in% k447_env$universe | bare %in% k447_env$tokens]
    for (t in bad[order(-nchar(bad))]) line <- gsub(t, "[x]", line, fixed = TRUE)
    if (any(vapply(K447_PATTERNS, function(p) grepl(p, line), logical(1)))) "[withheld]" else substr(line, 1L, 300L)
}

k447_log <- function(...) {
    line <- paste0(..., collapse = "")
    if (is.null(k447_env$log)) cat(line, "\n", sep = "") else cat(line, "\n", sep = "", file = k447_env$log, append = TRUE)
    invisible(NULL)
}

#' One stage: its start, end and seconds go to the stage log; an error is recorded (its message only after the scan) and the
#' run goes on with the stages that do not need it.
k447_stage <- function(name, fn) {
    k447_log("STAGE ", name, ": start")
    t0 <- proc.time()[["elapsed"]]
    ok <- tryCatch({ fn(); TRUE }, error = function(e) {
        k447_env$failed <- c(k447_env$failed, name)
        message("KIT-447 stage ", name, " failed: ", conditionMessage(e))
        k447_log("STAGE ", name, ": FAILED: ", k447_safe_line(conditionMessage(e)))
        FALSE
    })
    if (ok) k447_log("STAGE ", name, ": ok (", round(proc.time()[["elapsed"]] - t0), " s)")
    invisible(ok)
}

k447_note <- function(check, value, status = "INFO", detail = "") {
    one <- function(x) k447_clean(paste(as.character(x), collapse = ";"))
    k447_env$instrument[[length(k447_env$instrument) + 1L]] <- data.frame(check = one(check), value = one(value), status = as.character(status)[[1L]],
        detail = one(detail), stringsAsFactors = FALSE)
    if (!identical(status, "INFO")) k447_log("CHECK ", status, ": ", check)   # the label is fixed text of this code
    invisible(NULL)
}
k447_check <- function(check, pass, value = "", detail = "") k447_note(check, value, if (isTRUE(pass)) "PASS" else "FAIL", detail)

k447_read_schema <- function(file) {
    s <- utils::read.delim(file, stringsAsFactors = FALSE, check.names = FALSE, quote = "")
    if (!all(c("table", "column", "kind") %in% names(s))) stop("the schema needs the columns table, column and kind")
    s
}

#' Does a column hold only what its kind allows? Returns "" or the reason.
k447_kind_problem <- function(v, kind, table) {
    if (is.list(v)) return("a list column")
    if (kind == "num") return(if (is.numeric(v)) "" else "not numeric")
    if (kind == "int") return(if (is.numeric(v) && all(is.na(v) | v == round(v))) "" else "not whole numbers")
    if (kind == "flag") return(if (is.logical(v)) "" else "not logical")
    v <- as.character(v)
    if (startsWith(kind, "enum:")) {
        allowed <- strsplit(sub("^enum:", "", kind), "|", fixed = TRUE)[[1L]]
        return(if (all(is.na(v) | v %in% allowed)) "" else "a value outside its fixed set")
    }
    if (kind == "term_id") return(if (all(is.na(v) | grepl(K447_TERM_ID, v))) "" else "not a term id")
    if (kind == "term_name") return(if (all(is.na(v) | v %in% k447_env$terms)) "" else "a term name that is not in the term list")
    if (kind == "text") {
        if (!startsWith(table, "instrument")) return("free text outside an instrument table")
        return(if (any(k447_refused(v))) "an identifier in free text" else "")
    }
    "an unknown kind"
}

#' The only writer of an uploaded table: the columns and kinds of the committed schema, nothing else.
k447_write <- function(x, table, out, schema) {
    sc <- schema[schema$table == table, , drop = FALSE]
    if (!nrow(sc)) stop("no schema for the table ", table)
    if (!is.data.frame(x)) stop("the table ", table, " is not a data frame")
    if (!setequal(names(x), sc$column)) stop("the columns of the table ", table, " differ from the schema")
    x <- x[, sc$column, drop = FALSE]
    for (cn in names(x)) {
        if (is.factor(x[[cn]])) x[[cn]] <- as.character(x[[cn]])
        if (is.character(x[[cn]])) x[[cn]] <- k447_clean(x[[cn]])
        if (is.numeric(x[[cn]])) x[[cn]][is.nan(x[[cn]])] <- NA
        if (is.logical(x[[cn]]) && all(is.na(x[[cn]])) && sc$kind[match(cn, sc$column)] %in% c("num", "int")) x[[cn]] <- as.numeric(x[[cn]])
    }
    for (i in seq_len(nrow(sc))) {
        why <- k447_kind_problem(x[[sc$column[[i]]]], sc$kind[[i]], table)
        if (nzchar(why)) stop("table ", table, ", column ", i, ": ", why)
    }
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    utils::write.table(x, file.path(out, paste0(table, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(TRUE)
}

#' The last step before an upload: every file of the folder is a schema table that still passes its schema, or one of the plain
#' text files named here (pattern scan only). A cell is a number, a flag, a value of the column's fixed set, a term id, a term name of
#' the term list, or (instrument tables only) free text that passed the identifier scan; nothing else can be in a table. Returns the
#' problems (file and reason, no value); an empty vector means the folder may be uploaded.
k447_guard <- function(out, schema, text_files = c("sessionInfo.txt", "stage-log.txt")) {
    problems <- character()
    files <- list.files(out, recursive = TRUE, all.files = TRUE, no.. = TRUE)
    for (f in files) {
        path <- file.path(out, f)
        if (f %in% text_files) {
            lines <- readLines(path, warn = FALSE)
            hit <- vapply(K447_PATTERNS, function(p) any(grepl(p, lines)), logical(1))
            if (any(hit)) problems <- c(problems, paste0(f, ": an identifier pattern (", paste(names(hit)[hit], collapse = ", "), ")"))
            next
        }
        table <- sub("\\.tsv$", "", f)
        sc <- schema[schema$table == table, , drop = FALSE]
        if (!grepl("\\.tsv$", f) || grepl("/", f, fixed = TRUE) || !nrow(sc)) { problems <- c(problems, paste0(f, ": not a table of the schema")); next }
        x <- tryCatch(utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, quote = "", colClasses = "character", na.strings = "NA"),
            error = function(e) NULL)
        if (is.null(x)) { problems <- c(problems, paste0(f, ": unreadable")); next }
        if (!setequal(names(x), sc$column)) { problems <- c(problems, paste0(f, ": columns differ from the schema")); next }
        for (i in seq_len(nrow(sc))) {
            v <- x[[sc$column[[i]]]]; kind <- sc$kind[[i]]
            if (kind %in% c("num", "int")) { if (any(!is.na(v) & is.na(suppressWarnings(as.numeric(v))))) problems <- c(problems, paste0(f, ": column ", i, " is not numeric")); next }
            if (kind == "flag") { if (any(!is.na(v) & !v %in% c("TRUE", "FALSE"))) problems <- c(problems, paste0(f, ": column ", i, " is not logical")); next }
            why <- k447_kind_problem(v, kind, table)
            if (nzchar(why)) problems <- c(problems, paste0(f, ": column ", i, ": ", why))
        }
    }
    unique(problems)
}

# --- small statistics ---------------------------------------------------------------------------------------------------------
k447_bh <- function(p) stats::p.adjust(p, "BH")

#' Signed z of a two-sided p and an effect sign; finite for every p above 0 (a p of 0 is set to the smallest positive double).
k447_signed_z <- function(effect, p) {
    p <- pmax(as.numeric(p), .Machine$double.xmin)
    sign(as.numeric(effect)) * stats::qnorm(p / 2, lower.tail = FALSE)
}

k447_wilson <- function(x, n, level = 0.95) {
    if (is.na(n) || n == 0) return(c(NA_real_, NA_real_))
    z <- stats::qnorm(1 - (1 - level) / 2); p <- x / n
    centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
    half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    c(max(0, centre - half), min(1, centre + half))
}
k447_exact <- function(x, n) if (is.na(n) || n == 0) c(NA_real_, NA_real_) else as.numeric(stats::binom.test(x, n)$conf.int)
k447_spearman <- function(a, b) {
    ok <- is.finite(a) & is.finite(b); n <- sum(ok)
    if (n < 4L) return(c(n = n, rho = NA_real_, lo = NA_real_, hi = NA_real_))
    r <- suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman"))
    z <- atanh(max(min(r, 1 - 1e-12), -1 + 1e-12)); h <- stats::qnorm(0.975) / sqrt(n - 3)
    c(n = n, rho = r, lo = tanh(z - h), hi = tanh(z + h))
}
k447_band <- function(rho) if (is.na(rho)) NA_character_ else if (rho >= 0.8) "high" else if (rho >= 0.5) "moderate" else "low"

#' Concordance at the top: both lists ordered by p, then by the absolute statistic (largest first), then by identifier; the share of the
#' first k of one list that is among the first k of the other; chance is k / N.
k447_cat <- function(id, p_a, stat_a, p_b, stat_b, ks = K447$cat_k) {
    n <- length(id)
    oa <- id[order(p_a, -abs(stat_a), id)]; ob <- id[order(p_b, -abs(stat_b), id)]
    ks <- ks[ks <= floor(n / 2)]
    if (!length(ks)) return(data.frame(k = integer(), overlap = integer(), cat = numeric(), chance = numeric()))
    data.frame(k = ks, overlap = vapply(ks, function(k) length(intersect(oa[seq_len(k)], ob[seq_len(k)])), integer(1)),
        cat = vapply(ks, function(k) length(intersect(oa[seq_len(k)], ob[seq_len(k)])) / k, numeric(1)), chance = ks / n)
}

#' The 2 x 2 table of two calls on the same features, Jaccard, and each list's recovery by the other with Wilson intervals.
k447_overlap <- function(ours, theirs) {
    ours <- as.logical(ours); theirs <- as.logical(theirs)
    n11 <- sum(ours & theirs); n10 <- sum(ours & !theirs); n01 <- sum(!ours & theirs); n00 <- sum(!ours & !theirs)
    w1 <- k447_wilson(n11, n11 + n01); w2 <- k447_wilson(n11, n11 + n10)
    data.frame(both = n11, ours_only = n10, theirs_only = n01, neither = n00,
        jaccard = if (n11 + n10 + n01 > 0) n11 / (n11 + n10 + n01) else NA_real_,
        theirs_found_by_ours = if (n11 + n01 > 0) n11 / (n11 + n01) else NA_real_, theirs_lo = w1[[1L]], theirs_hi = w1[[2L]],
        ours_found_by_theirs = if (n11 + n10 > 0) n11 / (n11 + n10) else NA_real_, ours_lo = w2[[1L]], ours_hi = w2[[2L]])
}

#' Ordinary least squares, one feature per row of Y, the same design X for all (rows with a missing value left out per feature; a
#' design column that is all zero for a feature is dropped, as lm drops it). Returns est, t, p, df, n of the coefficient `coef`.
k447_ols <- function(Y, X, coef) {
    if (!coef %in% colnames(X)) stop("the design has no column ", coef)
    cc <- stats::complete.cases(X)
    res <- matrix(NA_real_, nrow(Y), 5L, dimnames = list(rownames(Y), c("est", "t", "p", "df", "n")))
    for (i in seq_len(nrow(Y))) {
        y <- as.numeric(Y[i, ]); ok <- cc & !is.na(y)
        res[i, "n"] <- sum(ok)
        Xo <- X[ok, , drop = FALSE]
        Xo <- Xo[, colSums(Xo != 0) > 0, drop = FALSE]
        j <- match(coef, colnames(Xo)); df <- sum(ok) - ncol(Xo)
        if (is.na(j) || df < 1L) next
        q <- qr(Xo)
        if (q$rank < ncol(Xo)) next
        b <- qr.coef(q, y[ok])
        s2 <- sum((y[ok] - drop(Xo %*% b))^2) / df
        se <- sqrt(s2 * chol2inv(qr.R(q))[j, j])
        t <- b[[j]] / se
        res[i, c("est", "t", "p", "df")] <- c(b[[j]], t, 2 * stats::pt(-abs(t), df), df)
    }
    as.data.frame(res)
}

#' Ordinary least squares of one outcome on each feature in turn plus the columns of Z; the feature's coefficient is returned.
k447_ols_x <- function(outcome, Y, Z) {
    cz <- stats::complete.cases(Z) & !is.na(outcome)
    res <- matrix(NA_real_, nrow(Y), 5L, dimnames = list(rownames(Y), c("est", "t", "p", "df", "n")))
    for (i in seq_len(nrow(Y))) {
        x <- as.numeric(Y[i, ]); ok <- cz & !is.na(x)
        res[i, "n"] <- sum(ok)
        Xo <- cbind(Z[ok, , drop = FALSE], feature = x[ok])
        Xo <- Xo[, colSums(Xo != 0) > 0, drop = FALSE]
        j <- match("feature", colnames(Xo)); df <- sum(ok) - ncol(Xo)
        if (is.na(j) || df < 1L) next
        q <- qr(Xo)
        if (q$rank < ncol(Xo)) next
        b <- qr.coef(q, outcome[ok])
        s2 <- sum((outcome[ok] - drop(Xo %*% b))^2) / df
        se <- sqrt(s2 * chol2inv(qr.R(q))[j, j])
        t <- b[[j]] / se
        res[i, c("est", "t", "p", "df")] <- c(b[[j]], t, 2 * stats::pt(-abs(t), df), df)
    }
    as.data.frame(res)
}

#' A design matrix that keeps the rows with a missing covariate (as rows of NA), so it stays aligned with the data.
k447_design <- function(formula, data) {
    mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
    stats::model.matrix(formula, mf)
}

# --- identifiers ----------------------------------------------------------------------------------------------------------------
#' The first UniProt accession of a protein group (isoform suffix removed); NA when it has none. The package's own rule.
k447_first_accession <- function(raw) {
    pat <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
    vapply(as.character(raw), function(v) {
        if (is.na(v)) return(NA_character_)
        tokens <- sub("-[0-9]+$", "", trimws(strsplit(v, "[;|,]")[[1L]]))
        tokens <- tokens[grepl(pat, tokens)]
        if (length(tokens)) tokens[[1L]] else NA_character_
    }, character(1), USE.NAMES = FALSE)
}
k447_name_key <- function(x) gsub("[^a-z0-9]+", "", tolower(as.character(x)))

#' Match our identifiers with theirs: exactly first, then on the key (lower case, letters and digits) when that key is unique on both
#' sides. Returns the index into `theirs` for each of `ours` (NA: no match) and how each match was made.
k447_match <- function(ours, theirs) {
    idx <- match(ours, theirs); how <- ifelse(is.na(idx), NA_character_, "exact")
    ko <- k447_name_key(ours); kt <- k447_name_key(theirs)
    uo <- !(ko %in% ko[duplicated(ko)]); ut <- !(kt %in% kt[duplicated(kt)])
    free <- which(is.na(idx) & uo & nzchar(ko))
    cand <- match(ko[free], ifelse(ut, kt, NA_character_))
    take <- !is.na(cand) & !(cand %in% idx)
    idx[free[take]] <- cand[take]; how[free[take]] <- "key"
    dup <- duplicated(idx) & !is.na(idx)
    idx[dup] <- NA_integer_; how[dup] <- NA_character_
    list(index = idx, how = how)
}

# --- DA sources (every one: identifier, signed statistic with up = higher in ICU, p, BH within the view) -------------------------
k447_da_frame <- function(id, effect, stat, p) {
    d <- data.frame(id = as.character(id), effect = as.numeric(effect), stat = as.numeric(stat), p = as.numeric(p), stringsAsFactors = FALSE)
    d <- d[!is.na(d$id) & nzchar(d$id) & is.finite(d$stat) & is.finite(d$p), , drop = FALSE]
    d <- d[order(d$p, -abs(d$stat), d$id), , drop = FALSE]
    d <- d[!duplicated(d$id), , drop = FALSE]
    d$padj <- k447_bh(d$p)
    rownames(d) <- NULL
    d
}

#' limma on log2 values, design ~ icu.
k447_limma <- function(E, icu) {
    design <- cbind(intercept = 1, icu = as.numeric(icu))
    fit <- limma::eBayes(limma::lmFit(E, design))
    t <- limma::topTable(fit, coef = "icu", number = Inf, sort.by = "none")
    data.frame(effect = t$logFC, stat = t$t, p = t$P.Value, row.names = rownames(E))
}

#' The textbook protein route: reverse, contaminant and site-only rows out, LFQ 0 as missing, log2, seen in at least `min_seen` patients.
k447_std_protein <- function(pg, patients, icu, min_seen = 50L) {
    flag <- function(col) if (col %in% names(pg)) pg[[col]] %in% "+" else rep(FALSE, nrow(pg))
    keep <- !(flag("Reverse") | flag("Potential contaminant") | flag("Only identified by site"))
    cols <- paste("LFQ intensity", patients)
    if (!all(cols %in% names(pg))) stop("the protein table lacks an LFQ column of the analysis set")
    E <- as.matrix(pg[keep, cols, drop = FALSE]); storage.mode(E) <- "double"
    E[!is.finite(E) | E <= 0] <- NA; E <- log2(E)
    id <- k447_first_accession(pg[["Majority protein IDs"]][keep])
    seen <- rowSums(!is.na(E)) >= min_seen & !is.na(id)
    E <- E[seen, , drop = FALSE]; id <- id[seen]
    rownames(E) <- make.unique(id)
    r <- k447_limma(E, icu)
    list(da = k447_da_frame(id, r$effect, r$stat, r$p), tested = nrow(E), groups = sum(keep))
}

#' The textbook RNA route: filterByExpr, TMM, voom, limma; design ~ icu.
k447_std_rna <- function(counts, icu) {
    design <- cbind(intercept = 1, icu = as.numeric(icu))
    y <- edgeR::DGEList(counts = counts)
    keep <- edgeR::filterByExpr(y, group = factor(icu))
    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- edgeR::calcNormFactors(y, method = "TMM")
    v <- limma::voom(y, design)
    fit <- limma::eBayes(limma::lmFit(v, design))
    t <- limma::topTable(fit, coef = "icu", number = Inf, sort.by = "none")
    list(da = k447_da_frame(rownames(v$E), t$logFC, t$t, t$P.Value), tested = sum(keep), genes = nrow(counts))
}

#' The package's counted DA table of one ome: BH within contrast and assay (the frozen rule), the signed z, the app's own call.
k447_pkg_da <- function(da, protein = FALSE) {
    need <- c("feature_id", "assay", "contrast", "log2fc", "p")
    if (!all(need %in% names(da))) stop("the counted DA table lacks a column")
    ok <- is.finite(da$p) & is.finite(da$log2fc)
    da <- da[ok, , drop = FALSE]
    da$padj_frozen <- stats::ave(da$p, paste(da$contrast, da$assay, sep = "\r"), FUN = function(x) stats::p.adjust(x, "BH"))
    called <- if ("called_own" %in% names(da)) toupper(as.character(da$called_own)) %in% c("TRUE", "T", "1") else rep(NA, nrow(da))
    id <- if (protein) k447_first_accession(da$feature_id) else as.character(da$feature_id)
    z <- k447_signed_z(da$log2fc, da$p)
    full <- data.frame(id = id, feature_id = as.character(da$feature_id), effect = da$log2fc, stat = z, p = da$p, padj = da$padj_frozen,
        called = called, stringsAsFactors = FALSE)
    d <- full[!is.na(full$id) & nzchar(full$id), , drop = FALSE]
    d <- d[order(d$p, -abs(d$stat), d$id), , drop = FALSE]
    d <- d[!duplicated(d$id), , drop = FALSE]; rownames(d) <- NULL
    list(da = d, rows = nrow(da), bh_rows = sum(da$padj_frozen < K447$alpha), app_rows = if (all(is.na(called))) NA_integer_ else sum(called, na.rm = TRUE),
        zero_p = sum(da$p == 0), tied = mean(duplicated(z) | duplicated(z, fromLast = TRUE)),
        contrasts = paste(sort(unique(as.character(da$contrast))), collapse = ";"), no_id = sum(is.na(id) | !nzchar(id)))
}

# --- enrichment methods on one family ----------------------------------------------------------------------------------------------
#' The sets of one source restricted to a universe and to the family's size rule.
k447_family <- function(sets, universe, min_size = K447$min_set, max_size = K447$max_set) {
    s <- lapply(sets, function(g) intersect(g, universe))
    n <- lengths(s)
    s[n >= min_size & n <= max_size]
}

k447_ora <- function(da, sets, alpha = K447$alpha) {
    universe <- da$id; N <- length(universe)
    lists <- list(up = da$id[da$padj < alpha & da$stat > 0], down = da$id[da$padj < alpha & da$stat < 0])
    lists$union <- union(lists$up, lists$down)
    m <- lengths(sets)
    do.call(rbind, lapply(names(lists), function(l) {
        k <- vapply(sets, function(g) length(intersect(g, lists[[l]])), integer(1))
        p <- stats::phyper(k - 1, m, N - m, length(lists[[l]]), lower.tail = FALSE)
        data.frame(set = names(sets), method = "ora", list = l, members = as.integer(m), statistic = as.numeric(k),
            direction = c(up = "up", down = "down", union = "both")[[l]], p = p, p_adj = k447_bh(p), family = length(sets), stringsAsFactors = FALSE)
    }))
}

k447_gsea <- function(da, sets) {
    d <- da[order(-da$stat, -da$effect, da$id), , drop = FALSE]
    stat <- stats::setNames(d$stat, d$id)
    set.seed(K447$seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    r <- suppressWarnings(fgsea::fgseaMultilevel(pathways = sets, stats = stat, minSize = K447$min_set, maxSize = K447$max_set, eps = K447$eps,
        scoreType = "std", BPPARAM = BiocParallel::SerialParam()))
    r <- as.data.frame(r)[, c("pathway", "pval", "NES", "size"), drop = FALSE]
    data.frame(set = r$pathway, method = "gsea", list = "ranked", members = as.integer(r$size), statistic = as.numeric(r$NES),
        direction = ifelse(is.na(r$NES), NA_character_, ifelse(r$NES > 0, "up", "down")), p = r$pval, p_adj = k447_bh(r$pval), family = length(sets),
        stringsAsFactors = FALSE)
}

k447_camera_pr <- function(da, sets) {
    stat <- stats::setNames(da$stat, da$id)
    idx <- lapply(sets, function(g) match(g, names(stat)))
    r <- limma::cameraPR(stat, idx, use.ranks = FALSE, inter.gene.cor = 0.01, sort = FALSE)
    effect <- vapply(idx, function(i) mean(stat[i]) - mean(stat[-i]), numeric(1))
    data.frame(set = names(sets), method = "camera", list = "ranked", members = as.integer(r$NGenes), statistic = unname(effect),
        direction = tolower(as.character(r$Direction)), p = r$PValue, p_adj = k447_bh(r$PValue), family = length(sets), stringsAsFactors = FALSE)
}

#' Is a target's threshold met in one cell, by the frozen functions (lib.R of the benchmark): `rows` are the cell's rows of the set.
#' Over-representation: a directional target reads the list of its direction, the non-directional one the union list only.
k447_met <- function(rows, expected) {
    if (!expected %in% c("up", "down", "nondirectional")) return(NA)
    if (!nrow(rows)) return(FALSE)
    if (identical(rows$method[[1L]], "ora")) rows <- rows[rows$list == (if (expected == "nondirectional") "union" else expected), , drop = FALSE]
    rows <- rows[!is.na(rows$direction) & !is.na(rows$p_adj), , drop = FALSE]
    if (!nrow(rows)) return(FALSE)
    any(k347_recovered(rows$p_adj, k347_direction_icu(rows$direction, 1), expected))
}

#' Every method on every source of sets for one DA table; one row per set, method and list.
k447_cell <- function(da, sets_by_source, methods = c("ora", "gsea", "camera")) {
    out <- list()
    for (src in names(sets_by_source)) {
        fam <- k447_family(sets_by_source[[src]], da$id)
        if (!length(fam)) next
        for (m in methods) {
            r <- switch(m, ora = k447_ora(da, fam), gsea = k447_gsea(da, fam), camera = k447_camera_pr(da, fam))
            r$source <- src
            out[[length(out) + 1L]] <- r
        }
    }
    if (length(out)) do.call(rbind, out) else NULL
}

#' The decision of the protein view (declared before the run): counts of the scored targets met, out of 3.
k447_decision <- function(P, S, K, O) {
    outcome <- if (P >= 2L) "A" else if (S <= 1L && K <= 1L) "B" else "C"
    data.frame(P_dauth_gsea = P, S_dstd_gsea = S, K_dpkg_gsea = K, O_dauth_ora = O, outcome = outcome,
        under_A_package_da = if (outcome == "A") (if (K >= 2L) "da_carries_targets" else "da_or_preprocessing") else "not_applicable",
        under_A_authors_kind = if (outcome == "A") (if (O >= 2L) "ora_meets_on_authors_data" else "ora_misses_on_authors_data") else "not_applicable",
        stringsAsFactors = FALSE)
}

# --- membership (g:Profiler; one call per source, the calibration unit's own options) ----------------------------------------------
k447_gost_members <- function(ids, sources, exclude_iea = FALSE, chunk = Inf) {
    # One call per data source with every identifier of the list, as the benchmark's calibration unit calls it. gprofiler2 lists one
    # input per gene in `intersection` (the first of the query), so a list is never mixed with another list's identifiers, and it is
    # not cut into blocks unless `chunk` says so (the self-test's comparison only).
    ids <- unique(ids[!is.na(ids) & nzchar(ids)])
    blocks <- if (is.finite(chunk)) split(ids, ceiling(seq_along(ids) / chunk)) else list(ids)
    out <- list(sets = list(), names = character(), version = NA_character_)
    for (src in sources) {
        members <- list()
        for (block in blocks) {
            r <- gprofiler2::gost(query = block, organism = "hsapiens", ordered_query = FALSE, sources = src, user_threshold = 1,
                correction_method = "fdr", exclude_iea = exclude_iea, domain_scope = "custom", custom_bg = block, significant = FALSE, evcodes = TRUE)
            if (is.null(r) || is.null(r$result) || !nrow(r$result)) next
            out$version <- as.character(r$meta$version %||% NA_character_)
            res <- r$result[, c("term_id", "term_name", "intersection")]
            rm(r); gc()
            got <- lapply(strsplit(as.character(res$intersection), ",", fixed = TRUE), function(g) intersect(g, block))
            for (i in seq_along(got)) members[[as.character(res$term_id[[i]])]] <- c(members[[as.character(res$term_id[[i]])]], got[[i]])
            out$names <- c(out$names, stats::setNames(as.character(res$term_name), as.character(res$term_id)))
            rm(res, got); gc()
        }
        if (!length(members)) stop("g:Profiler returned no sets for the source ", src)
        out$sets[[src]] <- lapply(members, unique)
    }
    out$names <- out$names[!duplicated(names(out$names))]
    out
}

# --- the authors' database ------------------------------------------------------------------------------------------------------
K447_OMES <- c(protein = 1L, lipid = 2L, metabolite = 3L, targeted = 4L, rna = 5L)

#' Their normalised data, one matrix per omic (biomolecule x kept raw file of a patient), the biomolecules of their stored ICU test;
#' their covariates; their stored tests; the metadata their enrichment uses. The query is their own (rawfiles.keep = 1, the join to the
#' patient table), with the biomolecules taken from the stored ICU test instead of the keep flag.
k447_their <- function(db_path) {
    db <- DBI::dbConnect(RSQLite::SQLite(), db_path, flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(db), add = TRUE)
    num <- function(x) suppressWarnings(as.numeric(as.character(x)))
    cov <- DBI::dbGetQuery(db, "SELECT sample_id, CAST(COVID AS TEXT) AS covid, CAST(ICU_1 AS TEXT) AS icu, CAST(Gender AS TEXT) AS gender, CAST(Age_less_than_90 AS TEXT) AS age, CAST(Hospital_free_days_45 AS TEXT) AS hfd FROM deidentified_patient_metadata")
    for (v in c("covid", "icu", "age", "hfd")) cov[[v]] <- num(cov[[v]])
    cov$gender[is.na(cov$gender)] <- ""
    bio <- DBI::dbGetQuery(db, "SELECT biomolecule_id, standardized_name, omics_id, keep FROM biomolecules")
    pv <- DBI::dbGetQuery(db, "SELECT biomolecule_id, comparison, effect_size, p_value, q_value FROM pvalues WHERE test = 'LR_test' AND comparison IN ('ICU', 'Hospital_free_days_45')")
    meta <- DBI::dbGetQuery(db, "SELECT biomolecule_id, CAST(metadata_type AS TEXT) AS type, CAST(metadata_value AS TEXT) AS value FROM metadata WHERE metadata_type IN ('GO_biological_process', 'Larger_class', 'Lipid Class', 'gene_name', 'KEGG')")
    omes <- list()
    tables <- c(proteomics = "proteomics", lipidomics = "lipidomics", metabolomics = "metabolomics", transcriptomics = "transcriptomics")
    for (t in tables) {
        q <- sprintf(paste("SELECT f.rawfile_id AS rawfile_id, f.sample_id AS sample_id, m.biomolecule_id AS biomolecule_id, m.normalized_abundance AS value",
            "FROM %s_measurements m JOIN %s_runs r ON r.replicate_id = m.replicate_id JOIN rawfiles f ON f.rawfile_id = r.rawfile_id",
            "JOIN deidentified_patient_metadata d ON d.sample_id = f.sample_id",
            "WHERE f.keep = 1 AND m.biomolecule_id IN (SELECT biomolecule_id FROM pvalues WHERE comparison = 'ICU')"), t, t)
        long <- DBI::dbGetQuery(db, q)
        long$omics_id <- bio$omics_id[match(long$biomolecule_id, bio$biomolecule_id)]
        for (o in sort(unique(long$omics_id))) {
            part <- long[long$omics_id == o, , drop = FALSE]
            bi <- sort(unique(part$biomolecule_id)); raw <- sort(unique(part$rawfile_id))
            at <- cbind(match(part$biomolecule_id, bi), match(part$rawfile_id, raw))
            M <- matrix(NA_real_, length(bi), length(raw), dimnames = list(as.character(bi), as.character(raw)))
            M[at] <- as.numeric(part$value)
            omes[[names(K447_OMES)[match(o, K447_OMES)]]] <- list(M = M, rawfile_id = raw,
                sample_id = part$sample_id[match(raw, part$rawfile_id)], cells = nrow(part),
                repeated_cells = sum(duplicated(at[, 1L] * (length(raw) + 1) + at[, 2L])))
        }
        rm(long); gc()
    }
    list(cov = cov, bio = bio, pv = pv, meta = meta, omes = omes)
}

#' Their matrix on a set of patients: one column per patient (the mean of the patient's kept runs), in the order of `sample_ids`.
k447_their_patients <- function(ome, sample_ids) {
    cols <- lapply(sample_ids, function(s) which(ome$sample_id == s))
    M <- vapply(cols, function(j) if (length(j) == 1L) ome$M[, j] else if (length(j)) rowMeans(ome$M[, j, drop = FALSE], na.rm = TRUE) else rep(NA_real_, nrow(ome$M)),
        numeric(nrow(ome$M)))
    if (is.null(dim(M))) M <- matrix(M, nrow = nrow(ome$M))
    rownames(M) <- rownames(ome$M)
    list(M = M, present = sum(lengths(cols) > 0L))
}

#' Their stored ICU test refitted on their rows (one per kept raw file, sample 54 out): the sign of the ICU coefficient, F = t^2.
k447_refit_icu <- function(ome, cov) {
    cv <- cov[match(ome$sample_id, cov$sample_id), , drop = FALSE]
    use <- !is.na(cv$sample_id) & cv$sample_id != 54
    X <- k447_design(~ covid + icu + gender + age, data.frame(covid = cv$covid, icu = cv$icu, gender = factor(cv$gender), age = cv$age)[use, , drop = FALSE])
    r <- k447_ols(ome$M[, use, drop = FALSE], X, "icu")
    r$F <- r$t^2
    r
}

#' Their HFD-45 model refitted on their rows: the coefficient of the abundance; `severity` is its sign reversed (fewer free days = more severe).
k447_refit_hfd <- function(ome, cov) {
    cv <- cov[match(ome$sample_id, cov$sample_id), , drop = FALSE]
    use <- !is.na(cv$sample_id) & cv$sample_id != 54
    Z <- k447_design(~ age + gender, data.frame(age = cv$age, gender = factor(cv$gender))[use, , drop = FALSE])
    r <- k447_ols_x(cv$hfd[use], ome$M[, use, drop = FALSE], Z)
    r$severity_t <- -r$t
    r
}

#' Share of features whose refit agrees with the stored value: `rel` (relative difference at most tol) or `log10` (absolute difference of log10 at most tol).
k447_reproduced <- function(refit, stored, how = c("rel", "log10"), tol = 0.01) {
    how <- match.arg(how)
    ok <- is.finite(refit) & is.finite(stored) & stored > 0 & refit > 0
    d <- if (how == "rel") abs(refit[ok] - stored[ok]) / stored[ok] else abs(log10(refit[ok]) - log10(stored[ok]))
    c(n = sum(ok), within = sum(d <= tol), share = if (sum(ok)) mean(d <= tol) else NA_real_)
}

# --- permutation null of the largest R squared over factors ------------------------------------------------------------------------
k447_r2 <- function(x, g) { m <- tapply(x, g, mean); n <- tapply(x, g, length); b <- sum(n * (m - mean(x))^2); b / sum((x - mean(x))^2) }
k447_max_r2_null <- function(F, icu, sex, n = K447$shuffles, seed = K447$seed) {
    obs <- apply(F, 2L, k447_r2, g = icu)
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    strata <- split(seq_along(icu), sex)
    null <- vapply(seq_len(n), function(i) {
        g <- icu
        for (idx in strata) g[idx] <- icu[idx][sample.int(length(idx))]
        max(apply(F, 2L, k447_r2, g = g))
    }, numeric(1))
    list(observed = obs, null = null)
}

#' Mean pairwise correlation of the members of each set (rows of y by identifier), in total and after removing the group means.
k447_coexpression <- function(y, sets, group) {
    centre <- function(m) m - rowMeans(m)
    resid <- y
    for (g in unique(group)) resid[, group == g] <- centre(y[, group == g, drop = FALSE])
    mean_cor <- function(m) { c <- suppressWarnings(stats::cor(t(m))); mean(c[upper.tri(c)], na.rm = TRUE) }
    do.call(rbind, lapply(names(sets), function(s) {
        i <- match(sets[[s]], rownames(y)); i <- i[!is.na(i)]
        sd_ok <- apply(y[i, , drop = FALSE], 1L, stats::sd) > 0
        i <- i[sd_ok]
        if (length(i) < 3L) return(NULL)
        data.frame(set = s, members = length(i), mean_cor_within_group = mean_cor(resid[i, , drop = FALSE]), mean_cor_total = mean_cor(y[i, , drop = FALSE]),
            stringsAsFactors = FALSE)
    }))
}
