# KIT-167 B3: the scoring of V8 (E8a, E8c, E8b, E8h, E8d), the exact intervals, the distinct
# wrong-partner events, and V9's share and delete-one jackknife values (sections 6.1, 6.3, 6.5).
# Pure functions on small tables, so the hand-computed cases test them without the engine.
#
# A `calls` table has one row per strain protein: key, class (`<kind>|r<rate>|i<indel>|<source>`, or
# `<kind>|<source>` for fusions and the disjoint construction; K167M-01), called (the mapping called
# it one_to_one), partner (reference_accession_used or NA), pident, status (map_status), cand (the
# top hit is a candidate in R'). The harness-facing metric functions (k167Metric*) read the standard scored rows
# instead: the mapping kernel writes each strain protein as a DA row whose `estimate` is the
# partner's code in K167_ACC_ORDER (the sorted accessions of the full reference), `p` the pair's
# identity / 100 (1 without a partner) and `s_own` 0 for a one_to_one call, 1 otherwise.

K167_E8A_KINDS <- c("a", "c_orig")
K167_EXPECTED_STATUS <- c(c_orig = "one_to_one", c_copy = "many_to_one", d = "below_threshold",
                          e = "below_threshold", f = "below_threshold")

K167_RANGE_MAX <- 0.10   # the criteria of E8a and E8c apply to the rates up to 10 percent
K167_RATE_ROWS <- c(2L, 5L, 10L, 20L)

k167ClassKind <- function(class) sub("\\|.*$", "", as.character(class))
k167ClassSource <- function(class) sub("^.*\\|", "", as.character(class))
k167ClassField <- function(class, i, pattern) {
    parts <- strsplit(as.character(class), "|", fixed = TRUE)
    vapply(parts, function(p) if (length(p) == 4L && grepl(pattern, p[[i]])) substring(p[[i]], 2L) else NA_character_, "")
}
#' The rate (fraction) and indel (0/1) a class carries; NA for a class without them
k167ClassRate <- function(class) as.integer(k167ClassField(class, 2L, "^r[0-9]+$")) / 100
k167ClassIndel <- function(class) as.integer(k167ClassField(class, 3L, "^i[01]$"))
k167InRange <- function(class) {
    r <- k167ClassRate(class)
    !is.na(r) & r <= K167_RANGE_MAX + 1e-9
}

#' Per-rate and per-indel rows as status fields `<prefix>_r02`, `<prefix>_i0` (descriptive; the indel rows
#' are over the rates in the criterion's range)
k167RateFields <- function(class, selected, hit, n_name, hit_name) {
    r <- round(100 * k167ClassRate(class))
    ind <- k167ClassIndel(class)
    f <- list()
    for (k in K167_RATE_ROWS) {
        i <- selected & r %in% k
        f[[sprintf("%s_r%02d", n_name, k)]] <- sum(i)
        f[[sprintf("%s_r%02d", hit_name, k)]] <- sum(i & hit)
    }
    for (v in 0:1) {
        i <- selected & k167InRange(class) & ind %in% v
        f[[sprintf("%s_i%d", n_name, v)]] <- sum(i)
        f[[sprintf("%s_i%d", hit_name, v)]] <- sum(i & hit)
    }
    unlist(f)
}

#' One-sided exact (Clopper-Pearson) upper limit; level 0.975 gives the one-sided 97.5 percent limit
k167ExactUpper <- function(x, n, level = 0.975) {
    if (n <= 0L) return(NA_real_)
    if (x >= n) return(1)
    stats::qbeta(level, x + 1, n - x)
}

#' Two-sided exact (Clopper-Pearson) interval
k167ExactCI <- function(x, n, conf = 0.95) {
    a <- 1 - conf
    c(lower = if (x <= 0L) 0 else stats::qbeta(a / 2, x, n - x + 1),
      upper = if (x >= n) 1 else stats::qbeta(1 - a / 2, x + 1, n - x))
}

#' The number of distinct wrong-partner events: connected components of the graph on accessions
#' whose edges join a wrong call's source to its partner (a two-call swap is one event)
k167WrongEvents <- function(wrong) {
    if (is.null(wrong) || !nrow(wrong)) return(0L)
    nodes <- unique(c(as.character(wrong$source), as.character(wrong$partner)))
    parent <- stats::setNames(seq_along(nodes), nodes)
    find <- function(i) {
        while (parent[[i]] != i) i <- parent[[i]]
        i
    }
    for (k in seq_len(nrow(wrong))) {
        a <- find(match(wrong$source[[k]], nodes))
        b <- find(match(wrong$partner[[k]], nodes))
        if (a != b) parent[[a]] <- b
    }
    length(unique(vapply(seq_along(nodes), find, 1L)))
}

#' The exact limit over events: e events among floor(n / m) calls, m the mean wrong calls per event
k167EventLimit <- function(n_calls, n_wrong, events, level = 0.975) {
    if (events <= 0L) return(list(m = NA_real_, n_eff = n_calls, upper = k167ExactUpper(0L, n_calls, level)))
    m <- n_wrong / events
    n_eff <- as.integer(floor(n_calls / m))
    list(m = m, n_eff = n_eff, upper = k167ExactUpper(events, n_eff, level))
}

#' E8a: wrong-partner calls among the one_to_one calls of class (a) proteins and class (c) originals
k167E8a <- function(calls) {
    kind <- k167ClassKind(calls$class)
    all_a <- kind %in% K167_E8A_KINDS & calls$called %in% TRUE
    src <- k167ClassSource(calls$class)
    wrong_all <- all_a & calls$partner != src
    wrong_all[is.na(wrong_all)] <- FALSE
    sel <- all_a & k167InRange(calls$class)
    wrong <- wrong_all & sel
    w <- data.frame(source = src[wrong], partner = calls$partner[wrong], stringsAsFactors = FALSE)
    list(calls = sum(sel), wrong = sum(wrong), events = k167WrongEvents(w), wrong_keys = calls$key[wrong],
         rate = if (sum(sel)) sum(wrong) / sum(sel) else NA_real_,
         fields = k167RateFields(calls$class, all_a, wrong_all, "calls", "wrong"))
}

#' E8c: recall of class (a) proteins and class (c) originals (groups are class `grp`, outside), rates up to 10 percent
k167E8c <- function(calls) {
    all_c <- k167ClassKind(calls$class) %in% K167_E8A_KINDS
    right_all <- all_c & calls$called %in% TRUE & calls$partner == k167ClassSource(calls$class)
    right_all[is.na(right_all)] <- FALSE
    sel <- all_c & k167InRange(calls$class)
    right <- right_all & sel
    list(n = sum(sel), right = sum(right), rate = if (sum(sel)) sum(right) / sum(sel) else NA_real_,
         fields = k167RateFields(calls$class, all_c, right_all, "n", "right"))
}

#' E8b: class (b) proteins called one_to_one (the counterpart is absent: every call is false);
#' also among those whose source has a candidate hit left in R' (`paralogue_left`, a vector of keys)
k167E8b <- function(calls, paralogue_left = NULL) {
    b <- k167ClassKind(calls$class) == "b"
    called <- b & calls$called %in% TRUE
    left <- if (!is.null(paralogue_left)) calls$key %in% paralogue_left else calls$cand %in% TRUE
    list(n = sum(b), called = sum(called), n_left = sum(b & left), called_left = sum(called & left),
         rate = if (sum(b)) sum(called) / sum(b) else NA_real_)
}

#' E8h: the disjoint construction's one_to_one calls (every one is false), optionally above an identity floor
k167E8h <- function(calls, floor = NULL) {
    h <- k167ClassKind(calls$class) == "h1"
    called <- h & calls$called %in% TRUE
    if (!is.null(floor)) called <- called & !is.na(calls$pident) & calls$pident >= floor
    list(n = sum(h), called = sum(called), pairs = calls[called, c("key", "partner", "pident"), drop = FALSE],
         rate = if (sum(h)) sum(called) / sum(h) else NA_real_)
}

#' E8d: the status of classes (c) to (f) against the expected one
k167E8d <- function(calls) {
    kind <- k167ClassKind(calls$class)
    rows <- lapply(names(K167_EXPECTED_STATUS), function(k) {
        i <- kind == k
        if (!any(i)) return(NULL)
        data.frame(kind = k, expected = K167_EXPECTED_STATUS[[k]], n = sum(i),
                   n_as_expected = sum(calls$status[i] == K167_EXPECTED_STATUS[[k]], na.rm = TRUE),
                   stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) data.frame(kind = character(), expected = character(), n = integer(), n_as_expected = integer())
    else out
}

#' A calls table from a mapping (strain_accession, reference_accession_used, map_status, pident) and a truth table
k167MakeCalls <- function(mapping, truth) {
    m <- match(truth$key, mapping$strain_accession)
    data.frame(key = truth$key, class = truth$class, called = mapping$map_status[m] %in% "one_to_one",
               partner = mapping$reference_accession_used[m],
               pident = if (is.null(mapping$pident)) NA_real_ else mapping$pident[m],
               status = mapping$map_status[m],
               cand = if (is.null(mapping$top_hit_is_candidate)) NA else mapping$top_hit_is_candidate[m] %in% TRUE,
               stringsAsFactors = FALSE)
}

# ---- the harness-facing metric functions (standard scored rows in, list(value, status) out) ----

K167_ACC_ORDER <- character()

#' The partner code: an accession's rank among the sorted accessions of the four shipped references
#' (`K167_ACC_ORDER` when set, as the tests do). The arm writes the code as `log2fc`; the metric reads it.
k167AccOrder <- function() {
    if (length(K167_ACC_ORDER)) return(K167_ACC_ORDER)
    dir <- system.file("extdata", "reference_mapping", "references", package = "MultiScholaR")
    acc <- unlist(lapply(list.files(dir, "\\.fasta$", full.names = TRUE), function(f) {
        h <- grep("^>", readLines(f, warn = FALSE), value = TRUE)
        vapply(strsplit(sub("^>", "", h), "|", fixed = TRUE), function(p) if (length(p) >= 2L) p[[2L]] else p[[1L]], "")
    }))
    sort(unique(acc), method = "radix")
}

#' The harness's scored table carries `estimate`, `p`, `s_own`, `called_own` and `class` for each key, and no
#' `call_statistic` (SCORED_COLUMNS, score.R:3-7; lifecycle run 50148876178 failed on that). The V8 arm therefore
#' puts what the metrics need into `estimate` of EVERY row, called or not (a finite estimate also keeps the row in the
#' harness's accuracy view): partner code (`k167AccOrder()` index, 0 without a call) plus K167_CAND_OFFSET when the top
#' hit is a candidate. The mapping status travels the same way (E8d, K167S-02): its index in K167_STATUS_LEVELS times K167_STATUS_UNIT. A table without a status (a legacy or hand-built one) leaves E8d with no result (see k167MetricE8d).
K167_CAND_OFFSET <- 1e7
K167_STATUS_UNIT <- 1e8   # the mapping status of the row, as 1-based index into K167_STATUS_LEVELS, times this (E8d, K167S-02)
K167_STATUS_LEVELS <- c("no_hit", "below_threshold", "tie", "one_to_one", "many_to_one", "one_way")   # referenceMappingStatuses
k167EncodeDa <- function(da) {
    if (any(da$called_own %in% TRUE & is.na(da$log2fc)))
        stop("k167EncodeDa: a called row has no partner code (accession outside k167AccOrder()); the cell fails instead of scoring")
    cand <- grepl("\\|cand$", da$call_statistic)
    status <- match(sub("\\|cand$", "", da$call_statistic), K167_STATUS_LEVELS)
    if (anyNA(status)) stop("k167EncodeDa: a row has a mapping status outside K167_STATUS_LEVELS; the cell fails instead of scoring")
    da$log2fc <- ifelse(is.na(da$log2fc), 0, da$log2fc) + K167_CAND_OFFSET * cand + K167_STATUS_UNIT * status
    da
}
k167RowsToCalls <- function(rows) {
    called <- rows$called_own %in% TRUE
    est <- as.numeric(rows$estimate)
    sidx <- ifelse(is.finite(est), floor(est / K167_STATUS_UNIT), 0)
    est <- est - K167_STATUS_UNIT * sidx
    cand <- is.finite(est) & est >= K167_CAND_OFFSET
    idx <- est - ifelse(cand, K167_CAND_OFFSET, 0)
    partner <- rep(NA_character_, length(est))
    ok <- called & is.finite(idx) & idx >= 1
    partner[ok] <- k167AccOrder()[as.integer(idx[ok])]
    data.frame(key = rows$key, class = rows$class, called = called, partner = partner,
               pident = ifelse(called, 100 * rows$p, NA_real_),
               status = if ("call_statistic" %in% names(rows)) sub("\\|cand$", "", as.character(rows$call_statistic)) else
                   ifelse(sidx >= 1 & sidx <= length(K167_STATUS_LEVELS), K167_STATUS_LEVELS[pmax(sidx, 1)], NA_character_),
               cand = cand | (if ("call_statistic" %in% names(rows)) grepl("\\|cand$", as.character(rows$call_statistic)) else FALSE),
               stringsAsFactors = FALSE)
}
k167FieldText <- function(fields) paste(sprintf("%s=%d", names(fields), as.integer(fields)), collapse = ";")
k167MetricE8a <- function(rows, ...) {
    a <- k167E8a(k167RowsToCalls(rows))
    list(value = a$rate, status = paste(sprintf("calls=%d;wrong=%d;events=%d", a$calls, a$wrong, a$events),
                                         k167FieldText(a$fields), sep = ";"))
}
k167MetricE8c <- function(rows, ...) {
    r <- k167E8c(k167RowsToCalls(rows))
    list(value = r$rate, status = paste(sprintf("n=%d;right=%d", r$n, r$right), k167FieldText(r$fields), sep = ";"))
}
k167MetricE8b <- function(rows, ...) {
    b <- k167E8b(k167RowsToCalls(rows))
    list(value = b$rate, status = sprintf("n=%d;called=%d;n_left=%d;called_left=%d", b$n, b$called, b$n_left,
                                          b$called_left))
}
#' E8d: the status of classes (c) to (f), one status field per class
k167MetricE8d <- function(rows, ...) {
    calls <- k167RowsToCalls(rows)
    # the scored table carries no status (K167S-02): without one E8d has no result, never a silent 0
    if (all(is.na(calls$status))) return(list(value = NA_real_, status = "no_result"))
    d <- k167E8d(calls)
    list(value = if (sum(d$n)) sum(d$n_as_expected) / sum(d$n) else NA_real_,
         status = paste(sprintf("n_%s=%d;ok_%s=%d", d$kind, d$n, d$kind, d$n_as_expected), collapse = ";"))
}
k167MetricE8h40 <- function(rows, ...) k167MetricE8h(rows, floor = 40)
k167MetricE8h60 <- function(rows, ...) k167MetricE8h(rows, floor = 60)
k167MetricE8h80 <- function(rows, ...) k167MetricE8h(rows, floor = 80)
k167MetricE8h <- function(rows, floor = NULL, ...) {
    h <- k167E8h(k167RowsToCalls(rows), floor = floor)
    list(value = h$rate, status = sprintf("n=%d;called=%d", h$n, h$called))
}

#' Parse a per-seed status (`calls=..;wrong=..;events=..`, `n=..;right=..`) into named integers
k167ParseCounts <- function(status) {
    parts <- strsplit(strsplit(status, ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
    stats::setNames(vapply(parts, function(p) as.integer(p[[2L]]), 1L), vapply(parts, `[`, "", 1L))
}

#' Pool E8a's per-seed statuses: calls, wrong, events (each seed's wrong-partner events are counted within
#' the seed and summed) and the exact limit over events
k167PoolE8a <- function(status) {
    x <- do.call(rbind, lapply(status, k167ParseCounts))
    calls <- sum(x[, "calls"])
    wrong <- sum(x[, "wrong"])
    events <- sum(x[, "events"])
    list(calls = calls, wrong = wrong, events = events, upper_calls = k167ExactUpper(wrong, calls),
         limit_events = k167EventLimit(calls, wrong, events), per_seed_max = max(x[, "wrong"] / x[, "calls"]))
}

# ---- V9: gene-neighbourhood conservation ----

as_replicons <- function(x) if (is.list(x)) x else list(r1 = x)

#' Is each pair supported (6.3, V9)? Neighbours: the first two one_to_one genes on each side of s in
#' its replicon's gene order (the replicon taken as circular); supported when one has a partner within
#' `window` positions of r among the loci of r's replicon (circular). NA where s has fewer than two neighbours.
k167V9Support <- function(pairs, strain_order, ref_order, window = 2L) {
    s_rep <- as_replicons(strain_order)
    r_rep <- as_replicons(ref_order)
    partner <- stats::setNames(pairs$ref, pairs$strain)
    r_where <- do.call(rbind, lapply(names(r_rep), function(nm) {
        data.frame(ref = r_rep[[nm]], rep = nm, pos = seq_along(r_rep[[nm]]), len = length(r_rep[[nm]]),
                   stringsAsFactors = FALSE)
    }))
    near <- function(a, b) {
        ia <- match(a, r_where$ref)
        ib <- match(b, r_where$ref)
        if (is.na(ia) || is.na(ib) || r_where$rep[[ia]] != r_where$rep[[ib]]) return(FALSE)
        d <- abs(r_where$pos[[ia]] - r_where$pos[[ib]])
        min(d, r_where$len[[ia]] - d) <= window
    }
    support <- stats::setNames(rep(NA, nrow(pairs)), pairs$strain)
    for (v in s_rep) {
        pv <- v[v %in% pairs$strain]
        m <- length(pv)
        if (m < 2L) next
        if (m >= 5L) {
            # four distinct neighbours, none the gene itself: the same rule, vectorised (the per-gene loop below
            # is kept for replicons with fewer than five paired genes, where neighbours repeat)
            r_pv <- unname(partner[pv])
            ib <- match(r_pv, r_where$ref)
            sup <- rep(FALSE, m)
            for (o in c(-2L, -1L, 1L, 2L)) {
                nbr <- ((seq_len(m) - 1L + o) %% m) + 1L
                ia <- ib[nbr]
                ok <- !is.na(ia) & !is.na(ib)
                ia0 <- ifelse(ok, ia, 1L)
                ib0 <- ifelse(ok, ib, 1L)
                d <- abs(r_where$pos[ia0] - r_where$pos[ib0])
                sup <- sup | (ok & r_where$rep[ia0] == r_where$rep[ib0] & pmin(d, r_where$len[ia0] - d) <= window)
            }
            support[pv] <- sup
            next
        }
        for (q in seq_len(m)) {
            idx <- ((q - 1L + c(-2L, -1L, 1L, 2L)) %% m) + 1L
            nb <- unique(pv[idx[idx != q]])
            if (length(nb) < 2L) next
            r <- partner[[pv[[q]]]]
            support[[pv[[q]]]] <- any(vapply(partner[nb], near, NA, b = r))
        }
    }
    unname(support[pairs$strain])
}

#' The block (1..blocks) of each pair: its strain gene's position among all the strain's genes (the
#' replicons in the given order), split into `blocks` contiguous parts
k167V9Blocks <- function(pairs, strain_order, blocks = 20L) {
    all_genes <- unlist(as_replicons(strain_order), use.names = FALSE)
    pos <- match(pairs$strain, all_genes)
    as.integer(ceiling(blocks * pos / length(all_genes)))
}

#' V9: the supported share over pairs with at least two neighbours, and the delete-one value of each block
k167V9 <- function(pairs, strain_order, ref_order, blocks = 20L, window = 2L) {
    support <- k167V9Support(pairs, strain_order, ref_order, window)
    block <- k167V9Blocks(pairs, strain_order, blocks)
    use <- !is.na(support)
    share <- if (any(use)) mean(support[use]) else NA_real_
    deletions <- vapply(seq_len(blocks), function(b) {
        keep <- use & block != b
        if (any(keep)) mean(support[keep]) else NA_real_
    }, numeric(1))
    list(n = sum(use), share = share, support = support, blocks = block, deletions = deletions)
}

#' V9's control: the reference partners permuted among the pairs (the statistic's check, not a claim)
k167V9Control <- function(pairs, strain_order, ref_order, seed, blocks = 20L) {
    # every pair keeps its strain gene and takes another pair's reference partner, which is the reference
    # positions shuffled among the pairs (6.3, V9 control); the caller's random state is restored (K167M-15)
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = globalenv())
    on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    shuffled <- pairs
    shuffled$ref <- sample(pairs$ref)
    k167V9(shuffled, strain_order, ref_order, blocks)
}
