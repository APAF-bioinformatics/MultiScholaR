# KIT-285 step 5: the provider's own exact sum (workflow_dia_exact_sum.c, registered as dia_ordered_sum_v1), through the same route
# the rollup uses (fastduckdb::open_query_fast, register_query_native_fast, dia_r_sum over list(v ORDER BY o)), on discriminating
# groups, compared bit for bit with R's own sum(). Synthetic data only. Build-time check, not package code.
#
# Group g holds, in order o: 2^53, then n = 2 (1 + g mod 4) ones (2, 4, 6 or 8), then zeros up to 10 elements; 200,000 groups,
# 2,000,000 rows, physically scrambled by hash(). With a 64-bit x87 accumulation the sum is 2^53 + n (exact); with a 53-bit one every
# +1 on 2^53 rounds to even and the sum is 2^53. R's sum() on its main thread (64-bit, P1) is the reference for the same lists.
#
# Usage: sourced by check-internal.R (defines d1_run) or run as `D1_CHILD=1 Rscript --vanilla check-dia-query.R` (prints the D1 lines).
two53 <- 2^53
# mode "plain": the provider's query on 8 threads. Modes "early" and "late" (Windows, with the test entry C_kit285_x87): R's main thread is forced to
# 53 bits, DuckDB is limited to one thread (so every callback runs on this thread), and the control word is read after each call in the sequence;
# "early" forces first (before the scope is opened), "late" forces after opening, registering, SET and the view, immediately before the query.
# The word at callback ENTRY is not observable without instrumenting the provider (not done); with one thread the word read after the query is the
# word the guard restored, i.e. the entry word of the last callback.
d1_run <- function(mode = "plain") {
    stopifnot(mode %in% c("plain", "early", "late"))
    forced <- mode != "plain"
    ns <- asNamespace("MultiScholaR")
    x87 <- get0("C_kit285_x87", envir = ns, inherits = FALSE)
    word <- function(value = NA_integer_) .Call(x87, as.integer(value))
    expected <- vapply(c(2, 4, 6, 8), function(n) sum(c(two53, rep(1, n), rep(0, 9 - n))), numeric(1))
    lines <- character()
    add <- function(...) lines <<- c(lines, sprintf(...))
    ok <- c(registered = FALSE, equal_to_sum = FALSE, groups = FALSE)
    words <- character()
    seen <- integer()
    labelled <- list()
    note <- function(label) {
        if (!forced) return(invisible())
        value <- word()
        seen <<- c(seen, value)
        labelled[[label]] <<- value
        words <<- c(words, sprintf("%s 0x%04x", label, value))
    }
    word_at <- function(label) labelled[[label]] %||% NA_integer_
    precision <- function(value) bitwAnd(bitwShiftR(value, 8L), 3L)
    old <- NULL
    force_now <- function(label) {
        old <<- word()
        on.exit(NULL)
        word(bitwOr(bitwAnd(old, 0xFCFF), 0x0200))
        now <- word()
        seen <<- c(seen, old, now)
        words <<- c(words, sprintf("before forcing 0x%04x", old), sprintf("%s 0x%04x", label, now))
        planted <- sum(c(two53, 1, 1))
        ok[["forced_to_53"]] <<- precision(now) == 2L
        # Recorded, not asserted: in this build R's own sum() did not move with the forced control word (run 46392734665); why is not established.
        add("D1 %s: R main thread forced to 53 bits (0x%04x -> 0x%04x); R sum(c(2^53, 1, 1)) = %.0f at once (a 53-bit accumulation would give 9007199254740992; not asserted)",
            mode, old, now, planted)
    }
    if (forced) {
        if (is.null(x87)) {
            add("D1 forced run not possible: C_kit285_x87 is absent")
            return(list(lines = lines, ok = c(ok, forced = FALSE)))
        }
        ok <- c(ok, forced_to_53 = FALSE, words_valid = FALSE, reset_by_open = FALSE, reset_by_query = FALSE)
        restore_to <- word()
        on.exit(word(restore_to), add = TRUE)
        if (mode == "early") force_now("after forcing")
    }
    scope <- fastduckdb::open_query_fast()
    on.exit(fastduckdb::close_query_fast(scope), add = TRUE)
    note("after open_query_fast")
    registered <- tryCatch({ fastduckdb::register_query_native_fast(scope, "MultiScholaR", "dia_ordered_sum_v1"); TRUE },
        error = function(e) { add("D1 registration refused: %s", conditionMessage(e)); FALSE })
    ok[["registered"]] <- registered
    if (!registered) return(list(lines = lines, ok = ok))
    note("after register_query_native_fast")
    if (forced) fastduckdb::execute_query_fast(scope, "SET threads = 1")
    note("after SET threads = 1")
    fastduckdb::execute_query_fast(scope, paste0("CREATE TEMP VIEW t AS SELECT g::BIGINT AS g, o::INTEGER AS o, ",
        "CASE WHEN o = 0 THEN CAST(9007199254740992 AS DOUBLE) WHEN o <= 2 * (1 + (g % 4)) THEN CAST(1 AS DOUBLE) ",
        "ELSE CAST(0 AS DOUBLE) END AS v FROM range(200000) a(g), range(10) b(o) ORDER BY hash(g * 10 + o)"))
    note("after CREATE VIEW")
    if (mode == "late") force_now("immediately before the query")
    else note("immediately before the query")
    result <- fastduckdb::query_data_fast(scope, paste0("SELECT CAST(2 * (1 + (g % 4)) AS BIGINT) AS n, CAST(count(*) AS BIGINT) AS groups, ",
        "min(s) AS lo, max(s) AS hi FROM (SELECT g, dia_r_sum(list(v ORDER BY o)) AS s FROM t GROUP BY g) GROUP BY n ORDER BY n"))
    note("after the query")
    n <- as.numeric(result$n)
    ok[["groups"]] <- identical(n, c(2, 4, 6, 8)) && identical(as.numeric(result$groups), rep(50000, 4))
    exact <- two53 + c(2, 4, 6, 8)   # the analytically known result of the discriminating groups; a 53-bit accumulation gives 2^53 for all
    ok[["equal_to_sum"]] <- identical(as.numeric(result$lo), expected) && identical(as.numeric(result$hi), expected) &&
        identical(as.numeric(result$lo), exact) && identical(as.numeric(result$hi), exact)
    add("D1 groups per n (2, 4, 6, 8): %s", paste(format(as.numeric(result$groups), scientific = FALSE), collapse = ", "))
    add("D1 provider sum, smallest per n: %s", paste(sprintf("%.0f", as.numeric(result$lo)), collapse = ", "))
    add("D1 provider sum, largest per n:  %s", paste(sprintf("%.0f", as.numeric(result$hi)), collapse = ", "))
    add("D1 R sum() of the same lists:    %s", paste(sprintf("%.0f", expected), collapse = ", "))
    add("D1 equal to the exact values 2^53 + n (9007199254740994, ...96, ...98, 9007199254741000) AND bit-identical to R sum() (identical() on every group's value): %s", if (ok[["equal_to_sum"]]) "yes" else "NO")
    if (forced) {
        add("D1 %s: control word of R's main thread after each call: %s", mode, paste(words, collapse = "; "))
        ok[["words_valid"]] <- all(seen %in% c(0x027fL, 0x037fL))
        # Outcome B (run 46392734665): opening the scope and the query path re-establish 64-bit precision on the calling thread.
        after_open <- word_at("after open_query_fast")
        final <- seen[[length(seen)]]
        ok[["reset_by_open"]] <- mode == "late" || identical(after_open, 0x037fL)
        ok[["reset_by_query"]] <- identical(final, 0x037fL)
        add("D1 %s: reading after the query is 0x%04x (precision bits %d). %s", mode, final, precision(final),
            if (precision(final) == 2L) "The 53-bit state survived the query: the callbacks (one thread, this one) entered at 53 bits and the guard restored it."
            else "The word is 64-bit after the query: the 53-bit state did not reach, or was lost before, the callbacks on this thread.")
        word(restore_to)
    }
    list(lines = lines, ok = ok)
}
if (identical(Sys.getenv("D1_CHILD"), "1")) writeLines(d1_run("plain")$lines)
