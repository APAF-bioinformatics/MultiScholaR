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
d1_run <- function(force53 = FALSE) {
    ns <- asNamespace("MultiScholaR")
    x87 <- get0("C_kit285_x87", envir = ns, inherits = FALSE)
    word <- function(value = NA_integer_) .Call(x87, as.integer(value))
    expected <- vapply(c(2, 4, 6, 8), function(n) sum(c(two53, rep(1, n), rep(0, 9 - n))), numeric(1))
    lines <- character()
    add <- function(...) lines <<- c(lines, sprintf(...))
    ok <- c(registered = FALSE, equal_to_sum = FALSE, groups = FALSE, restored = TRUE, forced = TRUE, forced_arithmetic = TRUE, arithmetic_back = TRUE)
    old <- NULL
    if (force53) {
        if (is.null(x87)) {
            add("D1 forced 53-bit run not possible: C_kit285_x87 is absent")
            ok[c("forced", "restored")] <- FALSE
            return(list(lines = lines, ok = ok))
        }
        old <- word()
        on.exit(word(old), add = TRUE)
        word(bitwOr(bitwAnd(old, 0xFCFF), 0x0200))
        now <- word()
        add("D1 R main thread forced to 53 bits: control word 0x%04x -> 0x%04x (precision bits %d)", old, now, bitwAnd(bitwShiftR(now, 8L), 3L))
        ok[["forced"]] <- bitwAnd(bitwShiftR(now, 8L), 3L) == 2L
    }
    scope <- fastduckdb::open_query_fast()
    on.exit(fastduckdb::close_query_fast(scope), add = TRUE)
    registered <- tryCatch({ fastduckdb::register_query_native_fast(scope, "MultiScholaR", "dia_ordered_sum_v1"); TRUE },
        error = function(e) { add("D1 registration refused: %s", conditionMessage(e)); FALSE })
    ok[["registered"]] <- registered
    if (!registered) return(list(lines = lines, ok = ok))
    if (force53) {
        # K285I-01: every callback must run on THIS thread (at 53 bits): one DuckDB thread, so the guard is what makes the sums right.
        fastduckdb::execute_query_fast(scope, "SET threads = 1")
        planted <- sum(c(two53, 1, 1))
        ok[["forced_arithmetic"]] <- identical(planted, two53)
        add("D1 forced state changes the arithmetic: R sum(c(2^53, 1, 1)) = %.0f while forced (53-bit value 9007199254740992), DuckDB threads set to 1", planted)
    }
    fastduckdb::execute_query_fast(scope, paste0("CREATE TEMP VIEW t AS SELECT g::BIGINT AS g, o::INTEGER AS o, ",
        "CASE WHEN o = 0 THEN CAST(9007199254740992 AS DOUBLE) WHEN o <= 2 * (1 + (g % 4)) THEN CAST(1 AS DOUBLE) ",
        "ELSE CAST(0 AS DOUBLE) END AS v FROM range(200000) a(g), range(10) b(o) ORDER BY hash(g * 10 + o)"))
    result <- fastduckdb::query_data_fast(scope, paste0("SELECT CAST(2 * (1 + (g % 4)) AS BIGINT) AS n, CAST(count(*) AS BIGINT) AS groups, ",
        "min(s) AS lo, max(s) AS hi FROM (SELECT g, dia_r_sum(list(v ORDER BY o)) AS s FROM t GROUP BY g) GROUP BY n ORDER BY n"))
    if (force53) {
        after <- word()
        add("D1 R main thread after the provider's query: control word 0x%04x (precision bits %d; the entry word must be restored)", after,
            bitwAnd(bitwShiftR(after, 8L), 3L))
        ok[["restored"]] <- bitwAnd(bitwShiftR(after, 8L), 3L) == 2L
    }
    n <- as.numeric(result$n)
    ok[["groups"]] <- identical(n, c(2, 4, 6, 8)) && identical(as.numeric(result$groups), rep(50000, 4))
    ok[["equal_to_sum"]] <- identical(as.numeric(result$lo), expected) && identical(as.numeric(result$hi), expected)
    add("D1 groups per n (2, 4, 6, 8): %s", paste(format(as.numeric(result$groups), scientific = FALSE), collapse = ", "))
    add("D1 provider sum, smallest per n: %s", paste(sprintf("%.0f", as.numeric(result$lo)), collapse = ", "))
    add("D1 provider sum, largest per n:  %s", paste(sprintf("%.0f", as.numeric(result$hi)), collapse = ", "))
    add("D1 R sum() of the same lists:    %s", paste(sprintf("%.0f", expected), collapse = ", "))
    add("D1 bit-identical to sum() (identical() on every group's value): %s", if (ok[["equal_to_sum"]]) "yes" else "NO")
    if (force53) {
        word(old)
        back <- sum(c(two53, 1, 1))
        ok[["arithmetic_back"]] <- identical(back, two53 + 2)
        add("D1 after the restore: R sum(c(2^53, 1, 1)) = %.0f (64-bit value 9007199254740994)", back)
    }
    list(lines = lines, ok = ok)
}
if (identical(Sys.getenv("D1_CHILD"), "1")) writeLines(d1_run(FALSE)$lines)
