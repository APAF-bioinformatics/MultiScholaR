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
# The provider's query on 8 threads. (A forced-53-bit variant with a Windows-only test entry was run in dispatch (b), run 46400065914, and removed before the merge:
# outcome B, the query path re-establishes 64-bit precision on the calling thread, so the provider's guard cannot be exercised from R.)
d1_run <- function() {
    expected <- vapply(c(2, 4, 6, 8), function(n) sum(c(two53, rep(1, n), rep(0, 9 - n))), numeric(1))
    lines <- character()
    add <- function(...) lines <<- c(lines, sprintf(...))
    ok <- c(registered = FALSE, equal_to_sum = FALSE, groups = FALSE)
    scope <- fastduckdb::open_query_fast()
    on.exit(fastduckdb::close_query_fast(scope), add = TRUE)
    registered <- tryCatch({ fastduckdb::register_query_native_fast(scope, "MultiScholaR", "dia_ordered_sum_v1"); TRUE },
        error = function(e) { add("D1 registration refused: %s", conditionMessage(e)); FALSE })
    ok[["registered"]] <- registered
    if (!registered) return(list(lines = lines, ok = ok))
    fastduckdb::execute_query_fast(scope, paste0("CREATE TEMP VIEW t AS SELECT g::BIGINT AS g, o::INTEGER AS o, ",
        "CASE WHEN o = 0 THEN CAST(9007199254740992 AS DOUBLE) WHEN o <= 2 * (1 + (g % 4)) THEN CAST(1 AS DOUBLE) ",
        "ELSE CAST(0 AS DOUBLE) END AS v FROM range(200000) a(g), range(10) b(o) ORDER BY hash(g * 10 + o)"))
    result <- fastduckdb::query_data_fast(scope, paste0("SELECT CAST(2 * (1 + (g % 4)) AS BIGINT) AS n, CAST(count(*) AS BIGINT) AS groups, ",
        "min(s) AS lo, max(s) AS hi FROM (SELECT g, dia_r_sum(list(v ORDER BY o)) AS s FROM t GROUP BY g) GROUP BY n ORDER BY n"))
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
    list(lines = lines, ok = ok)
}
if (identical(Sys.getenv("D1_CHILD"), "1")) writeLines(d1_run()$lines)
