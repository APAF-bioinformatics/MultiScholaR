# KIT-167 K167C-02: the counted run's reader rule. The union of the requests' cells.tsv equals the pinned cell set
# exactly once; every cell completed; all requests share the same commits; a request outside the plan, or a plan
# request without a run, is no result. Pure function over data frames (the request files are read by the caller).
#' @param plan data frame: request, dataset, arms, units, chunks (the pinned invocation plan, one row per request)
#' @param cells named list (names = plan requests): the request's cells.tsv (columns unit, arm, exit)
#' @param provenance data frame: request, phase, package_commit, harness_tree, declaration_commit
#' @param expected data frame: dataset, unit, arm (the pinned cell set, no cross cells)
#' @param expect list(phase, package_commit, harness_tree, declaration_commit): what the counted declaration and the
#'   dispatched commit require (K167S-08); every request's provenance must equal it, not merely agree with the others
#' @return list(ok, problems): `ok` TRUE only when there is no problem; any problem means no result
k167PlanCheck <- function(plan, cells, provenance, expected, expect) {
    if (!all(c("phase", "package_commit", "harness_tree", "declaration_commit") %in% names(expect))) {
        stop("k167PlanCheck: `expect` must name phase, package_commit, harness_tree and declaration_commit; no result", call. = FALSE)
    }
    problems <- character()
    add <- function(...) problems <<- c(problems, sprintf(...))
    if (anyDuplicated(plan$request)) add("the plan repeats a request")
    if (!setequal(names(cells), plan$request) || anyDuplicated(names(cells))) {
        add("the requests run (%s) differ from the plan (%s)", paste(sort(names(cells)), collapse = ","),
            paste(sort(plan$request), collapse = ","))
    }
    if (!setequal(provenance$request, plan$request) || anyDuplicated(provenance$request)) {
        add("the provenance does not name each plan request exactly once")
    }
    for (col in c("package_commit", "harness_tree", "declaration_commit")) {
        if (length(unique(provenance[[col]])) != 1L || anyNA(provenance[[col]])) add("the requests do not share one %s", col)
        if (!identical(unique(as.character(provenance[[col]])), as.character(expect[[col]]))) {
            add("the requests' %s is not the expected one", col)
        }
    }
    if (!identical(unique(as.character(provenance$phase)), as.character(expect$phase))) {
        add("the requests' phase is not `%s`", expect$phase)
    }
    obs <- do.call(rbind, lapply(intersect(plan$request, names(cells)), function(r) {
        cl <- cells[[r]]
        if (!nrow(cl)) return(NULL)
        data.frame(dataset = plan$dataset[match(r, plan$request)], unit = cl$unit, arm = cl$arm, exit = cl$exit,
                   stringsAsFactors = FALSE)
    }))
    if (is.null(obs)) obs <- data.frame(dataset = character(), unit = character(), arm = character(), exit = character())
    key <- function(d) paste(d$dataset, d$unit, d$arm, sep = "|")
    kobs <- key(obs)
    kexp <- key(expected)
    if (anyDuplicated(kexp)) add("the pinned cell set repeats a cell")
    if (anyDuplicated(kobs)) add("%d cells appear more than once across the requests", sum(duplicated(kobs)))
    if (length(setdiff(kexp, kobs))) add("%d pinned cells did not run", length(setdiff(kexp, kobs)))
    if (length(setdiff(kobs, kexp))) add("%d cells ran that are not in the pinned set", length(setdiff(kobs, kexp)))
    if (any(obs$exit != "completed")) add("%d cells did not complete", sum(obs$exit != "completed"))
    list(ok = length(problems) == 0L, problems = problems)
}

#' K167C-03 for the check readers (V1, V2 and V4; V7's `k167V7Read` is already fail closed on missing, repeated and
#' malformed lines): the primary count of each counted check unit from a calls.tsv-shaped table (`unit`, `call_statistic`).
#' Exactly one well-formed row per unit, or no result.
#' @return the named integer vector of primary counts (names = `units`); stops with "no result" otherwise
k167ReadCheckCounts <- function(calls, units) {
    if (!length(units) || anyDuplicated(units)) stop("k167ReadCheckCounts: the counted units are empty or repeated; no result", call. = FALSE)
    n <- table(factor(calls$unit[calls$unit %in% units], levels = units))
    if (any(n != 1L)) {
        stop(sprintf("k167ReadCheckCounts: %d units without a row and %d with repeated rows; no result", sum(n == 0L), sum(n > 1L)),
             call. = FALSE)
    }
    txt <- as.character(calls$call_statistic[match(units, calls$unit)])
    ok <- grepl("^primary=[0-9]+(;[^;=]+=[^;]*)*$", txt)
    if (!all(ok)) stop(sprintf("k167ReadCheckCounts: %d rows without a primary count; no result", sum(!ok)), call. = FALSE)
    stats::setNames(as.integer(sub("^primary=([0-9]+).*$", "\\1", txt)), units)
}

#' K167D-06: every field of each counted check unit's result text, not only the primary count. `required` names the
#' fields the counted decision needs; a unit without one of them, or with an empty value, is no result.
#' @return a named list (names = `units`) of named character vectors (`primary` and the other fields)
k167ReadCheckFields <- function(calls, units, required = character()) {
    k167ReadCheckCounts(calls, units)                    # one well-formed row per unit, or no result
    txt <- as.character(calls$call_statistic[match(units, calls$unit)])
    out <- stats::setNames(lapply(txt, function(x) {
        parts <- strsplit(strsplit(x, ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
        stats::setNames(vapply(parts, function(p) paste(p[-1L], collapse = "="), ""), vapply(parts, `[`, "", 1L))
    }), units)
    bad <- vapply(out, function(f) !all(required %in% names(f)) || any(!nzchar(f[required])), NA)
    if (any(bad)) {
        stop(sprintf("k167ReadCheckFields: %d units without a required field (%s); no result", sum(bad),
                     paste(required, collapse = ",")), call. = FALSE)
    }
    out
}
