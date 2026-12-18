# KIT-167: V9's decision, read ticket-side in the manner of VAL-1097 (D1, K167M-05). The harness calls are
# KIT-159's `valJackknife(form = "key_block")` (scope within_run) and `valClassify(..., feature_interval_decides
# = TRUE, regimes = <the pinned ticket regime table>)`; a strain's interval decides only when the registered
# coverage regime of `coverage-k167.R` licenses it. A refused regime or an undefined deletion is no decision
# (fail closed); it is never read as a pass. Rule (6.3, V9): jackknife lower limit >= 0.80 per strain.

K167_V9_FLOOR <- 0.80

#' @param v9 `k167V9()`'s result (`share`, `deletions`).
#' @param regimes The classifier's regime table (`msrval::valClassifierRegimes()`).
#' @return list(decision "pass"/"fail"/"no_decision", ci_low, ci_high, estimate, regime, reason)
k167V9Decide <- function(v9, regimes, conf = 0.95, floor = K167_V9_FLOOR, accept_flagged = NULL) {
    force(regimes)   # K167D-14: a regimes error stops here; it is never swallowed as a "no_decision" by the tryCatch below
    no <- function(reason) list(decision = "no_decision", ci_low = NA_real_, ci_high = NA_real_,
                                estimate = v9$share, regime = NA_character_, reason = reason)
    jk <- msrval::valJackknife(full = v9$share, deletions = v9$deletions, conf = conf, form = "key_block",
                               class = "threshold_count")
    cl <- tryCatch(msrval::valClassify(jk, margin = 0, higher_is_better = TRUE, fixed = floor,
                                       feature_interval_decides = TRUE, regimes = regimes,
                                       accept_flagged = accept_flagged),
                   error = function(e) conditionMessage(e))
    if (is.character(cl)) return(no(cl))
    if (!identical(cl$status, "ok")) return(no(paste("interval status", cl$status)))
    list(decision = if (jk$ci_low >= floor) "pass" else "fail", ci_low = jk$ci_low, ci_high = jk$ci_high,
         estimate = jk$estimate, regime = cl$regime, reason = NA_character_)
}
