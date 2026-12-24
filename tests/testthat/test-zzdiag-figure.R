test_that("diagnosis: which part of a figure the store refuses", {
  chk <- function(label, x) message("DIAG ", label, ": ",
    tryCatch({ checkSavedWorkflowPayload(x); "ok" }, error = conditionMessage))
  figure <- local({
    ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) + ggplot2::geom_point()
  }, envir = new.env(parent = baseenv()))
  stripped <- stripProtNormQcPlotOwners(figure)
  chk("stripped", stripped)
  chk("grob", ggplot2::ggplotGrob(stripped))
  walk <- function(x, path, depth = 0) {
    if (depth > 6) return(invisible())
    bad <- tryCatch({ checkSavedWorkflowPayload(x); NULL }, error = conditionMessage)
    if (is.null(bad)) return(invisible())
    message("DIAG bad at ", path, " [", class(x)[[1L]], "] ", bad)
    if (is.environment(x)) {
      for (n in ls(x, all.names = TRUE)) if (!bindingIsActive(n, x) && !rlang::env_binding_are_lazy(x, n))
        walk(get(n, envir = x, inherits = FALSE), paste0(path, "$", n), depth + 1)
      else message("DIAG binding ", path, "$", n)
      return(invisible())
    }
    a <- attributes(x)
    for (n in names(a)) walk(a[[n]], paste0(path, "@", n), depth + 1)
    if (is.function(x) && !is.primitive(x)) walk(environment(x), paste0(path, "#env"), depth + 1)
    if (is.list(x)) for (i in seq_along(x)) walk(.subset2(x, i), paste0(path, "[[", names(x)[i] %||% i, "]]"), depth + 1)
  }
  walk(stripped, "p")
  succeed()
})
