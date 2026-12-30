# Old against new, by feature ID and column name (test tooling only). Writes compare.txt.
compare_frames <- function(a, b, limit) {
  plain <- function(d) { d <- as.data.frame(d, optional = TRUE); d[] <- lapply(d, function(v) if (is.factor(v)) as.character(v) else v); d }
  a <- plain(a); b <- plain(b); lines <- character()
  say <- function(...) lines[[length(lines) + 1L]] <<- sprintf(...)
  if (!identical(names(a), names(b))) {
    gone <- setdiff(names(a), names(b)); added <- setdiff(names(b), names(a))
    for (g in gone) { same <- added[vapply(added, function(n) identical(unname(a[[g]]), unname(b[[n]])), NA)]; if (length(same)) say("column renamed (same values, same order): %s -> %s", g, same[[1L]]) }
    if (length(gone)) say("columns only old: %s", paste(utils::head(gone, 25), collapse = ", "))
    if (length(added)) say("columns only new: %s", paste(utils::head(added, 25), collapse = ", "))
    if (!length(gone) && !length(added)) say("column order differs")
  }
  common <- intersect(names(a), names(b))
  is_key <- function(n) (is.character(a[[n]]) || grepl("^[.]rowname$|(^|_|[.])(id|ids)$|^Protein[.]|uniprot_acc|database_identifier", n, ignore.case = TRUE)) && grepl("rowname|id|protein|uniprot|lipid|metab|name|comparison|contrast|assay|term|source|gene|run|sample|precursor|feature|acc", n, ignore.case = TRUE)
  keys <- Filter(is_key, common)
  key_of <- function(d) { k <- if (length(keys)) do.call(paste, c(d[keys], sep = "|")) else as.character(seq_len(nrow(d))); paste0(k, "#", stats::ave(seq_along(k), k, FUN = seq_along)) }
  ka <- key_of(a); kb <- key_of(b); both <- intersect(ka, kb)
  if (length(ka) != length(kb) || length(both) != length(ka)) {
    say("rows old %d, new %d, matched %d by [%s]; only old %d (e.g. %s); only new %d (e.g. %s)", length(ka), length(kb), length(both), paste(keys, collapse = ", "),
      length(setdiff(ka, kb)), paste(utils::head(setdiff(ka, kb), 3), collapse = "; "), length(setdiff(kb, ka)), paste(utils::head(setdiff(kb, ka), 3), collapse = "; "))
  } else if (!identical(ka, kb)) say("same rows, different order")
  ia <- match(both, ka); ib <- match(both, kb)
  for (n in setdiff(common, keys)) {
    x <- a[[n]][ia]; y <- b[[n]][ib]
    if (is.numeric(x) && is.numeric(y)) {
      na <- sum(is.na(x) != is.na(y)); d <- abs(x - y); d[!is.finite(d)] <- 0; d[which(x == y)] <- 0
      most <- if (length(d)) max(d) else 0
      scale <- if (length(d)) max(c(1, abs(x[is.finite(x)]))) else 1
      crossed <- ""
      if (grepl("^p$|p[._]?val|adj|q[._]?val|^q$|^fdr|padj|significan|bh", n, ignore.case = TRUE)) {
        crossed <- paste(vapply(unique(c(limit, 0.05)), function(l) sprintf("; change side of %s: %d", format(l), sum((x < l) != (y < l), na.rm = TRUE)), ""), collapse = "")
      }
      if (na > 0L || most > 1e-12 * scale || grepl("[1-9][0-9]* *$|: [1-9]", crossed)) say("%s: max abs diff %.3g over %d rows; rows differing by > 1e-8: %d; NA pattern differs in %d%s", n, most, length(x), sum(d > 1e-8), na, crossed)
    } else {
      differing <- which(!((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & as.character(x) == as.character(y))))
      if (length(differing)) say("%s: %d values differ, e.g. '%s' -> '%s'", n, length(differing), substr(as.character(x[[differing[[1L]]]]), 1, 80), substr(as.character(y[[differing[[1L]]]]), 1, 80))
    }
  }
  lines
}
read_tables <- function(path) {
  kind <- tolower(tools::file_ext(path))
  tryCatch(switch(kind,
    xlsx = { sheets <- openxlsx::getSheetNames(path); stats::setNames(lapply(sheets, function(s) openxlsx::read.xlsx(path, s)), sheets) },
    parquet = list(table = as.data.frame(arrow::read_parquet(path))),
    csv = list(table = utils::read.csv(path, check.names = FALSE)),
    tsv = , tab = list(table = utils::read.delim(path, check.names = FALSE, quote = "")),
    rds = { found <- list(); walk <- function(v, p, depth = 0L) { if (depth > 8L) return(); if (is.data.frame(v) || is.matrix(v)) { d <- as.data.frame(v, optional = TRUE); if (!is.null(rownames(v))) d$.rowname <- rownames(v); found[[p]] <<- d } else if (isS4(v) && !inherits(v, "Matrix")) { for (s in methods::slotNames(v)) walk(methods::slot(v, s), paste0(p, "@", s), depth + 1L) } else if (is.list(v) && !inherits(v, "gg")) { keys <- names(v); if (is.null(keys)) keys <- as.character(seq_along(v)); for (i in seq_along(v)) walk(.subset2(v, i), paste0(p, "$", keys[[i]]), depth + 1L) } }; walk(readRDS(path), "x"); found },
    list(text = data.frame(line = readLines(path, warn = FALSE)))), error = function(e) list(error = data.frame(message = conditionMessage(e))))
}
compare_versions <- function(out, old_inputs_file, began, id, da_names, enrich_names) {
  made <- dirname(old_inputs_file); report <- character()
  say <- function(...) report <<- c(report, sprintf(...))
  old_inputs <- jsonlite::fromJSON(old_inputs_file, simplifyVector = FALSE); new_inputs <- jsonlite::fromJSON(file.path(out, "inputs-new.json"), simplifyVector = FALSE)
  names(old_inputs) <- sub(":.*$", "", names(old_inputs)); names(new_inputs) <- sub(":.*$", "", names(new_inputs))
  say("== settings used by the Run (old | new)")
  for (stage in list(list("da", da_names), list("enrich", enrich_names))) for (n in stage[[2L]]) {
    key <- id(stage[[1L]], n); a <- paste(unlist(old_inputs[[key]]), collapse = ","); b <- paste(unlist(new_inputs[[key]]), collapse = ",")
    if (nzchar(a) || nzchar(b)) say("%s %s: %s | %s%s", stage[[1L]], n, a, b, if (identical(a, b)) "" else "   <-- DIFFERENT")
  }
  limit <- as.numeric(unlist(old_inputs[[id("da", "da_q_val_thresh")]])); if (!length(limit)) limit <- 0.1
  block <- function(title, a, b) {
    say("== %s", title)
    for (n in setdiff(names(a), names(b))) say("table only old: %s (%d x %d)", n, nrow(a[[n]]), ncol(a[[n]]))
    for (n in setdiff(names(b), names(a))) say("table only new: %s (%d x %d)", n, nrow(b[[n]]), ncol(b[[n]]))
    equal <- character()
    for (n in intersect(names(a), names(b))) {
      found <- tryCatch(compare_frames(a[[n]], b[[n]], limit), error = function(e) paste("COMPARE FAILED:", conditionMessage(e)))
      if (length(found)) { say("-- %s (old %d x %d, new %d x %d)", n, nrow(a[[n]]), ncol(a[[n]]), nrow(b[[n]]), ncol(b[[n]])); report <<- c(report, paste0("   ", found)) }
      else equal <- c(equal, sprintf("%s (%d x %d)", n, nrow(a[[n]]), ncol(a[[n]])))
    }
    say("equal tables: %s", paste(equal, collapse = "; "))
  }
  memory <- function(path) if (file.exists(path)) readRDS(path) else { say("MISSING %s", basename(path)); list() }
  old <- memory(file.path(made, "tables-old-da.rds")); new <- memory(file.path(out, "tables-new-da.rds")); loaded <- memory(file.path(out, "tables-new-loaded-loaded.rds"))
  part <- function(x, prefix) x[startsWith(names(x), prefix)]
  block("memory: DA results (old Run | new Run)", part(old, "da"), part(new, "da"))
  block("memory: the analysis' input state (old Run | new Run)", part(old, "source"), part(new, "source"))
  relabel <- function(x, from) stats::setNames(x, sub(paste0("^", from), "input", names(x)))
  block("memory: old analysis input | new state straight after Load", relabel(part(old, "source"), "source"), relabel(part(loaded, "current"), "current"))
  block("memory: enrichment and integration values", part(old, "bus"), part(new, "bus"))
  listing <- function(path) { d <- utils::read.delim(path); d$key <- gsub("[0-9]{8}_?[0-9]{6}(_[0-9]+)?", "<time>", d$file); d }
  lo <- listing(file.path(made, "tables-old.tsv")); ln <- listing(file.path(out, "tables-new.tsv"))
  written <- ln[ln$mtime >= began, ]; say("== files written by the new version: %d; old version's files: %d", nrow(written), nrow(lo))
  say("files only old, not written again by new: %s", paste(setdiff(lo$key, written$key), collapse = "; "))
  say("files only in new: %s", paste(setdiff(written$key, lo$key), collapse = "; "))
  same <- character()
  for (key in intersect(lo$key, written$key)) {
    a <- lo$file[lo$key == key][[1L]]; b <- written$file[written$key == key][[1L]]
    pa <- file.path(made, "tables-old", a); pb <- file.path(out, "tables-new", b)
    if (identical(unname(tools::md5sum(pa)), unname(tools::md5sum(pb)))) { same <- c(same, key); next }
    block(paste("file", key), read_tables(pa), read_tables(pb))
  }
  say("files byte-identical: %s", paste(same, collapse = "; "))
  writeLines(report, file.path(out, "compare.txt"))
  cat(utils::head(report, 200), sep = "\n")
}
