# Audit: a session with digit groups made by this version (printed), and one made by the testers' version opened here. "DNS" lines.
library(testthat)
for (e in parse(text = readLines(test_path("audit-dn-session-helpers.R")))) eval(e)
dnsShow <- function(what, m) { r <- tryCatch(.uxdns_read(m, list(samples = sprintf("S%02d", 1:8), features = sprintf("P%03d", 1:200)), rep(c("1h", "24h"), each = 4L)), error = function(e) conditionMessage(e))
  if (is.character(r)) return(message("DNS ", what, " READ ERROR ", r)); l <- r$long; v <- grep("^(log2norm|raw)", names(l))
  message("DNS ", what, " | long ", paste(names(l), collapse = ","), " | all empty: ", sum(vapply(l[v], function(x) all(is.na(x)), NA)), " of ", length(v), " | positions ", digest::digest(unname(as.list(l[v]))), " | statistics ", digest::digest(unname(as.list(l[-v]))), " | ", l$comparison[1], " ", l$numerator[1])
  message("DNS ", what, " | counts ", paste(unique(unlist(lapply(r$counts, as.character))), collapse = ",")); message("DNS ", what, " | integration ", r$item$block$status, " ", r$item$block$comparisons[[1]]$id, " weights ", paste(names(r$item$block$comparisons[[1]]$weights), r$item$block$comparisons[[1]]$weights, collapse = ","), " | ", digest::digest(.uxdns_values(r)))
  withDIAStateScope(m, function() { man <- resolveWorkflowStateValue(m$.context, m$.context$snapshot$da_results); c1 <- man$contrasts$friendly_names[[1]]
    say <- function(n, x) message("DNS ", what, " | ", n, " ", tryCatch(suppressWarnings(suppressMessages(x)), error = function(e) paste("ERROR", gsub("\\s+", " ", conditionMessage(e)))))
    say("volcano", { p <- generateDIAReferenceVolcanoProduct(man, c1); paste(NROW(p$data), "rows", digest::digest(unname(as.list(as.data.frame(p$data))))) })
    say("heatmap", { h <- generateProtDAHeatmap(man, c1, top_n_genes = 20); paste(class(h)[1], length(h)) })
    say("download", { f <- tempfile(); diaDaDownloadContent(man, f, m); x <- utils::read.csv(f, check.names = FALSE); paste(nrow(x), "rows", paste(names(x), collapse = ",")) }) }) }
test_that("DNS", {
  made <- .uxdns_round_trip_keep(); dnsShow("made here, reopened", .uxdns_reopen(made$archive))
  message("DNS64NAME ", basename(made$archive)); message("DNS64 ", gsub("[\r\n]", "", jsonlite::base64_enc(memCompress(readBin(made$archive, "raw", file.size(made$archive)), "xz"))))
  old <- test_path("audit-dn-old.b64"); if (file.exists(old)) { f <- file.path(withr::local_tempdir(), readLines(old)[[1]]); writeBin(memDecompress(jsonlite::base64_dec(readLines(old)[[2]]), "xz"), f); dnsShow("testers' session opened here", .uxdns_reopen(f)) }
  expect_true(TRUE) })
