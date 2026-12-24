n0 <- grep("^test_that\\(", s0 <- readLines("test-integration-gui.R"))[1L]
eval(parse(text = s0[seq_len(n0 - 1L)]))
say <- function(...) cat("AUDIT", ..., "\n", file = stderr())
tk <- function(html) { i <- regmatches(html, gregexpr("<input[^>]*type=\"checkbox\"[^>]*>", html))[[1L]]; sub(".*value=\"([^\"]*)\".*", "\\1", grep("checked=", i, value = TRUE)) }
test_that("ticks", {
  project <- intGuiProject(c("proteomics", "lipidomics", "metabolomics")); bus <- intGuiBus(); dir <- file.path(project$paths$integration_dir, "metabolomics"); held <- file.path(project$root, "held")
  shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = project$paths), {
    session$flushReact(); all <- tk(output$view_choice$html); met <- grep("^metab", all, value = TRUE); n <- 0; search <- function() { n <<- n + 1; session$setInputs(rescan = n); tk(output$view_choice$html) }
    session$setInputs(views = all)
    file.rename(dir, held); a <- search(); session$setInputs(views = a); file.rename(held, dir); b <- search(); say("vanish, answer, return: all ticked", setequal(b, all)); session$setInputs(views = b)
    file.rename(dir, held); a <- search(); file.rename(held, dir); b <- search(); say("vanish and return before any answer: drawn", setequal(b, all)); session$setInputs(views = a); c3 <- search(); say("  a third search after the answer to the first only: all ticked", setequal(c3, all), "lost:", setdiff(all, c3)); session$setInputs(views = all); say("  after the last answer", setequal(search(), all))
    session$setInputs(views = setdiff(all, met[1])); file.rename(dir, held); a <- search(); session$setInputs(views = a); file.rename(held, dir); b <- search(); say("unticked, vanished, returned: stays unticked", !met[1] %in% b && met[2] %in% b); session$setInputs(views = b)
    session$setInputs(views = all); search(); session$setInputs(views = setdiff(all, met[1]), rescan = 100); say("untick and search in one message: kept unticked", !met[1] %in% tk(output$view_choice$html))
    session$setInputs(views = all); d <- search(); session$setInputs(views = setdiff(all, met[1])); session$setInputs(views = d); say("untick during a search, list drawn after it: ticked again", met[1] %in% search())
    session$setInputs(views = NULL); say("untick all, search:", length(search())); session$setInputs(views = all[1:2]); say("two ticked, search:", length(search()))
    session$setInputs(import = 1); session$flushReact(); say("after import:", setequal(tk(output$view_choice$html), all[1:2]), "|", gsub("<[^>]*>|\\s+", " ", output$import_status$html))
    session$setInputs(views = all); session$setInputs(import = 2); session$flushReact(); say("second import, all:", setequal(tk(output$view_choice$html), all), bus$integration_import$views)
  }); expect_true(TRUE)
})
test_that("spelling", {
  chk <- function(p, l, sm = NULL) { ids <- union(names(p), names(l)); s <- data.frame(biological_sample = ids, group = ifelse(ids %in% names(p), p[ids], l[ids]), protein_runs = ifelse(ids %in% names(p), paste0("p", ids), ""), lipid_runs = ifelse(ids %in% names(l), paste0("l", ids), ""))
    k <- integrationPairingChecks(list(aligned = list(samples = s), views = c("protein", "lipid"), replicates = data.frame(view = c("protein", "lipid"), omic = c("proteomics", "lipidomics")))); paste0("asked: ", paste(k$spelled, collapse = ";"), " missing ", k$missing_samples) }
  g <- function(x, r = 1:3) stats::setNames(rep(x, length(r)), paste0(x, "_", r))
  say("S KO in one omic, ko in the other |", chk(c(g("KO"), g("WT")), c(g("ko"), g("WT")))); say("S Dose 1.5 / dose_1.5 |", chk(g("Dose 1.5"), g("dose_1.5")))
  say("S one omic mixes KO and ko |", chk(g("KO", 1:6), c(g("KO"), g("ko", 4:6)))); say("S both omics mix differently |", chk(c(g("KO", 1:3), g("ko", 4:6)), c(g("KO", 1:2), g("ko", 3:6))))
  say("S 1.5 and 15 both complete |", chk(c(g("1.5"), g("15")), c(g("1.5"), g("15")))); say("S CD4+ absent from an omic |", chk(c(g("CD4+"), g("CD4-")), g("CD4-")))
  say("S Jose with composed and decomposed accent |", chk(g("Jos\u00e9"), g("Jose\u0301"))); say("S alpha and beta only |", chk(g("\u03b1"), g("\u03b2"))); expect_true(TRUE)
})
test_that("match file set aside twice", {
  d <- withr::local_tempdir(); s <- data.frame(biological_sample = "a", group = "x"); m <- function(r) data.frame(omic = "p", run = r, biological_sample = "a")
  f <- function() paste(vapply(list.files(d), function(x) paste0(x, "=", paste(readLines(file.path(d, x))[-1], collapse = "/")), ""), collapse = " | ")
  integrationSaveConfirmed(s, m("r1"), d); integrationSaveConfirmed(s, NULL, d); say("M first:", gsub("\t", ",", f())); integrationSaveConfirmed(s, m("r2"), d); say("M match again:", gsub("\t", ",", f())); integrationSaveConfirmed(s, NULL, d); say("M second:", gsub("\t", ",", f())); integrationSaveConfirmed(s, NULL, d); say("M third:", gsub("\t", ",", f())); expect_true(TRUE)
})
