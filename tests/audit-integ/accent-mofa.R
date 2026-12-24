# Audit: real MOFA2 training with renamed biological samples, ASCII and accented.
venv <- file.path(tempdir(), "mofa-venv")
st <- system(sprintf("python3 -m venv %s && %s/bin/pip install -q mofapy2==0.7.3 numpy==1.26.4 scipy==1.12.0 pandas==2.2.1 h5py==3.10.0 scikit-learn==1.4.0", venv, venv))
Sys.setenv(RETICULATE_PYTHON = file.path(venv, "bin", "python")); cat("venv", st, "locale", Sys.getlocale("LC_CTYPE"), "\n")
root <- normalizePath("."); dir.create("audit-out", showWarnings = FALSE)
suppressMessages({pkgload::load_all(root, quiet = TRUE, export_all = TRUE, helpers = FALSE); library(testthat)})
e <- new.env(parent = asNamespace("MultiScholaR")); setwd("tests/testthat")
for (h in list.files(".", "^helper.*\\.R$")) try(sys.source(h, e), silent = TRUE)
s <- readLines("test-integration-record.R"); p <- tempfile(); writeLines(s[seq_len(grep("^test_that\\(", s)[1L] - 1L)], p); sys.source(p, e)
e$intRecData <- function() file.path(root, "tests", "testdata", "integration")
one <- function(label, new, where) local({
  project <- e$intRecProject(); journey <- e$intRecJourney(project); manager <- journey$manager
  t <- integrationSampleMatchTemplate(integrationImportedObject(manager)); t$biological_sample <- sub("^KO", new, sub("^S-", "", t$saved_biological_sample))
  p <- tempfile(fileext = ".txt"); writeBin(iconv(paste0(paste(c(paste(names(t), collapse = "\t"), do.call(paste, c(t, sep = "\t"))), collapse = "\n"), "\n"), "UTF-8", "UTF-8", toRaw = TRUE)[[1]], p)
  bus <- journey$bus
  shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = project$paths), {
    session$setInputs(match_upload = data.frame(name = "t.txt", size = file.size(p), type = "text/plain", datapath = p)); session$setInputs(confirm = 1) })
  con <- shiny::isolate(bus$integration_alignment); cat("==", label, "confirmed names:", unique(sub("_.*", "", con$samples$biological_sample)), "\n")
  out <- tryCatch(withCallingHandlers({ r <- runIntegrationModel(manager, integrationModelParameters(con$parameters, list())); cat(label, "TRAINED factors", nrow(as.data.frame(r$value$factors)), "\n"); r },
    error = function(err) { cat(label, "ERROR", class(err)[1], conditionMessage(err), "\n"); print(utils::tail(vapply(sys.calls(), function(k) substr(paste(deparse(k), collapse = " "), 1, 180), ""), 25)) }), error = function(err) NULL)
  if (!is.null(out)) { f <- as.data.frame(out$value$factors); cat(label, "names in the factors:", paste(utils::head(f[[1]], 3)), Encoding(utils::head(as.character(f[[1]]), 3)), "\n") }
})
for (k in list(c("ascii", "CASE"), c("accented", "Jos\u00e9"), c("greek", "\u0394A"))) try(one(k[1], k[2]))
file.create(file.path(root, "audit-out", "done.txt"))
