# KIT-448 harness tests: the capture of the application's moderated fit inside a cell session (K448_FIT_CAPTURE), the declared source and model of each route,
# the test switch and the Cox paper key builder. Synthetic inputs only (a small limma fit, a toy namespace, a toy store).
root <- Sys.getenv("K317_ROOT", normalizePath("."))
Sys.setenv(K295_ROOT = root)
kit <- file.path(root, "docs/qa/workflow-execution/kit")
source(file.path(kit, "kit-295/k295-cell.R"))

needs <- function(nms) { ok <- vapply(nms, function(n) is.function(get0(n)), NA); expect_true(all(ok), info = paste("missing:", paste(nms[!ok], collapse = ", "))); skip_if(!all(ok)) }

toy_fit <- function() {
    set.seed(448)
    y <- matrix(stats::rnorm(60), 10, 6, dimnames = list(paste0("p", 1:10), paste0("s", 1:6)))
    des <- cbind(Intercept = 1, B = rep(c(0, 1), each = 3))
    limma::eBayes(limma::lmFit(y, des))
}

# a toy namespace: the store of the session holds the given fits as `dia_contrast_results` products
toy_ns <- function(store_fits = list()) {
    recs <- lapply(seq_along(store_fits), function(i) list(id = i))
    list(withWorkflowStateScope = function(manager, f) f(),
         findSavedWorkflowEntities = function(store, filter, max_matches) list(matches = recs),
         hydrateSavedWorkflowEntity = function(store, rec) list(product_type = "dia_contrast_results", value = list(public_result = list(fit.eb = store_fits[[rec$id]]))))
}
toy_manager <- function() list(.context = list(store = "store"))

test_that("the declared source and model of each route", {
    needs("k448Expected")
    expect_identical(k448Expected("prot_dia_limpa"), list(source = "kernel_fit", model = "dpcDE"))
    for (r in c("prot_dia", "prot_lfq", "prot_lfq_fragpipe", "prot_tmt")) expect_identical(k448Expected(r), list(source = "store_fit", model = "limma"))
})

test_that("the recorder wraps the kernels of a namespace, keeps each distinct fit once, returns the value unchanged and is removed again", {
    needs(c("k448CaptureInstall", "k448CaptureRemove", "k448Recorder"))
    fit <- toy_fit()
    ns <- new.env(); rec <- new.env()
    assign("kernelA", function(x) list(moderated_fit = fit, public_fit = fit, x = x), envir = ns)
    assign("kernelB", function(x) list(fit.eb = fit), envir = ns)
    orig_a <- get("kernelA", ns)
    k448CaptureInstall(ns, rec, list(kernelA = c("moderated_fit", "public_fit"), kernelB = "fit.eb"))
    expect_false(identical(get("kernelA", ns), orig_a))
    v <- get("kernelA", ns)(7)
    expect_identical(v$x, 7); expect_length(rec$fits, 1L)           # moderated_fit and public_fit are the same fit
    get("kernelB", ns)(1)
    expect_length(rec$fits, 2L); expect_true(all(vapply(rec$fits, function(f) f$source, "") == "kernel_fit"))
    k448CaptureRemove(ns, rec)
    expect_identical(get("kernelA", ns), orig_a)
    expect_length(rec$orig, 0L)
})

test_that("k448FitRows: se = stdev.unscaled x sqrt(s2.post), the total df, the fit's own t; a fit without them is no_df", {
    needs("k448FitRows")
    fit <- toy_fit()
    x <- k448FitRows(fit, 1L, "store_fit")
    expect_identical(nrow(x), 20L); expect_true(all(x$status == "ok")); expect_true(all(is.finite(x$se)) && all(x$df == fit$df.total[[1L]]))
    b <- x[x$contrast == "B", ]
    expect_equal(b$se, unname(fit$stdev.unscaled[, "B"] * sqrt(fit$s2.post)))
    expect_equal(b$est / b$se, unname(fit$t[, "B"]), tolerance = 1e-12)
    expect_true(all(grepl("^1\\|store_fit\\|", x$coef)))
    bare <- list(coefficients = fit$coefficients)
    expect_true(all(k448FitRows(bare, 1L, "kernel_fit")$status == "no_df"))
    expect_null(k448FitRows(list(), 1L, "kernel_fit"))
})

cap_files <- function(d) list(stats = file.path(d, "fit-stats.tsv"), cap = file.path(d, "fit-capture.tsv"))
read_cap <- function(d) utils::read.delim(file.path(d, "fit-capture.tsv"), stringsAsFactors = FALSE)

test_that("the capture reads the declared source only, records the declared and the recorded model, and calls anything else an instrument failure", {
    needs(c("k448CaptureFits", "k448StoreFits"))
    fit <- toy_fit()
    rec <- new.env(); rec$fits <- list()
    cell <- function() { d <- file.path(tempfile("cells"), "p15-full@none"); dir.create(d, recursive = TRUE); d }
    # a limma cell with the fit in the store: store_fit, ok, the private file written with the declared columns
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list(fit)), d, "prot_dia", "limma", rec)
    cp <- read_cap(d)
    expect_identical(cp$status, "ok"); expect_identical(cp$expected_source, "store_fit"); expect_identical(cp$source_read, "store_fit"); expect_identical(cp$da_model, "limma"); expect_identical(cp$expected_model, "limma")
    st <- utils::read.delim(file.path(d, "fit-stats.tsv"), stringsAsFactors = FALSE)
    expect_true(all(c("feature_id", "contrast", "coef", "est", "se", "df", "t_fit", "source", "status", "saved_by", "da_model") %in% names(st))); expect_true(all(st$source == "store_fit"))
    expect_true(all(st$da_model == "limma")); expect_true(all(st$saved_by == "dia_contrast_results"))
    # a limma cell whose fit only the recorder saw: the wrong source
    rec$fits <- list(list(source = "kernel_fit", kernel = "applyProtDaContrastModel", fit = fit))
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list()), d, "prot_dia", "limma", rec)
    expect_identical(read_cap(d)$status, "source_mismatch"); expect_false(file.exists(file.path(d, "fit-stats.tsv")))
    # a limma cell with no fit anywhere: no_fit
    rec$fits <- list()
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list()), d, "prot_dia", "limma", rec)
    expect_identical(read_cap(d)$status, "no_fit")
    # the record names the other model: source_mismatch, whatever was captured
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list(fit)), d, "prot_dia", "dpcDE", rec)
    expect_identical(read_cap(d)$status, "source_mismatch"); expect_identical(read_cap(d)$da_model, "dpcDE")
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list(fit)), d, "prot_dia", NA_character_, rec)
    expect_identical(read_cap(d)$status, "source_mismatch")
    # the limpa route: the recorder's fit and dpcDE are the declared ones; a store fit alone is not
    rec$fits <- list(list(source = "kernel_fit", kernel = "moderateDpcDaContrastFit", fit = fit))
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list()), d, "prot_dia_limpa", "dpcDE", rec)
    expect_identical(read_cap(d)$status, "ok"); expect_identical(read_cap(d)$source_read, "kernel_fit")
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list()), d, "prot_dia_limpa", "limma", rec)
    expect_identical(read_cap(d)$status, "source_mismatch")
    rec$fits <- list()
    d <- cell(); k448CaptureFits(toy_manager(), toy_ns(list(fit)), d, "prot_dia_limpa", "dpcDE", rec)
    expect_identical(read_cap(d)$status, "source_mismatch")
    # a capture that fails writes a row and does not signal
    d <- cell(); expect_no_error(k448CaptureFits(toy_manager(), list(), d, "prot_dia", "limma", rec))
    expect_true(read_cap(d)$status %in% c("capture_error", "no_fit"))
})

test_that("the lifecycle test switch withholds or empties the capture of the named cell only", {
    needs(c("k448TestSwitch", "k448CaptureFits"))
    expect_identical(k448TestSwitch("p15-full@none", "absent=p15-full@none;no_df=other"), "absent")
    expect_identical(k448TestSwitch("other", "absent=p15-full@none;no_df=other"), "no_df")
    expect_identical(k448TestSwitch("third", "absent=p15-full@none;no_df=other"), "")
    expect_identical(k448TestSwitch("p15-full@none", ""), "")
    fit <- toy_fit(); rec <- new.env(); rec$fits <- list()
    d <- file.path(tempfile("cells"), "p15-full@none"); dir.create(d, recursive = TRUE)
    withr::with_envvar(c(K448_TEST_CAPTURE = "absent=p15-full@none"), k448CaptureFits(toy_manager(), toy_ns(list(fit)), d, "prot_dia", "limma", rec))
    expect_identical(read_cap(d)$status, "test_switch_absent"); expect_false(file.exists(file.path(d, "fit-stats.tsv")))
    d2 <- file.path(tempfile("cells"), "p15-full@none"); dir.create(d2, recursive = TRUE)
    withr::with_envvar(c(K448_TEST_CAPTURE = "no_df=p15-full@none"), k448CaptureFits(toy_manager(), toy_ns(list(fit)), d2, "prot_dia", "limma", rec))
    expect_identical(read_cap(d2)$status, "test_switch_no_df")
    expect_true(all(is.na(utils::read.delim(file.path(d2, "fit-stats.tsv"))$df)))
})

test_that("the capture is on only under K448_FIT_CAPTURE and on proteomics routes", {
    needs("k448CaptureOn")
    withr::with_envvar(c(K448_FIT_CAPTURE = "1"), { expect_true(k448CaptureOn("prot_dia_limpa")); expect_false(k448CaptureOn("trx_screen")) })
    withr::with_envvar(c(K448_FIT_CAPTURE = ""), expect_false(k448CaptureOn("prot_dia")))
})

test_that("the Cox paper key set: scored human and E. coli rows with a non-zero LFQ intensity in at least 2 of 3 replicates of each condition", {
    needs("k448CoxPaperKeys")
    tbl <- data.frame(`LFQ intensity H1` = c(1, 1, 0, 1), `LFQ intensity H2` = c(1, 0, 0, 1), `LFQ intensity H3` = c(0, 1, 0, 1),
                      `LFQ intensity L1` = c(1, 1, 1, 0), `LFQ intensity L2` = c(1, 1, 1, 0), `LFQ intensity L3` = c(0, 0, 1, 1), check.names = FALSE)
    cl <- data.frame(key = c("k1", "k2", "k3", "k4"), truth_status = c("scored", "scored", "scored", "excluded"), species = c("human", "ecoli", "yeast", "human"), stringsAsFactors = FALSE)
    env <- list(readDatasetTable = function(dir, ds) tbl, loadKeyState = function(dir, ds) list(classes = cl))
    got <- k448CoxPaperKeys(env, "dir", "cox")
    expect_identical(got$key, c("k1", "k2")); expect_identical(got$species, c("human", "ecoli"))      # yeast and the unscored row are out
    tbl$`LFQ intensity L2`[2L] <- 0; tbl$`LFQ intensity L1`[2L] <- 0                                  # one positive L replicate: out
    expect_identical(k448CoxPaperKeys(env, "dir", "cox")$key, "k1")
})
