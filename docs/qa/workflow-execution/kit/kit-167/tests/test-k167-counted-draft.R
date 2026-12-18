# The counted declaration draft (evidence/counted-draft, not frozen): its units, expected cell set, invocation plan and
# pins are consistent with each other and with the code (K167C-02, K167S-08, VAL-1145).

draftDir <- function() file.path(k167Dir(), "evidence", "counted-draft")
readTsv <- function(f) utils::read.delim(file.path(draftDir(), f), colClasses = "character", stringsAsFactors = FALSE)
readDraft <- function() jsonlite::fromJSON(file.path(draftDir(), "declaration.json"), simplifyVector = FALSE)

test_that("T-CD-1: the V8 tables are the 40 counted units of k167CountedUnits (seeds 1 to 5, no seed 0)", {
    gen <- k167Source("construct-v8.R")
    counted <- gen$k167CountedUnits()
    got <- do.call(rbind, lapply(gen$K167_V8_REFERENCES, function(r) cbind(readTsv(sprintf("units-v8_%s.tsv", r)), reference = r)))
    expect_identical(nrow(got), 40L)
    expect_setequal(got$unit, counted$unit)
    expect_false(anyDuplicated(got$unit) > 0L)
    expect_false(any(grepl("_s0_", got$unit)))
    expect_true(all(got$unit_role == "independent"))
})

test_that("T-CD-2: the expected cells are the declared datasets' units times their arm, once, no cross cells", {
    decl <- readDraft()
    exp <- readTsv("expected-cells.tsv")
    want <- do.call(rbind, lapply(decl$datasets, function(d) {
        u <- readTsv(basename(d$units$table))$unit
        data.frame(dataset = d$id, unit = u, arm = if (startsWith(d$id, "v8_")) "map" else "chk", stringsAsFactors = FALSE)
    }))
    key <- function(x) paste(x$dataset, x$unit, x$arm, sep = "|")
    expect_setequal(key(exp), key(want))
    expect_false(anyDuplicated(key(exp)) > 0L)
    expect_identical(nrow(exp), 89L)
    expect_identical(sum(exp$arm == "map"), 40L)
    expect_identical(sum(exp$arm == "chk"), 49L)
})

test_that("T-CD-3: the invocation plan names every dataset once with its arm, no --units, and the planned cells pass the plan reader", {
    decl <- readDraft()
    plan <- readTsv("design-invocations.tsv")
    exp <- readTsv("expected-cells.tsv")
    expect_setequal(plan$dataset, vapply(decl$datasets, `[[`, "", "id"))
    expect_false(anyDuplicated(plan$request) > 0L)
    expect_false(anyDuplicated(plan$dataset) > 0L)
    expect_true(all(plan$units == ""))
    expect_true(all(plan$arms == ifelse(startsWith(plan$dataset, "v8_"), "map", "chk")))
    expect_true(all(plan$chunks == "4"))
    pr <- k167Source("plan-reader.R")
    cells <- stats::setNames(lapply(plan$dataset, function(d) {
        e <- exp[exp$dataset == d, ]
        data.frame(unit = e$unit, arm = e$arm, exit = "completed", stringsAsFactors = FALSE)
    }), plan$request)
    prov <- data.frame(request = plan$request, phase = "counted", package_commit = "p", harness_tree = "h",
                       declaration_commit = "d", stringsAsFactors = FALSE)
    expect <- list(phase = "counted", package_commit = "p", harness_tree = "h", declaration_commit = "d")
    expect_true(pr$k167PlanCheck(plan, cells, prov, exp, expect)$ok)
    cells[[1L]] <- rbind(cells[[1L]], data.frame(unit = "UP000000750_s0_main", arm = "map", exit = "completed"))
    expect_false(pr$k167PlanCheck(plan, cells, prov, exp, expect)$ok)          # a lifecycle unit among the counted cells
})

test_that("T-CD-4: the draft's pins equal the files; only the known values are PENDING; V4 uses the widened table (VAL-1145)", {
    decl <- readDraft()
    sha <- function(p) digest::digest(file = p, algo = "sha256")
    kit <- k167Dir()
    where <- function(p) {
        c(file.path(draftDir(), p), file.path(kit, p), file.path(kit, "v4-retrieval", p))[file.exists(c(file.path(draftDir(), p),
                                                                                                          file.path(kit, p),
                                                                                                          file.path(kit, "v4-retrieval", p)))][1L]
    }
    pend <- character()
    for (x in decl$code) {
        if (startsWith(x$sha256, "PENDING")) { pend <- c(pend, x$path); next }
        f <- where(x$path)
        if (grepl("^members-", x$path)) f <- file.path(kit, "evidence", "lifecycle", x$path)
        expect_false(is.na(f), info = x$path)
        expect_identical(sha(f), x$sha256, info = x$path)
    }
    expect_identical(pend, "constructions-counted.R")
    expect_true(startsWith(decl$inputs$sha256, "PENDING"))
    paths <- vapply(decl$code, `[[`, "", "path")
    expect_true("expected-v4b.tsv" %in% paths)
    expect_false("expected-v4.tsv" %in% paths)
    b <- utils::read.delim(file.path(kit, "v4-retrieval", "expected-v4b.tsv"), colClasses = "character")
    expect_identical(names(b), c("item", "expected"))
    expect_identical(nrow(b), 44L)
    expect_false(anyDuplicated(b$item) > 0L)
    expect_identical(sha(file.path(kit, "v4-retrieval", "expected-v4b.tsv")),
                     "44fc146f571875b5c009ce9009e78e2ff694b37f3f75a582ec0d0480dfa7f37c")
    ck <- k167Source("checks.R")
    obs <- data.frame(item = b$item, observed = as.integer(b$expected))     # an observed table equal to the expected one
    v4 <- ck$k167V4(obs, transform(b, expected = as.integer(expected)))
    expect_true(all(v4$equal))
})
