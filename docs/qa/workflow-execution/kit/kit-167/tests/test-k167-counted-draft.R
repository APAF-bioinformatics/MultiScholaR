# The counted declaration draft (evidence/counted-draft, not frozen): its units, expected cell set, invocation plan and
# pins are consistent with each other and with the code (K167C-02, K167S-08, VAL-1145).

LIFECYCLE_INPUTS_SHA <- "15aebd2829e7a2ef868532db44d9f6cffb2883622e3724e45f90c40297f585a7"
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
    expect_identical(nrow(exp), 85L)
    expect_identical(sum(exp$arm == "map"), 40L)
    expect_identical(sum(exp$arm == "chk"), 45L)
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
    expect_true(all(pend %in% "constructions-counted.R"))
    expect_true(startsWith(decl$inputs$sha256, "PENDING") || identical(decl$inputs$sha256, LIFECYCLE_INPUTS_SHA))   # ruling (c): the lifecycle's own inputs.tsv
    paths <- vapply(decl$code, `[[`, "", "path")
    expect_true(all(c("expected-v4.tsv", "expected-v4b.tsv", "groups-v1.tsv", "counted-reader.R") %in% paths))
    expect_false("derive-v4c.R" %in% paths)                       # K167D-04: a pinned .R is sourced into every cell
    expect_identical(decl$blind$seed, 167201L)
    expect_true(length(decl$changes_from_lifecycle) >= 1L)
    expect_true(all(vapply(decl$changes_from_lifecycle, function(x) nzchar(x$reason), NA)))
    b <- utils::read.delim(file.path(kit, "v4-retrieval", "expected-v4b.tsv"), colClasses = "character")
    a4 <- utils::read.delim(file.path(kit, "expected-v4.tsv"), colClasses = "character")
    expect_identical(names(b), c("item", "expected"))
    expect_identical(nrow(b), 44L)
    expect_identical(nrow(a4), 32L)
    expect_false(anyDuplicated(c(a4$item, b$item)) > 0L)           # 32 + 44 = 76 items, none twice (K167D-05)
    expect_identical(sha(file.path(kit, "v4-retrieval", "expected-v4b.tsv")),
                     "44fc146f571875b5c009ce9009e78e2ff694b37f3f75a582ec0d0480dfa7f37c")
    expect_identical(sha(file.path(kit, "expected-v4.tsv")),
                     "f9d778ebef6adc336a81c5c518f668eff4db7e1b2fd93a985c3c89c69af2b22e")
    ck <- k167Source("checks.R")
    both <- rbind(a4, b)
    obs <- data.frame(item = both$item, observed = as.integer(both$expected))     # an observed table equal to the expected ones
    v4 <- ck$k167V4(obs, transform(both, expected = as.integer(expected)))
    expect_identical(nrow(v4), 76L)
    expect_true(all(v4$equal))
})

test_that("T-CD-5: each job's script timeouts plus the 14 min set-up equal its section-11 ceiling (K167P-05, K167D-09)", {
    plan <- readTsv("design-invocations.tsv")
    ceiling <- c(L1 = 235, L2 = 90, L3 = 60, L4 = 280)          # L1 re-sized at the freeze audit (K167D-16)
    got <- tapply(as.numeric(plan$script_timeout_minutes), plan$job, sum) + 14
    expect_identical(sort(names(got)), sort(names(ceiling)))
    expect_equal(as.numeric(got[names(ceiling)]), as.numeric(ceiling))
    expect_equal(sum(ceiling) + 300, 965)              # with the Windows job limit of 300 min: 16.08 rh (K167D-18)
})

test_that("T-CD-6: the determinism repeat is V6 at threads 1, as K167M-14 says, and the thread parse reads it (K167D-12)", {
    det <- readTsv("units-checks_det.tsv")$unit
    expect_identical(det, paste0("v6_", c("B36", "BPH2900", "KPC2", "HKU419"), "_map_t1_rep"))
    arms <- k167Source("arms-k167.R")
    expect_true(all(vapply(det, arms$k167UnitThreads, 0L) == 1L))
})
