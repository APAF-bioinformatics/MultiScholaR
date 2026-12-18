# K167C-02: the counted reader rule over the invocation plan (plan-reader.R)
pr <- k167Source("plan-reader.R")

planFixture <- function() {
    plan <- data.frame(request = c("r-v8", "r-chk"), dataset = c("v8", "checks"), arms = c("map", "chk"),
                       units = "", chunks = 4L, stringsAsFactors = FALSE)
    expected <- data.frame(dataset = c("v8", "v8", rep("checks", 3L)), unit = c("a", "b", "c1", "c2", "c3"),
                           arm = c("map", "map", "chk", "chk", "chk"), stringsAsFactors = FALSE)
    cells <- list(`r-v8` = data.frame(unit = c("a", "b"), arm = "map", exit = "completed", stringsAsFactors = FALSE),
                  `r-chk` = data.frame(unit = c("c1", "c2", "c3"), arm = "chk", exit = "completed", stringsAsFactors = FALSE))
    prov <- data.frame(request = plan$request, phase = "counted", package_commit = "p", harness_tree = "h",
                       declaration_commit = "d", stringsAsFactors = FALSE)
    expect <- list(phase = "counted", package_commit = "p", harness_tree = "h", declaration_commit = "d")
    list(plan = plan, cells = cells, prov = prov, expected = expected, expect = expect)
}

test_that("T-PLAN-1: the planned cells, once each, all completed, one set of commits: ok", {
    f <- planFixture()
    expect_true(pr$k167PlanCheck(f$plan, f$cells, f$prov, f$expected, f$expect)$ok)
})

test_that("T-PLAN-2: every departure from the plan is no result", {
    f <- planFixture()
    chk <- function(cells = f$cells, prov = f$prov, plan = f$plan, expect = f$expect) {
        pr$k167PlanCheck(plan, cells, prov, f$expected, expect)
    }
    narrower <- f$cells; narrower$`r-chk` <- narrower$`r-chk`[1:2, ]
    expect_false(chk(narrower)$ok)                                            # a narrower --units
    cross <- f$cells; cross$`r-v8` <- rbind(cross$`r-v8`, data.frame(unit = "a", arm = "chk", exit = "refused"))
    expect_false(chk(cross)$ok)                                               # a cross cell
    extra <- c(f$cells, list(`r-extra` = f$cells$`r-v8`))
    expect_false(chk(extra)$ok)                                               # a request outside the plan
    expect_false(chk(f$cells[1L])$ok)                                         # a plan request never run
    dup <- f$cells; dup$`r-chk` <- rbind(dup$`r-chk`, dup$`r-chk`[1L, ])
    expect_false(chk(dup)$ok)                                                 # a repeated cell
    refused <- f$cells; refused$`r-chk`$exit[2L] <- "refused"
    expect_false(chk(refused)$ok)                                             # a cell that did not complete
    other <- f$prov; other$package_commit[2L] <- "q"
    expect_false(chk(prov = other)$ok)                                        # requests on different commits
    # K167S-08: consistent but wrong phase or commits (a non-counted run at one consistent commit) is no result
    lifecycle <- f$prov; lifecycle$phase <- "lifecycle"
    expect_false(chk(prov = lifecycle)$ok)
    expect_false(chk(expect = replace(f$expect, "declaration_commit", "other"))$ok)
    expect_false(chk(expect = replace(f$expect, "package_commit", "other"))$ok)
    expect_false(chk(expect = replace(f$expect, "harness_tree", "other"))$ok)
    expect_error(pr$k167PlanCheck(f$plan, f$cells, f$prov, f$expected, list(phase = "counted")), "no result")
})

test_that("T-READ-1: the check readers need exactly one well-formed row per counted unit and no more (K167C-03)", {
    us <- c("v1_a", "v2_b", "v4_c")
    ok <- data.frame(unit = us, call_statistic = c("primary=0;proteins=5", "primary=2;rows=3", "primary=0"), stringsAsFactors = FALSE)
    expect_identical(unname(pr$k167ReadCheckCounts(ok, us)), c(0L, 2L, 0L))
    expect_error(pr$k167ReadCheckCounts(ok[-2L, ], us), "no result")                        # a missing unit
    expect_error(pr$k167ReadCheckCounts(rbind(ok, ok[1L, ]), us), "no result")              # a repeated row
    bad <- ok; bad$call_statistic[3L] <- "arm_not_completed"
    expect_error(pr$k167ReadCheckCounts(bad, us), "no result")                              # a malformed row
    expect_error(pr$k167ReadCheckCounts(ok, c(us, "v1_a")), "no result")                    # repeated counted units
    expect_identical(names(pr$k167ReadCheckCounts(rbind(ok, data.frame(unit = "other", call_statistic = "primary=9")), us)), us)
})
