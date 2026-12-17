# K167C-02: the counted reader rule over the invocation plan (plan-reader.R)
pr <- k167Source("plan-reader.R")

planFixture <- function() {
    plan <- data.frame(request = c("r-v8", "r-chk"), dataset = c("v8", "checks"), arms = c("map", "chk"),
                       units = "", chunks = 4L, stringsAsFactors = FALSE)
    expected <- data.frame(dataset = c("v8", "v8", rep("checks", 3L)), unit = c("a", "b", "c1", "c2", "c3"),
                           arm = c("map", "map", "chk", "chk", "chk"), stringsAsFactors = FALSE)
    cells <- list(`r-v8` = data.frame(unit = c("a", "b"), arm = "map", exit = "completed", stringsAsFactors = FALSE),
                  `r-chk` = data.frame(unit = c("c1", "c2", "c3"), arm = "chk", exit = "completed", stringsAsFactors = FALSE))
    prov <- data.frame(request = plan$request, package_commit = "p", harness_tree = "h", declaration_commit = "d",
                       stringsAsFactors = FALSE)
    list(plan = plan, cells = cells, prov = prov, expected = expected)
}

test_that("T-PLAN-1: the planned cells, once each, all completed, one set of commits: ok", {
    f <- planFixture()
    expect_true(pr$k167PlanCheck(f$plan, f$cells, f$prov, f$expected)$ok)
})

test_that("T-PLAN-2: every departure from the plan is no result", {
    f <- planFixture()
    chk <- function(cells = f$cells, prov = f$prov, plan = f$plan) pr$k167PlanCheck(plan, cells, prov, f$expected)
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
})
