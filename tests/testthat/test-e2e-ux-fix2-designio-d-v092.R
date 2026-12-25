library(testthat)

# Projects made, run and saved from Summary by v0.9.2 itself, then opened, run and opened twice more by this version.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
Sys.setenv(UXB1_VERSION = tempfile("uxb1-version"))

for (lane_id in c("prot_lfq", "prot_dia_limpa", "prot_dia", "prot_tmt", "prot_lfq_fragpipe")) local({
  lane_id <- lane_id
  test_that(sprintf("UXB1 %s: a v0.9.2 project keeps the formula last analysed", lane_id), {
    skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
    project <- .uxb_project(lane_id, "v092", old = Sys.getenv("UXB1_OLD_LIB"))
    file.create(Sys.getenv("UXB1_VERSION"))
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_run(project, app, .uxb_last)
      .uxb_summary(project, app)
    }, old = TRUE)
    version <- readLines(Sys.getenv("UXB1_VERSION"))
    cat("UXB1", lane_id, "old app was", version, "\\n")
    expect_true(any(grepl("^0[.]9[.]2.*has this change: FALSE", version)))
    .uxb_session(project, function(app) {
      .uxb_check(project, app, .uxb_last)
      .uxb_run(project, app, .uxb_first)
    })
    .uxb_session(project, function(app) {
      .uxb_check(project, app, .uxb_first)
      .uxb_run(project, app, .uxb_first)
      .uxb_summary(project, app)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_first))
  })
})
