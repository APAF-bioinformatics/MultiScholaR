library(testthat)

# Probe: a project made, analysed with an edited formula and saved from Summary by v0.9.2 itself, opened by this version.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)

for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) local({
  lane_id <- lane_id
  test_that(sprintf("UXB1 %s: a project saved from Summary by v0.9.2 opens with the formula run last", lane_id), {
    skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
    project <- .uxb_project(lane_id, "v092", old = Sys.getenv("UXB1_OLD_LIB"))
    .uxb_session(project, function(app) {
      cat("UXB1 old version:", as.character(utils::packageVersion("MultiScholaR", lib.loc = project$old)), "\n")
      .uxb_prepare(project, app)
      .uxb_run(project, app, .uxb_last)
      .uxb_summary(project, app)
    }, old = TRUE)
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_last))
  })
})
