# "Set sample type" pressed with no sample picked says to pick samples first and changes nothing.

test_that("Set sample type with no sample picked says so and changes nothing", {
  for (lane_id in c("prot_lfq", "prot_dia", "lipid_canonical", "metab_lc", "trx_screen")) {
    kit247Lane(lane_id, "import", function(api, probe) {
      tab <- if (identical(probe$lane$omic_type, "proteomics")) "design_matrix-" else "design-"
      b <- function(name) paste0(tab, "builder-", name)
      press <- function() {
        probe$clear_notes()
        kit247Click(api, b("set_sample_role"))
        probe$flush()
        probe$notes()
      }
      api$set(stats::setNames(list("design"), api$tabs))
      api$set(stats::setNames(list("pooled"), b("sample_role_type")))
      notes <- press()
      expect_true(any(grepl("Pick one or more samples first", notes, fixed = TRUE)), info = lane_id)
      expect_false(any(grepl("set for", notes, fixed = TRUE)), info = lane_id)
      # with a sample picked the press sets it, as before
      run <- setdiff(api$choices(b("selected_runs")), "")[[1L]]
      api$set(stats::setNames(list(run), b("sample_role_runs")))
      notes <- press()
      expect_true(any(grepl("set for 1 sample", notes, fixed = TRUE)), info = lane_id)
    })
  }
})
