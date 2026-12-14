# KIT-424: the gui-entry text mask replaces the random suffix of an export id of any length (native-export-, dia-export-).
# Test tooling only. The expected values are the literals the oracles already hold.

test_that("KIT-424: a 9-hex native-export id is masked like a long one", {
  expect_identical(
    guiEntryMask("scripts/proteomics/filtered_session_20261214_101010_native-export-4c75c4a8c.msdia.tar"),
    "scripts/proteomics/filtered_session_<TIME>_native-export-<HEX>.msdia.tar"
  )
  expect_identical(
    guiEntryMask("scripts/proteomics/native_export_complete_native-export-4c75c4a8c.json"),
    "scripts/proteomics/native_export_complete_native-export-<HEX>.json"
  )
  expect_identical(
    guiEntryMask("Filtered session data exported successfully!\nSaved as: filtered_session_20261214_101010_native-export-4c75c4a8c.msdia.tar\nSee summary file for details."),
    "Filtered session data exported successfully!\nSaved as: filtered_session_<TIME>_native-export-<HEX>.msdia.tar\nSee summary file for details."
  )
})

test_that("KIT-424: a 12-hex native-export id and a short dia-export id are masked", {
  expect_identical(guiEntryMask("native_export_complete_native-export-4c75c4a8c1de.json"), "native_export_complete_native-export-<HEX>.json")
  expect_identical(guiEntryMask("scripts/lipidomics/export_complete_dia-export-4c75c.json"), "scripts/lipidomics/export_complete_dia-export-<HEX>.json")
  expect_identical(guiEntryMask("native-export-4c75"), "native-export-<HEX>")
})

test_that("KIT-424: text that is not an export id is left as before", {
  expect_identical(guiEntryMask("iq-science-4c75c4a8c"), "iq-science-4c75c4a8c")
  expect_identical(guiEntryMask("id 4c75c4a8c here"), "id 4c75c4a8c here")
  expect_identical(guiEntryMask("native-export-copy-fixture"), "native-export-copy-fixture")
  expect_identical(guiEntryMask("media-export-4c75c4a8c"), "media-export-4c75c4a8c")
})
