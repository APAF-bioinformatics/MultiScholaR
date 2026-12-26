# Audit probe (not for merge): only the helper functions of the lane's folder journey, its tests left out.
for (zz in as.list(parse(testthat::test_path("zzj-uxd-source.txt")))) if (is.call(zz) && identical(as.character(zz[[1]]), "<-") && startsWith(as.character(zz[[2]])[1], ".uxd_")) eval(zz)
if (!exists("e2e_answer_start_again")) e2e_answer_start_again <- function(...) invisible(NULL)
