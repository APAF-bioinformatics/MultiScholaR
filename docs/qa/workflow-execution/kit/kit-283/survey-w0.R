# KIT-283 W0: the Windows survey line (ticket 5.4 / 6.1 step 2). Prints facts only; changes nothing and reads no data.
# It is meant for the distributable workflow's `library` stage on a Windows runner (and the Linux one, as the
# comparison), run with the bundle's own R after the library is installed and moved:
#   Rscript docs/qa/workflow-execution/kit/kit-283/survey-w0.R
# It is NOT a run-tests script (run-tests refuses Windows). The same lines are notes in the Windows branch of
# packaging/verify/check-internal.R, which the existing workflow already runs; this file is the stand-alone form.
cat("W0 machine:", Sys.info()[["machine"]], " sysname:", Sys.info()[["sysname"]], "\n")
cat("W0 long double digits:", .Machine$longdouble.digits, "\n")
cpu <- if (file.exists("/proc/cpuinfo")) grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L] else
    Sys.getenv("PROCESSOR_IDENTIFIER")
cat("W0 cpu:", cpu, "\n")
cat("W0 R:", R.version.string, "\n")
capabilities <- tryCatch(fastduckdb::parquet_writer_capabilities(), error = function(e) e)
cat("W0 fastduckdb::parquet_writer_capabilities():\n")
if (inherits(capabilities, "error")) cat("  error:", conditionMessage(capabilities), "\n") else utils::str(capabilities)
native <- tryCatch({ asNamespace("MultiScholaR")$diaRollupNativeInfo(); "available" }, error = function(e)
    paste0("refused, class ", paste(class(e), collapse = " > "), ": ", conditionMessage(e)))
cat("W0 diaRollupNativeInfo():", native, "\n")
writer <- tryCatch({ asNamespace("MultiScholaR")$workflowFastWriterInfo(); "available" }, error = function(e)
    paste0("refused, class ", paste(class(e), collapse = " > "), ": ", conditionMessage(e)))
cat("W0 workflowFastWriterInfo():", writer, "\n")
cat("W0 manifest present:", nzchar(system.file("duckdb", "linux_amd64", "manifest.rds", package = "MultiScholaR")), "\n")
