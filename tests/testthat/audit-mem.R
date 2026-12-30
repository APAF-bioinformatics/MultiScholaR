a <- commandArgs(TRUE); suppressMessages(library(MultiScholaR)); logger::log_threshold(logger::FATAL)
hwm <- function(k = "VmHWM") as.numeric(gsub("[^0-9]", "", grep(k, readLines("/proc/self/status"), value = TRUE)[1])) / 1048576
b <- hwm(); t <- system.time(r <- tryCatch({ p <- suppressWarnings(suppressMessages(MultiScholaR:::previewTrxCountsImport(a[1]))); paste("read", nrow(p$assay_data), "x", ncol(p$assay_data)) },
  error = function(e) paste("MESSAGE:", conditionMessage(e))))
cat(sprintf("%s | start %.2f GiB, peak %.2f GiB, %.0f s | %s\n", basename(a[1]), b, hwm(), t[["elapsed"]], r))
