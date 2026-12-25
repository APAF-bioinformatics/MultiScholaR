root <- commandArgs(TRUE)[1]; f <- MultiScholaR:::setupFolderVerdict
print(Sys.getlocale()); print(tempdir())
n <- c("plain", "two words", "\u00e9 \u00fc", "\u6587\u4ef6", "a&b", "it's", "50%PATH%", "(x) [y]", "-e", "--args", "$HOME", "a;b", "x#1", "a^b!c", "`tick`", "trail'", strrep("long", 30))
for (x in n) { d <- file.path(root, x); made <- dir.create(d, showWarnings = FALSE); t <- proc.time()[[3]]
  for (w in c(d, gsub("/", "\\\\", d))) { v <- tryCatch(f(w, file.path(w, "p")), error = function(e) list(refusal = conditionMessage(e)))
  cat(sprintf("%-22s made %s %5.1f s ", encodeString(substr(x, 1, 20)), made, proc.time()[[3]] - t), if (is.null(v$refusal)) "ok" else v$refusal, "warnings", length(v$warnings), "left", length(list.files(d, all.files = TRUE, no.. = TRUE)), "\n") } }
