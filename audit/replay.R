# Audit probe: old records (before KIT-202; staging) replayed by staging and by this commit.
here <- getwd(); out <- file.path(here, "audit-out"); dir.create(out, showWarnings = FALSE); tmp <- Sys.getenv("RUNNER_TEMP", tempdir())
run <- function(dir, ..., log) system2("bash", c("-c", shQuote(paste("cd", shQuote(dir), "&& Rscript", paste(shQuote(c(...)), collapse = " "), ">", shQuote(file.path(out, log)), "2>&1"))))
commits <- c(old = "f9d7d910e7b499c92f4ec11792c3af9fac53b250", staging = "6fec0c6c98")
for (k in names(commits)) { d <- file.path(tmp, paste0("wt-", k)); print(system2("git", c("worktree", "add", "--detach", d, commits[[k]]))) }
for (k in names(commits)) { d <- file.path(tmp, paste0("wt-", k)); s <- file.path(tmp, paste0("stores-", k))
  run(d, file.path(here, "audit/replay_make.R"), s, log = paste0("make-", k, ".txt"))
  run(file.path(tmp, "wt-staging"), file.path(here, "audit/replay_play.R"), s, paste0(k, "->staging"), log = paste0("play-", k, "-staging.txt"))
  run(here, file.path(here, "audit/replay_play.R"), s, paste0(k, "->head"), log = paste0("play-", k, "-head.txt")) }
for (f in list.files(out, "^(make|play).*txt$", full.names = TRUE)) { cat("\n#####", basename(f), "\n"); writeLines(utils::tail(readLines(f), 200)) }
