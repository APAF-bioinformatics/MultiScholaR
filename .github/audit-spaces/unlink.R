say <- function(...) cat("AUDIT U ", ..., "\n", sep = "")
v <- function(n) { d <- file.path("C:/victims", n); dir.create(file.path(d, "sub"), recursive = TRUE); writeLines("k", file.path(d, "keep.txt")); writeLines("k", file.path(d, "sub", "deep.txt")); d }
st <- function(d) paste(if (file.exists(file.path(d, "keep.txt"))) "file kept" else "FILE DELETED", if (file.exists(file.path(d, "sub", "deep.txt"))) "deep file kept" else "DEEP FILE DELETED")
for (f in c(FALSE, TRUE)) { d <- v(paste0("r-in", f)); x <- paste0("C:/r-x", f); dir.create(file.path(x, "a"), recursive = TRUE); Sys.junction(d, file.path(x, "j")); Sys.junction(d, file.path(x, "a", "j"))
    unlink(x, recursive = TRUE, force = f); say("unlink, junction inside, force ", f, ": ", st(d), "; folder left ", dir.exists(x)) }
d <- v("r-top"); Sys.junction(d, "C:/r-top"); unlink("C:/r-top", recursive = TRUE); say("unlink, junction itself: ", st(d), "; left ", dir.exists("C:/r-top"))
