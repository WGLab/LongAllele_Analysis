# run.R — reproduce Figure 2.
#
# Decompresses the bundled inputs under data/ (stored gzipped to keep the repo
# small), then runs the analysis. Figure2.R sources setup.R itself.
#
# Usage:  Rscript run.R
# Output: panel_abcd.pdf in this folder.

self <- sub("--file=", "", commandArgs(FALSE)[grepl("--file=", commandArgs(FALSE))][1])
setwd(dirname(normalizePath(self)))

gz_files <- list.files("data", pattern = "\\.gz$", recursive = TRUE, full.names = TRUE)
message(sprintf("Decompressing %d input file(s)...", length(gz_files)))
for (gz in gz_files) {
  out <- sub("\\.gz$", "", gz)
  if (file.exists(out) && file.info(out)$mtime >= file.info(gz)$mtime) next
  ic <- gzfile(gz, "rb"); oc <- file(out, "wb")
  repeat {
    chunk <- readBin(ic, "raw", n = 1e7)
    if (length(chunk) == 0) break
    writeBin(chunk, oc)
  }
  close(ic); close(oc)
}

source("Figure2.R")
message("Done. Figure written to: ", file.path(getwd(), "panel_abcd.pdf"))
