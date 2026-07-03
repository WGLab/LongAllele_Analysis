# run.R — reproduce Figure 5.
#
# Decompresses the bundled inputs under data/ (stored gzipped to keep the repo
# small), then runs the analysis. The analysis script reads its inputs relative
# to FIG5_DIR, which this driver sets to this folder.
#
# Usage:  Rscript run.R
# Output: Figure5.pdf in this folder.

FIG5_DIR <- local({
  a <- commandArgs(FALSE)
  f <- sub("--file=", "", a[grepl("--file=", a)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else normalizePath(getwd())
})
setwd(FIG5_DIR)

# Decompress inputs. Files the analysis reads while still gzipped (the GTEx
# QTL .txt.gz tables) are left compressed.
gz_files <- list.files("data", pattern = "\\.gz$", recursive = TRUE, full.names = TRUE)
gz_files <- gz_files[!grepl("\\.txt\\.gz$", gz_files)]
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

source("Figure5.R")
message("Done. Figure written to: ", file.path(FIG5_DIR, "Figure5.pdf"))
