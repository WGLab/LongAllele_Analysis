# run.R — reproduce Figure 4.
#
# Decompresses the bundled inputs under data/ (stored gzipped to keep the repo
# small), then runs the analysis. Figure4.R sources setup.R itself.
#
# The two sashimi scripts (clu_sashimi.R, dyrk4_sashimi.R) are standalone panel
# generators; Figure4.R reuses dyrk4_sashimi.R's helper functions. To rebuild a
# sashimi panel on its own, run e.g. `Rscript dyrk4_sashimi.R` after this.
#
# Usage:  Rscript run.R
# Output: Figure4.pdf in this folder.

self <- sub("--file=", "", commandArgs(FALSE)[grepl("--file=", commandArgs(FALSE))][1])
setwd(dirname(normalizePath(self)))

# Decompress gzipped inputs. Files that the analysis reads while still gzipped
# (the cell-type isoform_agg tables) keep their .gz alongside, so decompressing
# them is harmless.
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

source("Figure4.R")
message("Done. Figure written to: ", file.path(getwd(), "Figure4.pdf"))
