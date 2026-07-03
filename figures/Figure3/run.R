# run.R — reproduce Figure 3.
#
# Decompresses the bundled inputs under data/ (stored gzipped to keep the repo
# small), then runs the analysis. figure3.r sources setup.R itself.
#
# Usage:  Rscript run.R
# Output: figure3.pdf in this folder.

self <- sub("--file=", "", commandArgs(FALSE)[grepl("--file=", commandArgs(FALSE))][1])
setwd(dirname(normalizePath(self)))

# Decompress inputs. The GTF is left gzipped: the analysis reads it directly
# with `gzip -dc`, so it never needs a plain copy.
gz_files <- list.files("data", pattern = "\\.gz$", recursive = TRUE, full.names = TRUE)
gz_files <- gz_files[!grepl("\\.gtf\\.gz$", gz_files)]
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

source("figure3.r")
message("Done. Figure written to: ", file.path(getwd(), "figure3.pdf"))
