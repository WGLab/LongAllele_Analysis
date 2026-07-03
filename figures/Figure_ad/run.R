# run.R — reproduce Figure 6 (AD case study; folder name Figure_ad).
#
# Decompresses the bundled inputs under data/ (stored gzipped to keep the repo
# small), then runs the assembler, which sources setup.R and each panel script.
#
# Usage:  Rscript run.R
# Output: figure_ad_main.pdf in this folder.

self <- sub("--file=", "", commandArgs(FALSE)[grepl("--file=", commandArgs(FALSE))][1])
setwd(dirname(normalizePath(self)))

# Decompress inputs. The GTF is left gzipped: setup.R reads it directly with
# `gunzip -c`, so it never needs a plain copy.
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

source("assemble_figure_ad.R")
message("Done. Figure written to: ", file.path(getwd(), "figure_ad_main.pdf"))
