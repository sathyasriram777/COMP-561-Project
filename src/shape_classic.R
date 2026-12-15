# Stage 7, classic pentamer DNAshape via DNAshapeR.
# Usage: Rscript src/shape_classic.R <windows.fa> <output dir>
# One row per sequence in input order. NA at the window ends is expected and is
# absorbed by the padding that stage 8 trims.
args <- commandArgs(trailingOnly = TRUE)
fa <- args[1]; outdir <- args[2]
suppressMessages(library(DNAshapeR))
pred <- getShape(fa)
for (f in c("MGW", "ProT", "Roll", "HelT")) {
  write.csv(pred[[f]], file.path(outdir, paste0(f, ".csv")), row.names = FALSE)
  cat(f, dim(pred[[f]])[1], "x", dim(pred[[f]])[2], "\n")
}
