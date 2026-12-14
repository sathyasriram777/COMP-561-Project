# Stage 7, classic pentamer DNAshape via DNAshapeR.
# Usage: Rscript src/shape_classic.R <windows.fa> <output dir>
# Writes MGW.csv, ProT.csv, Roll.csv, HelT.csv, one row per sequence, in
# input order. NA values at window ends are expected and are absorbed by the
# 7 bp padding, which stage 7 trims. Verified rather than assumed.
args <- commandArgs(trailingOnly = TRUE)
fa <- args[1]; outdir <- args[2]
suppressMessages(library(DNAshapeR))
pred <- getShape(fa)
for (f in c("MGW", "ProT", "Roll", "HelT")) {
  write.csv(pred[[f]], file.path(outdir, paste0(f, ".csv")), row.names = FALSE)
  cat(f, dim(pred[[f]])[1], "x", dim(pred[[f]])[2], "\n")
}
