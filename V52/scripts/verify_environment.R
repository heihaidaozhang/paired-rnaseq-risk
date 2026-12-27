# Check the analysis library, avoiding unrelated user libraries when --local is given.
if (dir.exists("lib")) .libPaths("lib")
args <- commandArgs(TRUE)
versions <- c(edgeR="4.4.1",limma="3.62.1",locfit="1.5-9.12",statmod="1.5.1",lattice="0.22-7")
if (.Platform$endian!="little") stop("Count files and R output require a little-endian build")
if (getRversion()!="4.5.1") message("Reference interpreter was R 4.5.1")
for(pkg in names(versions)){
  stopifnot(packageVersion(pkg)==versions[pkg])
  where<-find.package(pkg)
  if ("--local" %in% args) stopifnot(normalizePath(dirname(where))==normalizePath("lib"))
  cat(pkg,as.character(packageVersion(pkg)),ifelse(dir.exists("lib")&&normalizePath(dirname(where))==normalizePath("lib"),"local","system"),"\n")
}
suppressPackageStartupMessages(library(edgeR))
invisible(loadNamespace("locfit"))
invisible(loadNamespace("statmod"))
invisible(loadNamespace("lattice"))
cat("R",as.character(getRversion()),"reference package versions verified\n")
