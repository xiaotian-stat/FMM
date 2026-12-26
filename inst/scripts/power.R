#!/usr/bin/env Rscript
# Usage: Rscript power.R /path/to/Simulation\ I/SelectedSNP.csv [1,2,...]
# If replicate IDs are omitted, determine completed replicates from CSV triplets.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L)
  stop("Usage: Rscript power.R SelectedSNP.csv [1,2,...]")
path <- normalizePath(path.expand(args[1L]),mustWork=TRUE)
sel <- read.csv(path,check.names=FALSE)
if(ncol(sel)<=5L) stop("Expected five true markers followed by null markers.")
if(length(args)==2L) {
  reps <- unique(suppressWarnings(as.integer(strsplit(args[2L],",",fixed=TRUE)[[1]])))
} else {
  ids <- function(prefix) {
    z <- list.files(dirname(path),pattern=paste0("^",prefix,"[0-9]+\\.csv$"))
    as.integer(sub(paste0("^",prefix,"([0-9]+)\\.csv$"),"\\1",z))
  }
  reps <- sort(Reduce(intersect,lapply(c("simuY","simuX","simuXc"),ids)))
}
if(!length(reps) || anyNA(reps) || any(reps<1L | reps>nrow(sel)))
  stop("Supply valid completed replicate row indices or the corresponding data triplets.")
s <- as.matrix(sel[reps,,drop=FALSE])
storage.mode(s) <- "logical"
if(anyNA(s)) stop("Missing or invalid selection entries.")
power <- colMeans(s[,1:5,drop=FALSE])
print(c(replicates=length(reps), average_power=mean(power),
        strict_power=mean(rowSums(s[,1:5,drop=FALSE])==5L),
        type_I_error=mean(s[,-(1:5),drop=FALSE]),
        setNames(power,paste0("power_",1:5)),
        mean_selected=mean(rowSums(s))))
