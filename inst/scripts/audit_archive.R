#!/usr/bin/env Rscript
# Recompute metrics from completed archived data triplets and SelectedSNP.csv.
# Does not refit any model, and does not change original files.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: Rscript audit_archive.R '/path/to/Simulations'")
root <- path.expand(args[1])
ids <- c("I","II","III","IV","V","VI","VII","VIII")
res <- lapply(ids,function(sc){
  dir <- file.path(root,paste("Simulation",sc))
  f <- read.csv(file.path(dir,"SelectedSNP.csv"),check.names=FALSE)
  # Count actual triplets instead of treating all 100 initialized rows as runs.
  candidates <- function(prefix) {
    z <- list.files(dir,pattern=paste0("^",prefix,"[0-9]+\\.csv$"))
    as.integer(sub(paste0("^",prefix,"([0-9]+)\\.csv$"),"\\1",z))
  }
  reps <- sort(Reduce(intersect,lapply(c("simuX","simuY","simuXc"),candidates)))
  if (!length(reps) || max(reps)>nrow(f)) stop("Invalid archive rows in ",sc)
  x <- as.matrix(f[reps,,drop=FALSE]); storage.mode(x)<-"logical"
  if (anyNA(x)) stop("Missing selection results in ",sc)
  powers <- colMeans(x[,1:5,drop=FALSE])
  data.frame(folder=sc,replicates=length(reps),average_power=mean(powers),
    strict_power=mean(rowSums(x[,1:5,drop=FALSE])==5),
    type_I_error=mean(x[,-(1:5),drop=FALSE]),
    power1=powers[1],power2=powers[2],power3=powers[3],power4=powers[4],power5=powers[5],
    mean_selected=mean(rowSums(x)),row.names=NULL)
})
print(do.call(rbind,res),row.names=FALSE)
