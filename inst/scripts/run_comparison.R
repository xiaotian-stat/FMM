#!/usr/bin/env Rscript
# Run using the ORIGINAL data folder, with all outputs in a separate directory.
# Rscript run_comparison.R '/path/to/Simulations' '/path/to/results' --replicates=1
# Rscript run_comparison.R '/path/to/Simulations' '/path/to/results' --burnin=1000 --draws=1000

args <- commandArgs(trailingOnly = TRUE)
usage <- function() {
  cat(paste(
    "Usage: Rscript run_comparison.R SIMULATION_ROOT OUTPUT_DIR [options]",
    "  --scenarios=I,II,III,IV,V,VI,VII,VIII   --replicates=1,2,... (default: discover)",
    "  --burnin=1000 --draws=1000 --seed=20261225 --v=5",
    "  --baseline=scalar_genetic|scalar_all|both",
    "  --basis-mode=archived|nested --selection=marginal|legacy --score=curve|basis",
    "  --max-markers=100 --min-markers=0 --test-fraction=0 --progress-every=100",
    "  --track-markers=1,2,3,4,5 (optional; not used for selection)",
    "  --resume=true (only with identical settings; completed paired runs skipped)",
    sep="\n"), "\n")
}
if (length(args) < 2) {usage(); quit(status=1)}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
library(FMM)

root <- normalizePath(path.expand(args[1]), mustWork = TRUE)
out_raw <- path.expand(args[2])
if (!dir.exists(out_raw)) dir.create(out_raw, recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(out_raw,mustWork=TRUE)
if (identical(out,root) || startsWith(out,paste0(root,.Platform$file.sep)))
  stop("Use an output directory outside the original Simulations folder.")
opts <- list(scenarios="I,II,III,IV,V,VI,VII,VIII",replicates="all",
  burnin="1000",draws="1000",seed="20261225",v="5",baseline="scalar_genetic",
  `basis-mode`="archived",selection="marginal",score="curve",`max-markers`="100",
  `min-markers`="0",`test-fraction`="0",`progress-every`="100",
  `track-markers`="",resume="false")
if (length(args)>2) for (a in args[-c(1,2)]) {
  if (!grepl("^--[^=]+=",a)) stop("Expected --name=value: ",a)
  key <- sub("=.*$","",sub("^--","",a)); val <- sub("^[^=]*=","",a)
  if (!key %in% names(opts)) stop("Unknown option: ",key)
  opts[[key]] <- val
}
num <- function(key) {
  x <- suppressWarnings(as.numeric(opts[[key]])); if (!is.finite(x)) stop("Invalid numeric option: ",key); x
}
integer_opt <- function(key, min=0) {
  x <- num(key); if (x != as.integer(x) || x < min) stop("Invalid integer option: ",key); as.integer(x)
}
parse_ints <- function(s) {
  if (!nzchar(s)) return(integer(0))
  x <- suppressWarnings(as.integer(strsplit(s,",",fixed=TRUE)[[1]]))
  if (anyNA(x) || any(x < 1)) stop("Expected positive integer list: ",s); unique(x)
}
scenarios <- unique(strsplit(opts$scenarios,",",fixed=TRUE)[[1]])
all_ids <- c("I","II","III","IV","V","VI","VII","VIII")
if (!all(scenarios %in% all_ids)) stop("Invalid scenario list.")
base_modes <- switch(opts$baseline, scalar_genetic="scalar_genetic", scalar_all="scalar_all",
                     both=c("scalar_genetic","scalar_all"), stop("Invalid baseline mode."))
modes <- c("functional",base_modes)
burnin <- integer_opt("burnin"); draws <- integer_opt("draws",1)
seed <- integer_opt("seed",1); v <- integer_opt("v",4)
max_markers <- integer_opt("max-markers"); min_markers <- integer_opt("min-markers")
progress <- integer_opt("progress-every"); holdout <- num("test-fraction")
if (holdout < 0 || holdout >= .5) stop("test-fraction must be in [0,.5).")
if (!opts$`basis-mode` %in% c("archived","nested") ||
    !opts$selection %in% c("marginal","legacy") || !opts$score %in% c("curve","basis"))
  stop("Invalid basis or selection settings.")
track <- parse_ints(opts$`track-markers`)
resume <- tolower(opts$resume) == "true"
config <- c(list(root=root, package_version=as.character(packageVersion("FMM")),
    runner_md5=unname(tools::md5sum(script))), opts[setdiff(names(opts),"resume")])
config_file <- file.path(out,"run_config.rds")
if (file.exists(config_file)) {
  if (!resume || !identical(readRDS(config_file),config))
    stop("Existing run: choose a new OUTPUT_DIR or resume with identical settings.")
} else {
  if (length(list.files(out,all.files=TRUE,no..=TRUE))) stop("Output directory must be empty for a new run.")
  saveRDS(config,config_file)
}
# Compilation occurs during package installation and is excluded from timing.
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))

read_rep <- function(dir,r) {
  paths <- file.path(dir,paste0(c("simuY","simuX","simuXc"),r,".csv"))
  if (!all(file.exists(paths))) stop("Incomplete replicate ",r," in ",dir)
  z <- lapply(paths,read.csv,check.names=FALSE,stringsAsFactors=FALSE)
  y <- as.matrix(z[[1]]); x <- as.matrix(z[[2]]); xc <- as.matrix(z[[3]])
  if (nrow(y) %% nrow(x) != 0) stop("Invalid number of response rows.")
  J <- nrow(y)%/%nrow(x)
  list(Y=y,X=x,Xc=xc,J=J)
}
subset_subjects <- function(dat, ids) {
  rows <- as.vector(t(outer(ids-1L,seq_len(dat$J),function(i,j) i*dat$J+j)))
  list(Y=dat$Y[rows,,drop=FALSE], X=dat$X[ids,,drop=FALSE],
       Xc=dat$Xc[ids,,drop=FALSE], J=dat$J)
}

# Each paired replicate is an independent checkpoint, written atomically.
aggregate_results <- function() {
  files <- sort(list.files(out,pattern="^pair_[IVX]+_[0-9]+\\.rds$",full.names=TRUE))
  if (!length(files)) return(invisible(NULL))
  items <- lapply(files,readRDS)
  rows <- do.call(rbind,lapply(items,function(x)x$metrics))
  write.csv(rows,file.path(out,"replicate_metrics.csv"),row.names=FALSE)
  keys <- unique(rows[,c("scenario","mode")])
  numeric_cols <- setdiff(names(rows)[vapply(rows,is.numeric,logical(1))],
                         c("replicate","n","J","K","p","n_train","n_test","basis_dim","L","seed"))
  stats <- lapply(seq_len(nrow(keys)), function(i){
    z <- rows[rows$scenario==keys$scenario[i]&rows$mode==keys$mode[i],,drop=FALSE]
    avg <- vapply(z[numeric_cols],function(x) if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE),numeric(1))
    data.frame(scenario=keys$scenario[i],mode=keys$mode[i],replicates=nrow(z),as.list(avg),check.names=FALSE)
  })
  write.csv(do.call(rbind,stats),file.path(out,"scenario_summary.csv"),row.names=FALSE)
  # Paired differences: functional minus scalar; same data and train/test split.
  contrasts <- lapply(base_modes,function(m){
    a <- rows[rows$mode=="functional",,drop=FALSE]; b <- rows[rows$mode==m,,drop=FALSE]
    key <- c("scenario","replicate")
    merged <- merge(a,b,by=key,suffixes=c("_functional","_scalar"))
    if (!nrow(merged)) return(NULL)
    ans <- data.frame(scenario=merged$scenario,replicate=merged$replicate,baseline=m)
    for (k in numeric_cols) ans[[paste0("delta_",k)]] <-
      merged[[paste0(k,"_functional")]]-merged[[paste0(k,"_scalar")]]
    ans
  })
  if(length(Filter(Negate(is.null),contrasts)))
    write.csv(do.call(rbind,contrasts),file.path(out,"paired_differences.csv"),row.names=FALSE)
  invisible(rows)
}

for (sc in scenarios) {
  dir <- file.path(root,paste("Simulation",sc))
  if (!dir.exists(dir)) stop("Scenario folder not found: ",dir)
  candidates <- function(prefix) {
    f <- list.files(dir,pattern=paste0("^",prefix,"[0-9]+\\.csv$"))
    as.integer(sub(paste0("^",prefix,"([0-9]+)\\.csv$"),"\\1",f))
  }
  reps <- sort(Reduce(intersect,lapply(c("simuX","simuY","simuXc"),candidates)))
  if (opts$replicates!="all") {
    req <- parse_ints(opts$replicates)
    if (!all(req %in% reps)) stop("Requested replicate(s) are missing in ",sc)
    reps <- req
  }
  if (!length(reps)) stop("No complete data triplets in ",sc)
  for (r in reps) {
    checkpoint <- file.path(out,paste0("pair_",sc,"_",sprintf("%03d",r),".rds"))
    if (resume && file.exists(checkpoint)) {message("Skipping completed ",sc,"/",r);next}
    if (file.exists(checkpoint)) stop("Checkpoint exists: ",checkpoint)
    message("Starting scenario ",sc,", replicate ",r)
    dat <- read_rep(dir,r); n <- nrow(dat$X); K <- ncol(dat$Y)
    # Pair-specific deterministic splitting, independent of method and order.
    pair_seed <- seed + match(sc,all_ids)*10000L + r*10L
    set.seed(pair_seed)
    nt <- if (holdout>0) max(1L,floor(n*holdout)) else 0L
    test_ids <- if(nt) sort(sample.int(n,nt)) else integer(0)
    train_ids <- setdiff(seq_len(n),test_ids)
    train <- subset_subjects(dat,train_ids)
    test <- if(nt) subset_subjects(dat,test_ids) else NULL
    prep <- prepare_fmm(train$Y,train$X,train$Xc,v=v,basis_mode=opts$`basis-mode`)
    truth <- archive_truth(sc,K)
    fits <- selections <- list(); metrics <- list()
    for (mode in modes) {
      mode_seed <- pair_seed+match(mode,c("functional","scalar_genetic","scalar_all"))
      fit <- fit_fmm(prep,mode=mode,burnin=burnin,draws=draws,seed=mode_seed,
                     track_markers=track,progress_every=progress)
      sel <- select_markers(fit,prep,max_markers=max_markers,criterion=opts$selection,
                            score=opts$score,min_markers=min_markers)
      metric <- c(selection_metrics(sel$selected,sel$score,1:5),estimation_metrics(fit,sel,truth))
      heldout_rmse <- NA_real_
      heldout_selected_rmse <- NA_real_
      if (nt) {
        s <- rep(seq_len(nt),each=test$J)
        pred <- predict_fmm(fit,test$X,test$Xc)
        pred_s <- predict_fmm(fit,test$X,test$Xc,sel$selected)
        heldout_rmse <- sqrt(mean((test$Y-pred[s,,drop=FALSE])^2))
        heldout_selected_rmse <- sqrt(mean((test$Y-pred_s[s,,drop=FALSE])^2))
      }
      metrics[[mode]] <- data.frame(scenario=sc,replicate=r,mode=mode,n=n,J=dat$J,K=K,
        p=ncol(dat$X),n_train=length(train_ids),n_test=nt,basis_dim=fit$dg,L=fit$L,
        seed=mode_seed,as.list(metric),heldout_rmse=heldout_rmse,
        heldout_selected_rmse=heldout_selected_rmse,prep_sec=prep$prep_sec,
        fit_sec=fit$elapsed_sec,selection_sec=sel$elapsed_sec,
        model_sec=fit$elapsed_sec+sel$elapsed_sec,check.names=FALSE)
      fits[[mode]] <- fit; selections[[mode]] <- sel
      message(mode," selected ",sel$k,"; TPR=",round(metric["tpr"],3),
              "; fit seconds=",round(fit$elapsed_sec,2))
    }
    result <- list(scenario=sc,replicate=r,train_ids=train_ids,test_ids=test_ids,
      metrics=do.call(rbind,metrics),fits=fits,selections=selections,config=config)
    temporary <- paste0(checkpoint,".tmp")
    saveRDS(result,temporary)
    if(!file.rename(temporary,checkpoint)) stop("Failed to finalize checkpoint.")
    aggregate_results()
  }
}
aggregate_results()
message("Completed. Results saved in ",out)
