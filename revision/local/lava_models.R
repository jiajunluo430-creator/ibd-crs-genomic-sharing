# From project root: Rscript --vanilla scripts/65_r1_lava_sensitivity.R <chr> <scan|original|added|stress|b_stress|pc>
# Uses native LAVA alignment, LD, eigen decomposition and inference from scripts 50/55.
a <- commandArgs(TRUE)
chrom <- as.integer(a[1]); mode <- a[2]
stopifnot(mode %in% c("scan","original","added","stress","b_stress","pc"), chrom %in% 1:22)
.libPaths(c("software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(data.table); library(LAVA)})
stopifnot(as.character(packageVersion("LAVA")) == "0.1.5")
setDTthreads(1)
tmp <- Sys.getenv("HG_LOCAL")
d <- "data/processed/lava"
f <- function(name) file.path(tmp, name)
prefix <- sprintf("data/reference/lava_ukb_v1.1/lava-ukb-v1.1_chr%d",chrom)
ref <- LAVA:::load.reference(prefix)
pair_names <- fread(file.path(d,"lava_core_pairs.tsv"))$pair_id
targs <- fread(f("targets.tsv"))[chr==chrom]
reg <- fread("results/lava/lava_locus_registry_all.tsv")[chr==chrom & bivar_attempted==TRUE]
raw <- as.matrix(read.table(file.path(d,"lava_sample_overlap_intercepts.tsv"),check.names=FALSE))
se <- raw * NA_real_
sources <- fread(file.path(d,"lava_sample_overlap_sources.tsv"))
for (s in split(as.data.frame(sources),seq_len(nrow(sources)))) {
  i <- s$phenotype_1; j <- s$phenotype_2
  se[i,j] <- se[j,i] <- s$ldsc_intercept_se
}
if (mode=="scan") jobs <- reg else if (mode=="b_stress") jobs <- reg[pair_id %in% c("IBD__CRSWNP_META","CD__CRSWNP_META")] else jobs <- switch(mode,
  original=targs[original15==TRUE], added=targs[original15==FALSE],
  stress=targs, pc=targs[locus==1545 & main==TRUE])
stopifnot(nrow(jobs)>0)
out <- list()
capture_fit <- function(expr) {
  msgs <- character()
  record <- function(s) msgs <<- c(msgs, trimws(s))
  ans <- NULL
  printed <- capture.output(ans <- tryCatch(withCallingHandlers(expr,
    warning=function(w) {record(conditionMessage(w)); invokeRestart("muffleWarning")},
    message=function(m) {record(conditionMessage(m)); invokeRestart("muffleMessage")}),
    error=function(e) {record(conditionMessage(e)); NULL}))
  msgs <- c(msgs, printed[grepl("Warning|Error",printed)])
  list(value=ans, msg=paste(unique(gsub("[\r\n\t]+"," ",msgs)),collapse=" | "))
}
value <- function(x, field) if (is.null(x) || is.null(x[[field]])) NA_real_ else x[[field]][1]
model <- function(loc, ph, type, seed, cis=TRUE) {
  set.seed(seed)
  need <- if (type=="D") c(ph,"ASTHMA_META") else ph
  fit <- if (is.null(loc) || !all(need %in% loc$phenos)) list(value=NULL, msg=paste("Unavailable locus phenotypes:",paste(setdiff(need,loc$phenos),collapse=","))) else
    if (type=="D") capture_fit(LAVA::run.pcor(loc,target=ph,phenos="ASTHMA_META")) else capture_fit(LAVA::run.bivar(loc,phenos=ph,CIs=cis))
  z <- fit$value
  data.table(model=type,n_snp=if(is.null(loc)) NA_integer_ else loc$n.snps,
     K=if(is.null(loc)) NA_integer_ else loc$K,
     rho=value(z,if(type=="D") "pcor" else "rho"),
     lo=value(z,if(type=="D") "ci.lower" else "rho.lower"),
     hi=value(z,if(type=="D") "ci.upper" else "rho.upper"),p=value(z,"p"),
     r2_gut_asthma=value(z,"r2.phen1_z"),r2_nose_asthma=value(z,"r2.phen2_z"),warning=fit$msg)
}
clone <- function(env) as.environment(as.list.environment(env,all.names=TRUE))
# This is process.locus lines 155/166. Only sigma off-diagonals change at fixed delta, K, LD.
resample <- function(loc, R) {
  if(is.null(loc)) return(NULL)
  x <- clone(loc); nm <- loc$phenos
  sd <- diag(sqrt(diag(loc$sigma)),nrow=length(nm))
  x$sigma <- sd %*% R[nm,nm,drop=FALSE] %*% sd
  dimnames(x$sigma) <- list(nm,nm)
  x$omega <- (crossprod(loc$delta)/loc$K-x$sigma)*loc$nref.scale
  x$omega.cor <- suppressWarnings(cov2cor(x$omega))
  x
}
diagnose <- function(z, tri) {
  w <- matrix(NA_real_,3,3,dimnames=list(tri,tri))
  if(!is.null(z)) w[z$phenos,z$phenos] <- z$omega
  data.table(omega11=w[1,1],omega22=w[2,2],omega33=w[3,3],omega12=w[1,2],omega13=w[1,3],omega23=w[2,3],
     residual_gut=w[1,1]-w[1,3]^2/w[3,3],residual_nose=w[2,2]-w[2,3]^2/w[3,3],
     residual_cov=w[1,2]-w[1,3]*w[2,3]/w[3,3])
}
for (id in intersect(pair_names, unique(jobs$pair_id))) {
  ph <- strsplit(id,"__",fixed=TRUE)[[1]]
  tri <- c(ph,"ASTHMA_META")
  vars <- if (mode %in% c("scan","pc","b_stress")) ph else tri
  dir_chr <- f(paste0("chr",chrom))
  inp <- LAVA:::get.input.info(f("input.tsv"),file.path(d,"lava_sample_overlap_intercepts.tsv"),prefix,vars,dir_chr)
  inp$reference <- ref
  inp$sum.stats <- setNames(lapply(seq_along(vars),function(k) LAVA:::read.sumstats.file(inp$info$filename[k],vars[k])),vars)
  LAVA:::harmonize.snps(inp); LAVA:::align(inp)
  pos <- ref$snp.info$POS[match(inp$analysis.snps,ref$snp.info$SNP)]
  idx <- jobs[pair_id==id]$locus
  for (block in idx) {
    rr <- reg[pair_id==id & locus==block]; stopifnot(nrow(rr)==1)
    def <- data.frame(LOC=block,CHR=chrom,START=rr$start,STOP=rr$stop)
    sub <- clone(inp); keep <- which(pos>=rr$start & pos<=rr$stop)
    sub$analysis.snps <- inp$analysis.snps[keep]
    sub$sum.stats <- lapply(inp$sum.stats,function(s) s[keep,,drop=FALSE])
    sub$reference <- clone(ref)
    sub$reference$snp.info <- ref$snp.info[match(sub$analysis.snps,ref$snp.info$SNP),,drop=FALSE]
    tt <- targs[pair_id==id & locus==block]
    seed <- if(nrow(tt)) tt$seed else 42100000L+100000L*match(id,pair_names)+block
    add <- function(z) {z[, `:=`(pair_id=id,locus=block,chr=chrom)]; out[[length(out)+1L]] <<- z}
    if (mode=="pc") {
      sub$sample.overlap <- NULL
      for (th in c(95,97,99,99.5)) {
        lf <- capture_fit(LAVA::process.locus(def,sub,prune.thresh=th))
        loc <- lf$value; v <- model(loc,ph,"A",seed); un <- if(!is.null(loc)) LAVA::run.univ(loc) else NULL
        v[, `:=`(pct=th,h2_gut=un$h2.obs[match(ph[1],un$phen)],h2_nose=un$h2.obs[match(ph[2],un$phen)],
                 h2p_gut=un$p[match(ph[1],un$phen)],h2p_nose=un$p[match(ph[2],un$phen)],
                 genetic_cov=if(is.null(loc)) NA_real_ else loc$K*loc$omega[1,2],locus_warning=lf$msg)]
        add(v)
      }
      next
    }
    lf <- capture_fit(LAVA::process.locus(def,sub)); loc <- lf$value
    if(mode=="b_stress") {
      for(step in c(-2,-1,1,2)) {
        M <- raw[ph,ph]; M[1,2] <- M[2,1] <- M[1,2]+step*se[ph[1],ph[2]]
        R <- cov2cor(M); mineig <- min(eigen(R,symmetric=TRUE,only.values=TRUE)$values)
        z <- if(isSymmetric(R) && mineig>0) resample(loc,R) else NULL
        v <- model(z,ph,"B",seed,cis=TRUE)
        if(is.null(z)) v[,warning:="Sampling matrix or locus unavailable"]
        v[, `:=`(step=step,I12=M[1,2],R12=R[1,2],min_eigen=mineig)]
        add(v)
      }
      next
    }
    if(mode=="scan") {
      v <- model(loc,ph,"B",seed); un <- if(!is.null(loc)) LAVA::run.univ(loc) else NULL
      eye <- diag(2); dimnames(eye) <- list(ph,ph)
      zero <- resample(loc,eye)
      old <- if(!is.null(zero) && all(ph %in% zero$phenos)) capture_fit(LAVA::run.bivar(zero,phenos=ph,CIs=FALSE,p.values=FALSE))$value else NULL
      v[, `:=`(rho_zero_check=value(old,"rho"),p_univ1=un$p[match(ph[1],un$phen)],p_univ2=un$p[match(ph[2],un$phen)],locus_warning=lf$msg)]
      add(v); next
    }
    raw3 <- raw[tri,tri]; base <- cov2cor(raw3)
    stopifnot(isTRUE(all.equal(base,sub$sample.overlap,tolerance=1e-13)))
    addtri <- function(R,edge,step,M) {
      mineig <- min(eigen(R,symmetric=TRUE,only.values=TRUE)$values)
      valid <- is.finite(mineig) && mineig>0 && all(is.finite(R)) && isSymmetric(R)
      z <- if(!valid) NULL else if(edge=="base") loc else resample(loc,R)
      for (type in c("C","D")) {
        v <- model(z,ph,type,seed+if(type=="D")500000L else 250000L)
        if(!valid) v[,warning:="Sampling matrix invalid; not fitted"]
        v[, `:=`(edge=edge,step=step,min_eigen=mineig,valid=valid,R12=R[1,2],R13=R[1,3],R23=R[2,3],
                 I11=M[1,1],I22=M[2,2],I33=M[3,3],I12=M[1,2],I13=M[1,3],I23=M[2,3],locus_warning=lf$msg)]
        add(cbind(v,diagnose(z,tri)))
      }
    }
    if(mode!="stress") addtri(base,"base",0,raw3) else {
      # A native reconstruction validates the fixed-PC algebra for each triad/block.
      if(!is.null(loc)) stopifnot(isTRUE(all.equal(loc$omega,resample(loc,base)$omega,tolerance=1e-12)))
      edges <- list(gut_nose=c(1,2),gut_asthma=c(1,3),nose_asthma=c(2,3))
      for(e in names(edges)) for(step in c(-2,-1,1,2)) {
        ij <- edges[[e]]; i <- ij[1]; j <- ij[2]; M <- raw3
        M[i,j] <- M[j,i] <- raw3[i,j]+step*se[tri[i],tri[j]]
        R <- cov2cor(M)
        if(e=="gut_nose" && step==-2 && !is.null(loc)) {
          sub$sample.overlap <- R
          direct <- capture_fit(LAVA::process.locus(def,sub))$value
          stopifnot(identical(loc$snps,direct$snps),identical(loc$K,direct$K),
                    isTRUE(all.equal(direct$omega,resample(loc,R)$omega,tolerance=1e-12)))
          sub$sample.overlap <- base
        }
        addtri(R,e,step,M)
      }
    }
  }
}
res <- rbindlist(out,fill=TRUE)
dest <- f(sprintf("%s_%02d.tsv",mode,chrom))
fwrite(res,paste0(dest,".part"),sep="\t",na="NA",quote=FALSE)
stopifnot(file.rename(paste0(dest,".part"),dest))
cat("Completed",mode,chrom,nrow(res),"rows\n")
