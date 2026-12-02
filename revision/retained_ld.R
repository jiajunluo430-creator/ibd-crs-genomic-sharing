# Rscript retained_ld.R PROJECT LOCAL_RESULTS OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
project <- normalizePath(args[1]); local <- normalizePath(args[2]); output <- normalizePath(args[3])
setwd(project)
.libPaths(c("software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(data.table); library(LAVA)})
stopifnot(as.character(packageVersion("LAVA"))=="0.1.5")
setDTthreads(1)
fits <- fread(file.path(local, "full.tsv"))[original5==TRUE]
stopifnot(nrow(fits)==5)
rows <- list()
for (i in seq_len(nrow(fits))) {
    f <- fits[i]; chrom <- f$chr; pair <- strsplit(f$pair_id,"__",fixed=TRUE)[[1]]
    prefix <- sprintf("data/reference/lava_ukb_v1.1/lava-ukb-v1.1_chr%d",chrom)
    input <- LAVA:::get.input.info(file.path(local,"input.tsv"),
           "data/processed/lava/lava_sample_overlap_intercepts.tsv",prefix,pair,file.path(local,paste0("chr",chrom)))
    input$reference <- LAVA:::load.reference(prefix)
    input$sum.stats <- setNames(lapply(seq_along(pair),function(j)
         LAVA:::read.sumstats.file(input$info$filename[j],pair[j])),pair)
    LAVA:::harmonize.snps(input); LAVA:::align(input)
    def <- data.frame(LOC=f$locus,CHR=chrom,START=f$start,STOP=f$stop)
    model <- LAVA::process.locus(def,input)
    ld <- LAVA:::read.ld(input$reference,model$snps,require.freq=TRUE)
    stopifnot(identical(ld$info$SNP,model$snps),ld$mode=="ld",
              model$K==f$K_B,model$n.snps==f$n_snp_B,model$n.snps<3000)
    X <- ld$ld
    # Same call as the package's dense branch. cum.perc uses the maximum of the cumulative sum.
    ev <- eigen(X)$values
    pcs99 <- which(100*cumsum(ev)/max(cumsum(ev))>=99)[1]
    R <- LAVA:::decompose.ld(ld,prune.thresh=99,max.block.size=3000)[,seq_len(model$K),drop=FALSE]
    top <- ev[seq_len(model$K)]
    identity.error <- max(abs(crossprod(R,X %*% R)-diag(model$K)))
    offdiag <- X[upper.tri(X)]
    rows[[i]] <- data.table(pair_id=f$pair_id,chr=chrom,block=f$locus,n_snps=nrow(X),
        default_percent=99,pcs_before_n_cap=pcs99,n_cap=floor(.75*min(model$N)),retained_PCs=model$K,
        full_min_eigen=min(ev),n_full_below_minus_1e_8=sum(ev < -1e-8),
        max_abs_offdiag=max(abs(offdiag)),n_abs_r_above_1_plus_1e_8=sum(abs(offdiag)>1+1e-8),
        symmetry_error=max(abs(X-t(X))),retained_min_eigen=min(top),retained_max_eigen=max(top),
        condition_number=max(top)/min(top),nonfinite_transform=sum(!is.finite(R)),
        nonfinite_projected_effects=sum(!is.finite(model$delta)),max_whitening_error=identity.error,
        reconstructed_rho=model$omega.cor[1,2],reported_rho=f$rho_B)
    stopifnot(abs(model$omega.cor[1,2]-f$rho_B)<1e-5)
}
fwrite(rbindlist(rows),file.path(output,"retained_LD.tsv"),sep="\t")

