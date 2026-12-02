.libPaths(c("software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(LAVA);library(data.table)})
t <- Sys.getenv("HG_DENSE"); prev <- Sys.getenv("HG_LOCAL")
locs <- read.loci("software/LAVA/support_data/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
target <- fread(file.path(prev,"targets.tsv"))[locus==1545]
prim <- fread("results/lava/lava_fdr_significant_results.tsv")[locus==1545]
pc <- fread(file.path(prev,"pc_10.tsv"))[pct==99]
ans <- list()
for (i in seq_len(nrow(target))) {
    id <- target$pair_id[i]; ph <- strsplit(id,"__",fixed=TRUE)[[1]]
    inp <- process.input(file.path(prev,"input.tsv"),NULL,"data/reference/lava_ukb_v1.1/lava-ukb-v1.1_chr10",ph,file.path(prev,"chr10"))
    x <- process.locus(locs[locs$LOC==1545,],inp)
    seeds <- c(target$seed[i],target$seed[i],target$seed[i]+1L)
    for (j in seq_along(seeds)) {
        set.seed(seeds[j]); y <- run.bivar(x,phenos=ph,adap.thresh=c(1e-4,1e-6),p.values=TRUE,CIs=TRUE)
        ans[[length(ans)+1L]] <- data.table(pair=id,run=j,seed=seeds[j],SNP=x$n.snps,PC=x$K,rho=y$rho,lo=y$rho.lower,hi=y$rho.upper,p=y$p,original_p=prim[pair_id==id]$p,round2_p=pc[pair_id==id]$p)
    }
}
ans <- rbindlist(ans)
stopifnot(all(ans[run==1]$p==ans[run==2]$p),all(ans[run==1]$p==ans[run==1]$round2_p),all(ans[run==3]$p!=ans[run==1]$p))
fwrite(ans,file.path(t,"seed.tsv"),sep="\t")
