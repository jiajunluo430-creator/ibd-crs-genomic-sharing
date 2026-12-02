.libPaths(c("R/library","software/Rlib",.libPaths()))
suppressPackageStartupMessages({library(coloc);library(data.table)})
t <- Sys.getenv("HG_DENSE"); v <- fread(file.path(t,"dense_variants.tsv")); grid <- fread(file.path(t,"grid.tsv"))
ws <- fread(file.path(t,"summary.tsv"));n <- fread("data/processed/lava/lava_input_info.tsv")
stopifnot(as.character(packageVersion("coloc"))=="5.2.3")
rows <- list()
for (i in seq_len(nrow(ws))) {
 idd <- ws$id[i]; x <- v[id==idd]; if(nrow(x)<50) next
 ph <- strsplit(ws$pair_id[i],"__",fixed=TRUE)[[1]]
 mk <- function(b,se,phen) {
  m <- n[phenotype==phen]; list(beta=b,varbeta=se^2,type="cc",s=m$cases/(m$cases+m$controls),N=m$cases+m$controls,snp=x$snp)
 }
 d1 <- mk(x$beta1,x$se1,ph[1]); d2 <- mk(x$beta2aligned,x$se2,ph[2])
 fit <- coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=1e-5)
 main <- grid[id==idd & W==.04 & p12==1e-5]
 cols <- paste0("PP",0:4);p0 <- as.numeric(fit$summary[paste0("PP.H",0:4,".abf")])
 dw <- max(abs(fit$results$SNP.PP.H4-x$weight[match(fit$results$snp,x$snp)]))
 stopifnot(max(abs(p0-unlist(main[,..cols])))<1e-6,dw<1e-6)
 # coloc 5.2.3 fixes the binary log-OR sd at .2. Reuse its H0-H4 combiner with original W for other grid cells.
 bf <- function(b,se,w) .5*(log(se^2/(se^2+w))+(b/se)^2*w/(se^2+w))
 for (k in which(grid$id==idd)) {
   g <- grid[k]; post <- coloc:::combine.abf(bf(d1$beta,x$se1,g$W),bf(d2$beta,x$se2,g$W),g$p1,g$p2,g$p12,quiet=TRUE)
   diff <- max(abs(as.numeric(post)-unlist(g[,..cols])))
   stopifnot(is.finite(diff),diff<1e-6)
   rows[[length(rows)+1L]] <- data.table(id=idd,W=g$W,p12=g$p12,delta_grid=diff,delta_abf=max(abs(p0-unlist(main[,..cols]))),delta_weights=dw)
 }
}
fwrite(rbindlist(rows),file.path(t,"R_ABF.tsv"),sep="\t")
