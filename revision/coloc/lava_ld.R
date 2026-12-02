.libPaths(c("software/Rlib",.libPaths()))
suppressPackageStartupMessages({library(LAVA);library(data.table)})
t <- Sys.getenv("HG_DENSE"); d <- fread(file.path(t,"dense_variants.tsv")); s <- fread(file.path(t,"summary.tsv"))
ids <- unique(c("S04","S06","S10","S13","S15","S17","S18","S07","S08","S09","S11"))
rows <- list()
for (cc in unique(s[id %in% ids]$chrom)){
 ref <- LAVA:::load.reference(paste0("data/reference/lava_ukb_v1.1/lava-ukb-v1.1_chr",cc))
 for (k in s[chrom==cc & id %in% ids]$id){
  v <- d[id==k];b <- as.data.table(ref$snp.info)[SNP %in% v$snp]; x <- v[match(b$SNP,snp)]
  co <- c(A="T",G="C",C="G",T="A")
  align <- ((b$A1==x$ea1 & b$A2==x$oa1)|(b$A2==x$ea1 & b$A1==x$oa1)|
             (co[b$A1]==x$ea1 & co[b$A2]==x$oa1)|(co[b$A2]==x$ea1 & co[b$A1]==x$oa1))
  b <- b[b$POS==x$bp371 & align];z <- LAVA:::read.ld(ref,b$SNP)
  R <- z$ld;stopifnot(identical(rownames(R),b$SNP),identical(colnames(R),b$SNP))
  pick <- sort(unique(as.integer(seq(1,nrow(R),length.out=11))))
  direct <- LAVA:::load_ld(ref$prefix,cc,length(ref$chromosome.snps[[cc]]),as.integer(match(b$SNP[pick],ref$chromosome.snps[[cc]])-1))
  inds <- upper.tri(R)
  rows[[length(rows)+1L]] <- data.table(id=k,n_dense=nrow(v),n_ld=nrow(R),lead_match=s[id==k]$lead %in% b$SNP,
   eig_min=min(eigen(R,symmetric=TRUE,only.values=TRUE)$values),r_abs_max=max(abs(R[inds])),
   n_above_one=sum(abs(R[inds])>1+1e-8),diag_error=max(abs(diag(R)-1)),sym_error=max(abs(R-t(R))),
   native_index_error=max(abs(R[pick,pick]-direct)),first=b$SNP[1],last=tail(b$SNP,1))
 }
}
fwrite(rbindlist(rows),file.path(t,"lava_ld.tsv"),sep="\t")
