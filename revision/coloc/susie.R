args = commandArgs(trailingOnly = TRUE)
k = args[1]
t = Sys.getenv("HG_DENSE")
.libPaths(c("R/library", "software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(susieR))
d = read.delim(file.path(t,paste0(k,"_LDsnps.tsv")))
ss = read.delim(file.path(t,"summary.tsv"))
r = ss[ss$id==k,]
fits = list()
diags = list()
signals = list()
for (tr in c("gut","nose")) {
  n = nrow(d)
  R = matrix(readBin(file.path(t,paste0(k,"_",tr,".bin")), "double", n=n*n, endian="little"),n,n)
  dimnames(R)=list(d$snp,d$snp)
  # Factor the unaltered signed LD matrix. A separate machine-specific cache is unnecessary.
  attr(R,"eigen")=eigen(R,symmetric=TRUE)
  z = if(tr=="gut") d$beta1/d$se1 else d$beta2aligned/d$se2
  names(z)=d$snp
  ne = if(tr=="nose") 37902.67 else if(k=="S06") 58331.23 else 34004.86
  s = estimate_s_rss(z,R,n=ne)
  dist = kriging_rss(z,R,n=ne,s=s)$conditional_dist
  flag = dist$logLR>2 & abs(dist$z)>2
  idx = which(d$snp==r$lead)
  keep95 = d$set95=="True"
  localwarn=character()
  fit=tryCatch(withCallingHandlers(susie_rss(z=z,R=R,n=round(ne),L=5,max_iter=100,coverage=.95,min_abs_corr=.5,
       estimate_residual_variance=FALSE,verbose=FALSE),
       warning=function(w){localwarn<<-c(localwarn,conditionMessage(w));invokeRestart("muffleWarning")}),
       error=function(e){localwarn<<-c(localwarn,conditionMessage(e));NULL})
  if(!is.null(fit)) fit=coloc::annotate_susie(fit,d$snp,R)
  fits[[tr]]=fit
  sets=if(is.null(fit)) list() else fit$sets$cs
  for(nm in names(sets)) {
    ii=as.integer(sets[[nm]]); best=ii[which.max(fit$alpha[as.integer(sub("L","",nm)),ii])]
    signals[[length(signals)+1]]=data.frame(id=k,trait=tr,component=nm,n_cs=length(ii),lead=d$snp[best],n_flag=sum(flag[ii]),
       max_abs_zres=max(abs(dist$z_std_diff[ii])),members=paste(d$snp[ii],collapse=","))
  }
  diags[[tr]]=data.frame(id=k,trait=tr,n=n,n_eff=ne,s=s,flags=sum(flag),high_weight_flags=sum(flag&keep95),
     max_abs_zres=max(abs(dist$z_std_diff)),lead_z=z[idx],lead_expected=dist$condmean[idx],lead_res=dist$z_std_diff[idx],
     lead_flag=flag[idx],h4_flag_mass=sum(d$weight[flag]),converged=if(is.null(fit)) NA else fit$converged,
     iter=if(is.null(fit)) NA else fit$niter,n_cs=if(is.null(fit)) NA else length(sets),
     warnings=if(length(localwarn)) paste(unique(localwarn),collapse=" | ") else "none")
  write.table(data.frame(snp=d$snp[flag],z=dist$z[flag],expected=dist$condmean[flag],logLR=dist$logLR[flag]),
     file.path(t,paste0(k,"_",tr,"_flags.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
write.table(do.call(rbind,diags),file.path(t,paste0(k,"_diagnostics.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
if(length(signals)) write.table(do.call(rbind,signals),file.path(t,paste0(k,"_signals.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
status="no usable credible set in at least one converged trait model"
if(length(fits)==2 && all(sapply(fits,function(x)isTRUE(x$converged)&&length(x$sets$cs)>0))) {
  tryCatch({
    cc=coloc::coloc.susie(fits$gut,fits$nose,p1=1e-4,p2=1e-4,p12=1e-5,trim_by_posterior=FALSE)
    pp=as.data.frame(cc$summary);pp$id=k
    stopifnot(nrow(pp)==length(fits$gut$sets$cs)*length(fits$nose$sets$cs))
    write.table(pp,file.path(t,paste0(k,"_pairs.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
    status=paste("all component pairs",nrow(pp))
  },error=function(e){status<<-conditionMessage(e)})
}
writeLines(status,file.path(t,paste0(k,"_status.txt")))
