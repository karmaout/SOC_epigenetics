#!/usr/bin/env Rscript
root<-'results/trajectory_20261110'
.libPaths(c(file.path(root,'software/R_library'),.libPaths()))
suppressPackageStartupMessages({library(slingshot);library(data.table);library(ggplot2)})
region<-commandArgs(TRUE)[[1]];stopifnot(region %in% c('BLA','PC'))
x<-readRDS(file.path(root,'inputs',paste0(region,'_trajectory_input.rds')))
md<-as.data.table(x$metadata);stopifnot(identical(md$cell,rownames(x$pca)))
set.seed(20261110)
warnings_seen<-character()
fit_curve<-function(rows,dims,roots=NULL) {
  withCallingHandlers(slingshot(x$pca[rows,seq_len(dims),drop=FALSE],clusterLabels=md$cluster[rows],
    start.clus=roots,omega=TRUE,approx_points=150,maxit=20),warning=function(w){
      warnings_seen<<-c(warnings_seen,conditionMessage(w));invokeRestart('muffleWarning')})
}
extract<-function(fit) {
  pt<-slingPseudotime(fit);w<-slingCurveWeights(fit)
  stopifnot(identical(dim(pt),dim(w)),ncol(pt)>=1)
  w[!is.finite(pt)]<-0;stopifnot(all(is.finite(w)),all(w>=0))
  lineages<-slingLineages(fit)
  key<-vapply(lineages,function(l)paste(l[1],tail(l,1),sep='__'),character(1))
  stopifnot(!anyDuplicated(key))
  scaled<-pt
  for(j in seq_len(ncol(pt))) {
    limits<-range(pt[,j],na.rm=TRUE);stopifnot(diff(limits)>0)
    scaled[,j]<-(pt[,j]-limits[1])/diff(limits)
  }
  list(pt=pt,scaled=scaled,weights=w,lineages=lineages,key=key)
}
message(region,' primary Slingshot fit')
fit<-fit_curve(seq_len(nrow(md)),20)
saveRDS(fit,file.path(root,'models',paste0(region,'_primary_slingshot.rds')))
primary<-extract(fit);stopifnot(identical(rownames(primary$pt),md$cell))
roots<-unique(vapply(primary$lineages,`[`,character(1),1))
lineage_info<-rbindlist(lapply(seq_along(primary$lineages),function(j)data.table(region=region,
  lineage=colnames(primary$pt)[j],lineage_key=primary$key[j],cluster_path=paste(primary$lineages[[j]],collapse=' > '),
  n_cells_nonmissing=sum(is.finite(primary$pt[,j])),n_cells_weight_ge_05=sum(primary$weights[,j]>=.5),
  total_weight=sum(primary$weights[,j]))))
fwrite(lineage_info,file.path(root,'qc',paste0(region,'_lineages.tsv')),sep='\t')
message(region,' primary lineages: ',ncol(primary$pt))

set.seed(20261110)
per_animal<-min(150,min(table(md$library_id)))
balanced<-unlist(lapply(split(seq_len(nrow(md)),md$library_id),function(i)sample(i,per_animal)),use.names=FALSE)
balanced<-balanced[md$cluster[balanced] %in% names(which(table(md$cluster[balanced])>=5))]
specs<-list(PC10=list(rows=seq_len(nrow(md)),dims=10),PC30=list(rows=seq_len(nrow(md)),dims=30),balanced=list(rows=balanced,dims=20))
stability<-list()
for(tag in names(specs)) {
  z<-specs[[tag]];message(region,' sensitivity ',tag)
  sf<-tryCatch(fit_curve(z$rows,z$dims,intersect(roots,unique(md$cluster[z$rows]))),error=function(e)e)
  if(inherits(sf,'error')) {
    stability[[tag]]<-data.table(region=region,lineage=lineage_info$lineage,sensitivity=tag,
       lineage_key=primary$key,matched=FALSE,n_shared=0L,rho=NA_real_,error=conditionMessage(sf))
    next
  }
  saveRDS(sf,file.path(root,'models',paste0(region,'_',tag,'_slingshot.rds')))
  other<-extract(sf)
  stability[[tag]]<-rbindlist(lapply(seq_along(primary$key),function(j){
    k<-match(primary$key[j],other$key);rho<-NA_real_;n<-0L
    if(!is.na(k)) {
      ii<-match(rownames(other$pt),rownames(primary$pt))
      use<-is.finite(primary$pt[ii,j]) & is.finite(other$pt[,k]) & primary$weights[ii,j]>=.5 & other$weights[,k]>=.5
      n<-sum(use)
      if(n>=100)rho<-cor(primary$pt[ii[use],j],other$pt[use,k],method='spearman')
    }
    data.table(region=region,lineage=lineage_info$lineage[j],sensitivity=tag,lineage_key=primary$key[j],
      matched=!is.na(k),n_shared=n,rho=rho,error=NA_character_)
  }))
}
stability<-rbindlist(stability);fwrite(stability,file.path(root,'qc',paste0(region,'_trajectory_stability.tsv')),sep='\t')

prob<-primary$weights/ifelse(rowSums(primary$weights)>0,rowSums(primary$weights),1)
stopifnot(all(abs(rowSums(prob)[rowSums(primary$weights)>0]-1)<1e-8))
samples<-unique(md[,.(region,library_id,animal_id,behavior_group)])
summaries<-list();cells<-list()
for(j in seq_len(ncol(primary$pt))) {
  d<-copy(md);d[,`:=`(lineage=colnames(primary$pt)[j],pseudotime=primary$pt[,j],pseudotime_scaled=primary$scaled[,j],curve_weight=primary$weights[,j],membership=prob[,j])]
  cells[[j]]<-d[,.(region,cell,library_id,animal_id,behavior_group,cluster,Fos_positive,IEG_panel,lineage,pseudotime,pseudotime_scaled,curve_weight,membership)]
  summaries[[j]]<-d[,{
    use<-curve_weight>=.5 & is.finite(pseudotime_scaled)
    list(n_cells=.N,n_curve_cells=sum(use),effective_curve_cells=if(sum(use)>0)sum(curve_weight[use])^2/sum(curve_weight[use]^2) else 0,
      mean_pseudotime=if(sum(use)>0)weighted.mean(pseudotime_scaled[use],curve_weight[use]) else NA_real_,
      median_pseudotime=if(sum(use)>0)median(pseudotime_scaled[use]) else NA_real_,
      membership_fraction=mean(membership),mean_log_RNA=mean(log1p(nCount_RNA)),mean_percent_mt=mean(percent.mt))
  },by=.(region,lineage,library_id,animal_id,behavior_group)]
}
fwrite(rbindlist(cells),file.path(root,'tables',paste0(region,'_cell_pseudotimes.tsv')),sep='\t')
fwrite(rbindlist(summaries),file.path(root,'tables',paste0(region,'_animal_trajectory_summaries.tsv')),sep='\t')
saveRDS(primary,file.path(root,'models',paste0(region,'_primary_values.rds')))
writeLines(unique(warnings_seen),file.path(root,'logs',paste0(region,'_slingshot_warnings.txt')))
writeLines(capture.output(sessionInfo()),file.path(root,'logs',paste0(region,'_trajectory_sessionInfo.txt')))

plotdata<-data.table(md,UMAP1=x$umap[,1],UMAP2=x$umap[,2],PC1=x$pca[,1],PC2=x$pca[,2])
colors<-c(U_A='#8299aa',P_A='#c98b53',U_R='#426b8a',P_R='#ad4438')
theme_set(theme_bw(base_size=11))
p<-ggplot(plotdata,aes(UMAP1,UMAP2,color=cluster))+geom_point(size=.45,alpha=.65)+
  labs(title=paste(ifelse(region=='PC','pPC',region),'RNA clusters'),subtitle='PCA and clustering exclude the held-out activity genes',color='RNA cluster')
ggsave(file.path(root,'plots',paste0(region,'_RNA_clusters.png')),p,width=7,height=5,dpi=170)
p<-ggplot(plotdata,aes(UMAP1,UMAP2,color=behavior_group))+geom_point(size=.5,alpha=.65)+facet_wrap(~behavior_group,nrow=2)+
  scale_color_manual(values=colors)+labs(title=paste(ifelse(region=='PC','pPC',region),'condition distribution'),subtitle='Coordinates learned without condition labels',color=NULL)
ggsave(file.path(root,'plots',paste0(region,'_RNA_conditions.png')),p,width=7,height=5.5,dpi=170)
curve_data<-rbindlist(lapply(seq_along(slingCurves(fit)),function(j){
  c<-slingCurves(fit)[[j]];data.table(PC1=c$s[c$ord,1],PC2=c$s[c$ord,2],lineage=names(slingCurves(fit))[j])
}))
p<-ggplot(plotdata,aes(PC1,PC2))+geom_point(color='grey75',size=.35,alpha=.5)+geom_path(data=curve_data,aes(color=lineage),linewidth=.9)+
  labs(title=paste(ifelse(region=='PC','pPC',region),'Slingshot trajectories'),subtitle='20-dimensional RNA fit shown in PC1/PC2; root is not a biological starting time',color=NULL)
ggsave(file.path(root,'plots',paste0(region,'_PCA_curves.png')),p,width=7,height=5,dpi=170)
ptplot<-rbindlist(cells)[curve_weight>=.5 & is.finite(pseudotime_scaled)]
ii<-match(ptplot$cell,plotdata$cell);ptplot[,`:=`(UMAP1=plotdata$UMAP1[ii],UMAP2=plotdata$UMAP2[ii])]
p<-ggplot(ptplot,aes(UMAP1,UMAP2,color=pseudotime_scaled))+geom_point(size=.4,alpha=.65)+facet_wrap(~lineage,ncol=3)+
  scale_color_viridis_c(limits=c(0,1))+labs(title=paste(ifelse(region=='PC','pPC',region),'inferred pseudotime'),subtitle='Cells with curve weight >= 0.5; values scaled separately within each lineage',color='Pseudotime')
ggsave(file.path(root,'plots',paste0(region,'_pseudotime_UMAP.png')),p,width=10,height=max(4,ceiling(ncol(primary$pt)/3)*3.2),dpi=170)
cat(region,'DONE',ncol(primary$pt),'lineages; balanced fit',length(balanced),'cells\n')
