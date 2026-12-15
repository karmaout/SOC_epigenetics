#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(edgeR);library(data.table);library(ggplot2)})
out<-'results/reviewer_revision_20261108';summ<-list();access<-list();norms<-list()
for(r in c('BLA','PC')) {
 pb<-readRDS(file.path(out,'inputs',paste0(r,'_retrieval_pseudobulk.rds')));models<-readRDS(file.path(out,'inputs',paste0(r,'_model_results.rds')))
 for(nm in sub('_ATAC$','',grep('_ATAC$',names(models),value=TRUE))) {
  f<-models[[paste0(nm,'_ATAC')]];rf<-models[[paste0(nm,'_RNA')]];info<-f$samples
  counts<-pb$ATAC[,info$key,drop=FALSE]
  y<-calcNormFactors(DGEList(counts[f$tested,,drop=FALSE]),method='TMMwsp')
  y<-estimateDisp(y,f$design,robust=TRUE);fit<-glmQLFit(y,f$design,robust=TRUE)
  tt<-topTags(glmQLFTest(fit,coef=ncol(f$design)),n=Inf,sort.by='none')$table;tt$id<-rownames(tt)
  fwrite(tt,file.path(out,'tables',paste0(r,'_',nm,'_TMMwsp_ATAC.tsv')),sep='\t')
  summ[[paste(r,nm)]]<-data.frame(region=r,contrast=nm,n_tested=nrow(tt),n_up=sum(tt$FDR<.05&tt$logFC>=.5),n_down=sum(tt$FDR<.05&tt$logFC<= -.5))
  norms[[paste(r,nm)]]<-data.frame(region=r,contrast=nm,info,TMM_factor=f$norm$norm.factors,TMMwsp_factor=y$samples$norm.factors)
  matrices<-list(TMM=f$cpm,TMMwsp=t(t(counts)/(y$samples$lib.size*y$samples$norm.factors))*1e6,depth_CPM=t(t(counts)/colSums(counts))*1e6)
  for(method in names(matrices))for(scope in c('promoter','all_linked_peaks')) {
   a<-pb$annotation;keep<-!is.na(a$gene)&rowSums(counts)>0 & if(scope=='promoter')a$promoter else TRUE
   npeak<-table(a$gene[keep]);g<-rowsum(matrices[[method]][keep,,drop=FALSE],a$gene[keep],reorder=TRUE)/as.numeric(npeak[sort(names(npeak))])
   for(cat in c('Upregulated','Downregulated','Non-DEG')) {
    genes<-intersect(rf$table$id[rf$table$category==cat],rownames(g));if(!length(genes))next
    access[[paste(r,nm,method,scope,cat)]]<-data.frame(region=r,contrast=nm,method,scope,category=cat,info,n_genes=length(genes),mean_accessibility=colMeans(g[genes,,drop=FALSE]))
   }
  }
 }
}
summ<-rbindlist(summ);fwrite(summ,file.path(out,'ATAC_normalization_sensitivity_summary.tsv'),sep='\t')
fwrite(rbindlist(norms),file.path(out,'qc/ATAC_normalization_comparison.tsv'),sep='\t')
d<-rbindlist(access);fwrite(d,file.path(out,'tables/accessibility_normalization_sensitivity.tsv'),sep='\t')
for(nm in unique(d$contrast)) {
 dd<-d[contrast==nm & scope=='promoter'];dd$category<-factor(dd$category,levels=c('Upregulated','Downregulated','Non-DEG'))
 labels<-if(nm=='PR_FosPositive_vs_FosNegative')c(reference='Fos-negative',target='Fos-positive') else c(reference='UR',target='PR')
 p<-ggplot(dd,aes(category,mean_accessibility,color=group))+geom_point(position=position_dodge(.5),size=2)+stat_summary(fun=mean,geom='point',position=position_dodge(.5),shape=18,size=4)+facet_grid(method~region,scales='free_y')+scale_x_discrete(drop=FALSE)+scale_color_manual(values=c(reference='#667c91',target='#bf4c3b'),labels=labels)+theme_bw(base_size=11)+theme(axis.text.x=element_text(angle=15,hjust=1))+labs(title=gsub('_',' ',nm),subtitle='Promoter-linked peaks: comparison of normalization methods',x=NULL,y='Mean accessibility (CPM per peak, then per gene)',color=NULL,caption='Dots: animal pseudobulks; diamonds: group means. Empty categories: no DEGs. Relative accessibility, not absolute openness.')
 ggsave(file.path(out,'plots',paste0(nm,'_normalization_comparison.pdf')),p,width=10,height=9)
 ggsave(file.path(out,'plots',paste0(nm,'_normalization_comparison.png')),p,width=10,height=9,dpi=180)
}
print(summ)
