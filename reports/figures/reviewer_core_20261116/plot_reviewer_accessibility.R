#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)<=1L)
out<-if(length(args))args[[1]] else 'results/reviewer_revision_20261108'
dir.create(file.path(out,'plots'),recursive=TRUE,showWarnings=FALSE)
d<-fread(file.path(out,'tables/accessibility_by_gene_set_and_animal.tsv'))
d[,category:=factor(category,levels=c('Upregulated','Downregulated','Non-DEG'))]
d[,region_label:=ifelse(region=='PC','pPC','BLA')]
names<-c(FosPositive_PR_vs_UR='PR versus UR within Fos-positive VGLUT1 neurons',FosNegative_PR_vs_UR='PR versus UR within Fos-negative VGLUT1 neurons',PR_FosPositive_vs_FosNegative='Fos-positive versus Fos-negative VGLUT1 neurons within PR')
colors<-c(reference='#667c91',target='#bf4c3b')
relative<-merge(d,d[category=='Non-DEG',.(region,contrast,scope,key,non_DEG_CPM=mean_peak_CPM)],by=c('region','contrast','scope','key'))
stopifnot(nrow(relative)==nrow(d),all(relative$non_DEG_CPM>0))
relative[,relative_log2:=log2(mean_peak_CPM/non_DEG_CPM)]
fwrite(relative,file.path(out,'tables/accessibility_relative_to_nonDEG.tsv'),sep='\t')
summary<-relative[,.(mean_relative_log2=mean(relative_log2),n_animals=.N,n_genes=unique(n_genes)),by=.(region,contrast,scope,category,group)]
delta<-dcast(summary,region+contrast+scope+category+n_genes~group,value.var='mean_relative_log2')
delta[,target_minus_reference:=target-reference]
fwrite(delta,file.path(out,'tables/accessibility_relative_change_summary.tsv'),sep='\t')
for(nm in unique(d$contrast)) {
 sample_points<-nm=='PR_FosPositive_vs_FosNegative'
 labels<-if(nm=='PR_FosPositive_vs_FosNegative')c(reference='Fos-negative',target='Fos-positive') else c(reference='UR',target='PR')
 for(kind in c('average','relative_to_nonDEG')) {
  x<-if(kind=='average')d[contrast==nm] else relative[contrast==nm]
  x[,value:=if(kind=='average')mean_peak_CPM else relative_log2]
  if(kind!='average') {
   x<-x[category!='Non-DEG']
   x[,category:=factor(category,levels=c('Upregulated','Downregulated'))]
  }
  if(sample_points) {
   stopifnot(all(is.finite(x$value)),all(x[, .N,by=.(region,scope,category,group)]$N==3L),
    !anyDuplicated(x,by=c('region','scope','category','group','library_id')))
   # Spread points separately within each group; horizontal position does not encode pairing.
   x[,plot_x:=as.numeric(category)+ifelse(group=='reference',-.18,.18)+
    (frank(value,ties.method='first')-2)*.055,by=.(region,scope,category,group)]
  }
  # Keep empty-region panels visible without treating an absent DEG set as zero accessibility.
  skeleton<-CJ(region_label=c('BLA','pPC'),scope=c('promoter','all_linked_peaks'))
  skeleton[,category:=factor('Upregulated',levels=levels(x$category))];skeleton[,value:=NA_real_]
  skeleton[,plot_x:=1]
  p<-if(sample_points)ggplot(x,aes(plot_x,value,color=group)) else ggplot(x,aes(category,value,color=group))
  p<-p+geom_blank(data=skeleton,if(sample_points)aes(plot_x,value) else aes(category,value),inherit.aes=FALSE)+
   (if(sample_points)list(
    geom_point(shape=15,size=2.3),
    geom_text(data=x[group=='target' & n_cells==1],aes(label=paste0(library_id,'*')),
     color='grey25',hjust=-.15,vjust=1.2,size=2.8,show.legend=FALSE)) else
    list(geom_point(position=position_dodge(.45),size=2),stat_summary(fun=mean,geom='point',position=position_dodge(.45),shape=18,size=4)))+
   facet_grid(scope~region_label,scales='free_y',labeller=labeller(scope=c(promoter='Promoter peaks',all_linked_peaks='All assigned peaks')))+
   (if(sample_points)scale_x_continuous(breaks=seq_along(levels(x$category)),labels=levels(x$category),limits=c(.5,nlevels(x$category)+.5)) else scale_x_discrete(drop=FALSE))+
   scale_color_manual(values=colors,labels=labels,limits=c('reference','target'))+theme_bw(base_size=11)+theme(axis.text.x=element_text(angle=15,hjust=1))+
   labs(title=names[[nm]],subtitle=if(kind=='average')'Animal-level averages; matching pseudobulk RNA gene sets' else 'Each DEG class relative to non-DEGs within the same Fos-group sample',
    x=NULL,y=if(kind=='average')'Mean normalized CPM per peak, then per gene' else 'Accessibility relative to non-DEGs\n(log2 ratio)',color=NULL,
    caption=paste0(if(sample_points)'Squares: animal-level pseudobulks; n = 3 animals per region, each contributing both Fos groups.\n* 02BLA: 1 Fos-positive nucleus. Fos-positive and Fos-negative nuclei are distinct cells.\n' else
     'Dots: animal pseudobulks; diamonds: group means.\n','Empty DEG categories: no DEGs. ',
     if(kind=='average')'Non-DEG: FDR >= 0.05; this does not establish equivalence.' else 'Zero: equal mean accessibility to non-DEGs in that sample.'))
  if(kind!='average')p<-p+geom_hline(yintercept=0,linetype=2,color='grey55')
  if(nrow(x)==0)p<-p+annotate('text',x=1.5,y=0,label='No significant DEGs',color='grey40')
  if(sample_points) {
   built<-ggplot_build(p)
   stopifnot(nrow(built$data[[2]])==nrow(x),isTRUE(all.equal(sort(built$data[[2]]$y),sort(x$value))),
    !any(vapply(p$layers,function(layer)inherits(layer$geom,'GeomPath')||inherits(layer$geom,'GeomSegment'),logical(1))))
  }
  name<-paste0(nm,if(kind=='average')'_accessibility' else '_relative_accessibility')
  ggsave(file.path(out,'plots',paste0(name,'.pdf')),p,width=10.5,height=7)
  ggsave(file.path(out,'plots',paste0(name,'.png')),p,width=10.5,height=7,dpi=180)
 }
}
print(delta[scope=='promoter'])
