#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root<-'results/all_peaks_motifs_20261108'
dir.create(file.path(root,'plots'),showWarnings=FALSE)
dir.create(file.path(root,'tables'),showWarnings=FALSE)
vertebrate_headers<-readLines('/private/tmp/soc_homer_20261108/data/knownTFs/vertebrates/known.motifs')
vertebrate_names<-vapply(strsplit(vertebrate_headers[startsWith(vertebrate_headers,'>')],'\t'),`[`,character(1),2)
stopifnot(length(unique(vertebrate_names))==471)
logBH<-function(logp) {
  ord<-order(logp);adjusted<-pmin(0,rev(cummin(rev(logp[ord]+log(length(logp))-log(seq_along(logp))))))
  result<-numeric(length(logp));result[ord]<-adjusted;result
}
# Check the stable log-space calculation against R's standard BH implementation.
check<-c(.001,.012,.014,.05,.2,.9,.012)
stopifnot(max(abs(exp(logBH(log(check)))-p.adjust(check,'BH')))<1e-12)
all<-list();qc<-list()
for(region in c('BLA','PC')) {
  dest<-file.path(root,'homer',region)
  stopifnot(file.exists(file.path(dest,'SUCCESS')))
  d<-fread(file.path(dest,'knownResults.txt'),strip.white=FALSE)
  setnames(d,names(d),c('motif','consensus','p_HOMER_rounded','log_p','q_HOMER_reported','target_hits','target_percent','background_hits_weighted','background_percent'))
  stopifnot(nrow(d)==1049)
  d[,`:=`(region=region,HOMER_rank=seq_len(.N),motif_label=sub('\\(.*','',motif),vertebrate_database_member=motif %in% vertebrate_names)]
  d[,`:=`(target_percent=as.numeric(sub('%','',target_percent)),background_percent=as.numeric(sub('%','',background_percent)))]
  d[,log_q_BH_approx:=logBH(log_p)]
  d[,`:=`(q_BH_approx=exp(log_q_BH_approx),minus_log10_q_BH_approx=-log_q_BH_approx/log(10))]
  d[,canonical_AP1:=grepl('^(AP-1|Jun-AP1|Fos|Fosl[12]|Fra[12]|Jun[BD]?)[(:/]',motif,ignore.case=TRUE)]
  d[,AP1_related_CRE_or_composite:=grepl('^(c-Jun-CRE|CEBP:AP1|NFAT:AP1)[(:/]',motif,ignore.case=TRUE)]
  stopifnot(sum(d$canonical_AP1)==8,sum(d$AP1_related_CRE_or_composite)==3)
  stopifnot(all(d$q_BH_approx<=d$q_HOMER_reported+.002))
  g<-fread(file.path(dest,'group.adj'),header=FALSE,col.names=c('sequence','group','weight'))
  d[,`:=`(target_percent_from_counts=100*target_hits/g[group==1,sum(weight)],background_percent_from_counts=100*background_hits_weighted/g[group==0,sum(weight)])]
  d[,fold_enrichment:=target_percent_from_counts/background_percent_from_counts]
  all[[region]]<-d
  qc[[region]]<-g[,.(n_sequences=.N,sum_weights=sum(weight),min_weight=min(weight),max_weight=max(weight),Kish_effective_n=sum(weight)^2/sum(weight^2)),by=group][,region:=region]
}
d<-rbindlist(all);q<-rbindlist(qc)
stopifnot(nrow(d)==2098,nrow(q)==4,all(q[group==1,min_weight]==1),all(q[group==1,max_weight]==1))
fwrite(d,file.path(root,'tables/all_known_motif_results.tsv'),sep='\t')
fwrite(d[canonical_AP1==TRUE],file.path(root,'tables/AP1_motif_results.tsv'),sep='\t')
fwrite(d[AP1_related_CRE_or_composite==TRUE],file.path(root,'tables/AP1_related_CRE_and_composite_results.tsv'),sep='\t')
fwrite(q,file.path(root,'tables/sequence_weight_QC.tsv'),sep='\t')
s<-d[,.(n_models=.N,n_vertebrate_models=sum(vertebrate_database_member),n_significant_HOMER=sum(q_HOMER_reported<.05),n_significant_standard_BH=sum(log_q_BH_approx<log(.05)),n_vertebrate_significant_HOMER=sum(q_HOMER_reported<.05 & vertebrate_database_member),n_AP1_significant_HOMER=sum(q_HOMER_reported<.05 & canonical_AP1),n_AP1_significant_standard_BH=sum(log_q_BH_approx<log(.05) & canonical_AP1)),by=region]
fwrite(s,file.path(root,'tables/region_summary.tsv'),sep='\t')
top<-d[vertebrate_database_member==TRUE][order(log_p),head(.SD,15),by=region]
fwrite(top,file.path(root,'tables/top15_vertebrate_motif_models.tsv'),sep='\t')

cols<-c(BLA='#a84835',PC='#376d89')
ap<-d[canonical_AP1==TRUE]
ap[,motif_label:=factor(motif_label,levels=rev(c('AP-1','Jun-AP1','Fos','Fosl2','Fra1','Fra2','JunB','JunD')))]
ap[,label:=sprintf('%.2fx%s',fold_enrichment,ifelse(q_HOMER_reported<.05,' *',''))]
p<-ggplot(ap,aes(fold_enrichment,motif_label,fill=region))+geom_vline(xintercept=1,color='grey45',linetype=2)+
  geom_col(position=position_dodge(.75),width=.64)+geom_text(aes(label=label),position=position_dodge(.75),hjust=-.12,size=3.3)+
  scale_fill_manual(values=cols,labels=c(BLA='BLA',PC='pPC'))+scale_x_continuous(expand=expansion(mult=c(0,.24)))+
  theme_minimal(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),legend.position='top')+
  labs(title='AP-1-family motifs across every regional ATAC peak',subtitle='All eight named AP-1/FOS/JUN motif models; shared genomic controls',x='Motif frequency in target peaks / normalized control frequency',y=NULL,fill=NULL,
       caption='* HOMER-reported q < 0.05 across all 1,049 tested models. Fold ratios use motif counts and sequence weights.\nBars show sequence enrichment, not TF activity or differential binding.')
ggsave(file.path(root,'plots/AP1_all_peaks.png'),p,width=9,height=5.4,dpi=180)
ggsave(file.path(root,'plots/AP1_all_peaks.pdf'),p,width=9,height=5.4)
top[,plot_label:=paste(motif_label,region,HOMER_rank,sep='__')]
top[,plot_label:=factor(plot_label,levels=rev(plot_label))]
top[,region_label:=factor(region,levels=c('BLA','PC'),labels=c('BLA','pPC'))]
p<-ggplot(top,aes(fold_enrichment,plot_label,color=region))+geom_vline(xintercept=1,color='grey65',linetype=2)+
  geom_segment(aes(x=1,xend=fold_enrichment,yend=plot_label),linewidth=.6)+geom_point(size=2.2)+
  facet_wrap(~region_label,scales='free_y')+scale_y_discrete(labels=function(x)sub('__.*','',x))+
  scale_color_manual(values=cols)+theme_minimal(base_size=10)+theme(legend.position='none',panel.grid.minor=element_blank(),panel.grid.major.y=element_blank())+
  labs(title='Leading vertebrate motif models in the complete peak sets',subtitle='Top 15 per region ranked by HOMER log P; points show fold enrichment',x='Target / normalized control motif frequency',y=NULL,
       caption='Display is limited to vertebrate models; correction still includes all 1,049 tested models.\nSimilar models can represent the same TF family. Rank and fold enrichment measure different quantities.')
ggsave(file.path(root,'plots/top_vertebrate_motifs.png'),p,width=10,height=6.2,dpi=180)
ggsave(file.path(root,'plots/top_vertebrate_motifs.pdf'),p,width=10,height=6.2)
print(s);print(ap[,.(region,motif_label,target_percent,background_percent,fold_enrichment,q_HOMER_reported)])
