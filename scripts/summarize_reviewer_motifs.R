#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root<-'results/reviewer_revision_20261108';jobs<-fread(file.path(root,'motifs/jobs.tsv'),header=FALSE,col.names=c('region','gene_set','background'))
all<-list();summary<-list()
read_result<-function(file,region,gene_set,background) {
 d<-fread(file);stopifnot(nrow(d)==1049)
 setnames(d,names(d),c('motif','consensus','p_rounded','log_p','q_reported','target_hits','target_percent','background_hits','background_percent'))
 d[,`:=`(region=region,gene_set=gene_set,background=background)]
 # Preserve HOMER's conservative forward-monotonic adjustment; export standard BH independently.
 d[,q_BH_approx:=p.adjust(exp(log_p),'BH')]
 stopifnot(all(d$q_reported>=0 & d$q_reported<=1),all(d$q_BH_approx<=d$q_reported+.002))
 d[,canonical_AP1:=grepl('^(AP-1|Jun-AP1|Fos|Fosl[12]|Fra[12]|Jun[BD]?)[(:/]',motif,ignore.case=TRUE)]
 d[,AP1_related_CRE_or_composite:=grepl('^(c-Jun-CRE|CEBP:AP1|NFAT:AP1)[(:/]',motif,ignore.case=TRUE)]
 stopifnot(sum(d$canonical_AP1)==8,sum(d$AP1_related_CRE_or_composite)==3)
 d[,`:=`(target_percent=as.numeric(sub('%','',target_percent)),background_percent=as.numeric(sub('%','',background_percent)))]
 d[,fold_enrichment:=target_percent/background_percent]
 header<-strsplit(readLines(file,n=1),'\t')[[1]]
 d[,`:=`(n_target=as.numeric(sub('.*of ([0-9.]+).*','\\1',header[6])),n_background_effective=as.numeric(sub('.*of ([0-9.]+).*','\\1',header[8])))]
 d
}
for(i in seq_len(nrow(jobs))) {
 j<-jobs[i];tag<-paste(unlist(j),collapse='_')
 d<-read_result(file.path(root,'motifs/homer_10k',tag,'knownResults.txt'),j$region,j$gene_set,j$background)
 all[[tag]]<-d
}
for(r in c('BLA','PC'))all[[paste(r,'historical')]]<-read_result(file.path(root,'motifs',paste0(r,'_historical_knownResults.txt')),r,'historical_GO','historical_genomic')
d<-rbindlist(all)
setnames(d,c('n_target','n_background_effective'),c('n_target_HOMER_header','n_background_HOMER_header'))
d<-merge(d,fread(file.path(root,'qc/motif_background_counts.tsv')),by=c('region','gene_set','background'),all.x=TRUE,sort=FALSE)
fwrite(d,file.path(root,'motifs/all_known_motif_results.tsv'),sep='\t')
ap<-d[canonical_AP1==TRUE];fwrite(ap,file.path(root,'motifs/AP1_motif_results.tsv'),sep='\t')
fwrite(d[AP1_related_CRE_or_composite==TRUE],file.path(root,'motifs/AP1_related_CRE_and_composite_results.tsv'),sep='\t')
s<-ap[,{
 best<-.SD[which.min(log_p)]
 list(n_target_input=unique(n_target_input),n_target_after_GC=unique(n_target_after_GC),n_target_HOMER_header=unique(n_target_HOMER_header),n_background_input=unique(n_background_input),n_background_after_GC=unique(n_background_after_GC),n_background_HOMER_header=unique(n_background_HOMER_header),n_AP1_motifs= .N,n_AP1_q_lt_005=sum(q_reported<.05),n_AP1_standard_BH_lt_005=sum(q_BH_approx<.05),best_motif=best$motif,best_q_reported=best$q_reported,best_standard_BH_approx=best$q_BH_approx,best_fold_enrichment=best$fold_enrichment)
},by=.(region,gene_set,background)]
fwrite(s,file.path(root,'motifs/AP1_summary.tsv'),sep='\t')
plot<-s[background!='historical_genomic']
plot[,gene_set:=factor(gene_set,levels=c('historical_GO','GO_subset_celllevel','all_DEG_celllevel','GO_subset_pseudobulk','all_DEG_pseudobulk'),labels=c('Historical GO set','Current SCT: GO subset','Current SCT: all DEGs','Pseudobulk: GO subset','Pseudobulk: all DEGs'))]
plot[,column:=factor(paste(ifelse(region=='PC','pPC','BLA'),background),levels=c('BLA genomic','BLA accessible','pPC genomic','pPC accessible'))]
plot[,label:=paste0(ifelse(best_q_reported==0,'q<5e-5',paste0('q=',formatC(best_q_reported,format='g',digits=2))),'\n',sprintf('%.2fx',best_fold_enrichment))]
p<-ggplot(plot,aes(column,gene_set,fill=-log10(pmax(best_q_reported,.00005))))+geom_tile(color='white',linewidth=1)+geom_text(aes(label=label),size=3.5)+
 scale_fill_gradient(low='#f4f5f5',high='#8dbecb',limits=c(0,-log10(.00005)),name='-log10(q)\n(capped at 4.3)')+theme_minimal(base_size=11)+theme(panel.grid=element_blank())+
 labs(title='AP-1 motif enrichment across gene sets and backgrounds',subtitle='Best HOMER-reported q among eight named AP-1/FOS/JUN motifs; 1,049 motifs tested per run',x=NULL,y=NULL,caption='HOMER prints q to four decimals; x denotes target/background motif frequency ratio.\nFixed 10,000-sequence control pools, excluding overlapping target windows. SCT analyses are exploratory.')
ggsave(file.path(root,'plots/AP1_motif_comparison.pdf'),p,width=11,height=5.5)
ggsave(file.path(root,'plots/AP1_motif_comparison.png'),p,width=11,height=5.5,dpi=180)
fp<-fread(file.path(root,'footprinting/AP1_direction_audit.tsv'))
fp<-fp[motif %in% c('FOSL1::JUN','FOSB::JUNB','JUNB')]
stopifnot(nrow(fp)==12,setequal(fp[region=='BLA',motif_id],fp[region=='PC',motif_id]))
fp[,label:=paste(motif,motif_id,sep='\n')]
fp[,selected_label:=ifelse(corrected_significant,'*','')]
p<-ggplot(fp,aes(label,plotted_PR_minus_UR,fill=region))+geom_col(position=position_dodge(.75),width=.65)+geom_hline(yintercept=0,color='grey35')+
 geom_text(aes(y=plotted_PR_minus_UR+ifelse(plotted_PR_minus_UR>0,.01,-.01),label=selected_label),position=position_dodge(.75),size=4)+
 scale_fill_manual(values=c(BLA='#bf4c3b',PC='#667c91'),labels=c(BLA='BLA',PC='pPC'))+theme_bw(base_size=11)+theme(axis.text.x=element_text(size=9))+
 labs(title='Audited PR/UR direction for matched AP-1 motif matrices',subtitle='Each motif ID is shown in both regions; alternative matrices can give different pPC directions',x=NULL,y='Differential binding score (PR minus UR)',fill=NULL,caption='Positive: PR higher; negative: UR higher. * Recovered BH-plus-highlight selection.\nPooled condition signals; no animal-level differential inference.')
ggsave(file.path(root,'plots/AP1_footprinting_direction_audit.pdf'),p,width=10,height=4.8)
ggsave(file.path(root,'plots/AP1_footprinting_direction_audit.png'),p,width=10,height=4.8,dpi=180)
print(s)
