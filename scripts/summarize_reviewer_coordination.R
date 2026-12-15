#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(edgeR);library(ggplot2)})
out<-'results/reviewer_revision_20261108'
write_tsv<-function(x,p)fwrite(x,file.path(out,p),sep='\t',na='NA')
allgene<-list();tests<-list();qc<-list();additional<-list()
for(r in c('BLA','PC')) {
 pb<-readRDS(file.path(out,'inputs',paste0(r,'_retrieval_pseudobulk.rds')))
 models<-readRDS(file.path(out,'inputs',paste0(r,'_model_results.rds')))
 a<-pb$annotation
 for(nm in sub('_RNA$','',grep('_RNA$',names(models),value=TRUE))) {
  rf<-models[[paste0(nm,'_RNA')]];af<-models[[paste0(nm,'_ATAC')]];si<-af$samples
  for(scope in c('promoter','all_linked_peaks')) {
   keep<-!is.na(a$gene)&rowSums(pb$ATAC[,si$key,drop=FALSE])>0 & if(scope=='promoter')a$promoter else TRUE
   npeak<-table(a$gene[keep]);gmat<-rowsum(af$cpm[keep,,drop=FALSE],a$gene[keep],reorder=TRUE)/as.numeric(npeak[sort(names(npeak))])
   d<-rf$table;d<-d[d$id %in% rownames(gmat),];gmat<-gmat[d$id,,drop=FALSE]
   d$region<-r;d$contrast<-nm;d$scope<-scope;d$n_linked_peaks<-as.integer(npeak[d$id])
   d$mean_accessibility_target<-rowMeans(gmat[,si$group=='target',drop=FALSE]);d$mean_accessibility_reference<-rowMeans(gmat[,si$group=='reference',drop=FALSE])
   d$accessibility_log2ratio<-log2((d$mean_accessibility_target+.5)/(d$mean_accessibility_reference+.5))
   allgene[[paste(r,nm,scope)]]<-d
   if(nm=='PR_FosPositive_vs_FosNegative') {
    cell<-as.data.frame(fread(file.path(out,'tables',paste0(r,'_PR_FosPositive_vs_FosNegative_SCT_celllevel.tsv'))))
    for(cat in c('Upregulated','Downregulated','Non-DEG')) {
     genes<-intersect(cell$id[cell$category==cat],rownames(gmat))
     if(!length(genes))next
     additional[[paste(r,scope,cat)]]<-data.frame(region=r,contrast=nm,scope,category=cat,si,n_genes=length(genes),mean_peak_CPM=colMeans(gmat[genes,,drop=FALSE]),gene_set_method='SCT_celllevel_exploratory')
    }
   }
  }
  for(assay in c('RNA','ATAC')) {
   f<-models[[paste(nm,assay,sep='_')]]
   # Check BH correction independently and preserve the coefficient definition in exported QC.
   stopifnot(isTRUE(all.equal(f$table$FDR,p.adjust(f$table$PValue,'BH'))),tail(colnames(f$design),1)=='grouptarget')
   y<-if(assay=='RNA')pb$RNA else pb$ATAC
   y<-DGEList(y[f$tested,f$samples$key,drop=FALSE]);y$samples$norm.factors<-f$norm$norm.factors
   md<-plotMDS(y,plot=FALSE)
   q<-data.frame(region=r,contrast=nm,assay,f$samples,MDS1=md$x,MDS2=md$y)
   qc[[paste(r,nm,assay)]]<-q
  }
 }
}
genes<-rbindlist(allgene);write_tsv(genes,'tables/gene_level_RNA_ATAC_coordination.tsv')
qc<-rbindlist(qc);write_tsv(qc,'qc/sample_MDS_coordinates.tsv')
p<-ggplot(qc,aes(MDS1,MDS2,color=group,label=library_id))+geom_point(size=2)+geom_text(vjust=-.5,size=2.7,check_overlap=TRUE,show.legend=FALSE)+facet_wrap(~region+assay+contrast,scales='free',ncol=3)+scale_x_continuous(expand=expansion(mult=.15))+scale_y_continuous(expand=expansion(mult=.2))+theme_bw(base_size=9)+labs(title='Pseudobulk sample structure',subtitle='Labels identify animals/libraries; panels use independent MDS projections.',caption='Target = PR in PR/UR contrasts, Fos-positive in the within-PR comparison; reference = UR or Fos-negative.')
ggsave(file.path(out,'plots','sample_MDS.pdf'),p,width=13,height=12)
rates<-fread(file.path(out,'tables/DAR_rates_by_DEG_class.tsv'))
for(r in unique(rates$region))for(nm in unique(rates$contrast))for(cat in c('Upregulated','Downregulated')) {
 a<-rates[region==r & contrast==nm & category==cat];b<-rates[region==r & contrast==nm & category=='Non-DEG']
 has<-a$n_genes_with_tested_peaks>0 & b$n_genes_with_tested_peaks>0
 test<-if(has && a$n_genes_with_DAR+b$n_genes_with_DAR>0)fisher.test(matrix(c(a$n_genes_with_DAR,a$n_genes_with_tested_peaks-a$n_genes_with_DAR,b$n_genes_with_DAR,b$n_genes_with_tested_peaks-b$n_genes_with_DAR),nrow=2,byrow=TRUE)) else NULL
 tests[[paste(r,nm,cat)]]<-data.frame(region=r,contrast=nm,gene_set=cat,reference='Non-DEG',n_genes=a$n_genes_with_tested_peaks,n_genes_with_DAR=a$n_genes_with_DAR,n_reference_genes=b$n_genes_with_tested_peaks,n_reference_with_DAR=b$n_genes_with_DAR,pvalue=if(is.null(test))NA_real_ else test$p.value,odds_ratio=if(is.null(test))NA_real_ else unname(test$estimate),interpretation=if(!has)'No genes in target category' else if(a$n_genes_with_DAR+b$n_genes_with_DAR==0)'No DAR-positive genes; no enrichment information' else 'Exploratory; nearby genes/peaks are dependent')
}
tests<-rbindlist(tests);tests$BH_qvalue<-p.adjust(tests$pvalue,'BH');write_tsv(tests,'tables/DAR_gene_set_Fisher_tests.tsv')
for(nm in unique(genes$contrast)) {
 d<-genes[contrast==nm & category %in% c('Upregulated','Downregulated','Non-DEG')];d$category<-factor(d$category,levels=c('Upregulated','Downregulated','Non-DEG'))
 p<-ggplot(d,aes(category,accessibility_log2ratio,fill=category))+geom_boxplot(outlier.shape=NA,width=.6)+geom_hline(yintercept=0,linetype=2,color='grey45')+facet_grid(scope~region,scales='free_y')+scale_x_discrete(drop=FALSE)+scale_fill_manual(values=c(Upregulated='#bf4c3b',Downregulated='#4c7bad',`Non-DEG`='#aeb6bb'),drop=FALSE)+theme_bw(base_size=11)+theme(legend.position='none')+labs(title=gsub('_',' ',nm),subtitle='Descriptive gene-level accessibility changes; each gene averages its assigned peaks.',x=NULL,y='log2 [(mean target CPM + 0.5) / (mean reference CPM + 0.5)]',caption='Empty categories contain no significant DEGs. Genes are not independent biological replicates.')
 ggsave(file.path(out,'plots',paste0(nm,'_gene_accessibility_changes.pdf')),p,width=10,height=7)
 ggsave(file.path(out,'plots',paste0(nm,'_gene_accessibility_changes.png')),p,width=10,height=7,dpi=180)
}
additional<-rbindlist(additional);write_tsv(additional,'tables/PR_accessibility_SCT_gene_sets_exploratory.tsv')
p<-ggplot(additional,aes(category,mean_peak_CPM,color=group))+geom_point(position=position_dodge(.5),size=2)+stat_summary(fun=mean,geom='point',position=position_dodge(.5),shape=18,size=4)+facet_grid(scope~region,scales='free_y')+scale_color_manual(values=c(reference='#667c91',target='#bf4c3b'),labels=c(reference='Fos-negative',target='Fos-positive'))+theme_bw(base_size=11)+theme(axis.text.x=element_text(angle=15,hjust=1))+labs(title='PR Fos-positive versus Fos-negative accessibility',subtitle='SCT cell-level DEG sets: exploratory comparison to the manuscript method',x=NULL,y='Mean normalized accessibility (CPM per peak, then per gene)',color=NULL,caption='Dots: animal pseudobulks. Diamonds: group means. No cell-level inference is used for ATAC.')
ggsave(file.path(out,'plots','PR_accessibility_SCT_gene_sets_exploratory.pdf'),p,width=10,height=7)
ggsave(file.path(out,'plots','PR_accessibility_SCT_gene_sets_exploratory.png'),p,width=10,height=7,dpi=180)
print(tests)
