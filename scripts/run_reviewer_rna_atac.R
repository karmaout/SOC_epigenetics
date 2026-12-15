#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(edgeR)
  library(data.table); library(ggplot2)
})
options(future.globals.maxSize = 8 * 1024^3)
future::plan(future::sequential)
args <- commandArgs(TRUE)
out <- if(length(args)) args[1] else 'results/reviewer_revision_20261108'
for(d in c('qc','tables','plots','motifs','inputs')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(x,path) fwrite(x,file.path(out,path),sep='\t',na='NA')
classify <- function(logfc,q) ifelse(q<.05 & logfc>=.5,'Upregulated',ifelse(q<.05 & logfc<= -.5,'Downregulated',ifelse(q>=.05,'Non-DEG','Small significant effect')))
# Self-check the contrast sign, decision boundaries, and exclusion of small significant effects.
stopifnot(identical(classify(c(1,-1,0,.1),c(.01,.01,.8,.01)),c('Upregulated','Downregulated','Non-DEG','Small significant effect')))
agg_counts <- function(x, md, info) {
 stopifnot(identical(colnames(x),rownames(md)),!anyNA(match(md$key,info$key)))
 z <- sparseMatrix(i=seq_len(nrow(md)),j=match(md$key,info$key),x=1,dims=c(nrow(md),nrow(info)),dimnames=list(rownames(md),info$key))
 y <- as.matrix(x %*% z)
 stopifnot(all(colSums(y)>0),sum(y)==sum(x),all(y==round(y)))
 y
}
fit_one <- function(counts,info,paired,mincount) {
 group <- factor(info$group,levels=c('reference','target'))
 design <- if(paired) model.matrix(~factor(info$library_id)+group) else model.matrix(~group)
 stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design),all(table(group)>=2))
 y <- DGEList(counts)
 keep <- filterByExpr(y,design=design,min.count=mincount,min.total.count=if(mincount==3)10 else 15)
 stopifnot(sum(keep)>1)
 y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method='TMM')
 y <- estimateDisp(y,design,robust=TRUE)
 fit <- glmQLFit(y,design,robust=TRUE)
 test <- glmQLFTest(fit,coef=ncol(design))
 tab <- as.data.frame(topTags(test,n=Inf,sort.by='none')$table)
 tab$id <- rownames(tab); tab$category <- classify(tab$logFC,tab$FDR)
 # Unfiltered CPM uses normalization factors learned on the tested set and its effective library sizes.
 cpm_all <- t(t(counts)/ (y$samples$lib.size*y$samples$norm.factors))*1e6
 list(table=tab,cpm=cpm_all,tested=rownames(y),samples=info,norm=y$samples,design=design,fit=fit)
}
summary_rows <- list(); access_all <- list(); overlap_all <- list(); sensitivity_all <- list()
for(region in c('BLA','PC')) {
 message('Loading ',region)
 obj <- readRDS(paste0(region,'_VGLUT1.rds'))
 md <- obj[[]]; stopifnot(all(c('library_id','behavior_group','IEG1','VGLUT1_flag') %in% names(md)),all(md$VGLUT1_flag),!anyNA(md$IEG1))
 md <- md[md$behavior_group %in% c('P_R','U_R'),,drop=FALSE]
 md$fos <- ifelse(md$IEG1>0,'Fos_positive','Fos_negative'); md$key <- paste(md$library_id,md$fos,sep='__')
 info <- unique(md[,c('key','library_id','behavior_group','fos')]); info <- info[order(info$behavior_group,info$library_id,info$fos),]
 stopifnot(all(table(unique(md[,c('library_id','behavior_group')])$library_id)==1))
 info$n_cells <- as.integer(table(md$key)[info$key]);info$low_cells_lt5 <- info$n_cells<5
 rna <- GetAssayData(obj,assay='RNA',layer='counts')[,rownames(md),drop=FALSE]
 atac <- GetAssayData(obj,assay='ATAC',layer='counts')[,rownames(md),drop=FALSE]
 rp <- agg_counts(rna,md,info); ap <- agg_counts(atac,md,info)
 info$rna_counts <- colSums(rp);info$atac_counts <- colSums(ap)
 write_tsv(info,paste0('qc/',region,'_sample_support.tsv'))
 write_tsv(data.frame(cell=rownames(md),md[,c('library_id','behavior_group','IEG1','fos','key')]),paste0('qc/',region,'_cell_assignments.tsv'))
 ann <- as.data.frame(fread(file.path(out,'inputs',paste0(region,'_VGLUT1_ATAC_peaks_ChIPseeker_annotation_wGroups.csv'))))
 stopifnot(!anyDuplicated(ann$peak_id),setequal(ann$peak_id,rownames(ap)))
 ann <- ann[match(rownames(ap),ann$peak_id),]
 # Historical ChIPseeker assignments are retained for direct comparability; they are proximity links.
 ann$gene <- ifelse(ann$SYMBOL %in% rownames(rp),ann$SYMBOL,ifelse(ann$geneId %in% rownames(rp),ann$geneId,NA))
 ann$promoter <- grepl('^Promoter',ann$annotation)
 write_tsv(ann[,c('peak_id','gene','SYMBOL','geneId','annotation','distanceToTSS','promoter')],paste0('tables/',region,'_peak_gene_mapping.tsv'))
 saveRDS(list(RNA=rp,ATAC=ap,samples=info,annotation=ann),file.path(out,'inputs',paste0(region,'_retrieval_pseudobulk.rds')))
 specs <- list(FosPositive_PR_vs_UR=list(fos='Fos_positive',paired=FALSE),FosNegative_PR_vs_UR=list(fos='Fos_negative',paired=FALSE),PR_FosPositive_vs_FosNegative=list(fos=NULL,paired=TRUE))
 results <- list()
 for(nm in names(specs)) {
  spec<-specs[[nm]]; paired<-spec$paired
  si <- if(paired) info[info$behavior_group=='P_R',] else info[info$fos==spec$fos,]
  si$group <- if(paired) ifelse(si$fos=='Fos_positive','target','reference') else ifelse(si$behavior_group=='P_R','target','reference')
  for(mode in c('all_cells','min5_cells_sensitivity')) {
   sm<-si
   if(mode!='all_cells') {
    if(paired) sm<-sm[!sm$library_id %in% sm$library_id[sm$n_cells<5],] else sm<-sm[sm$n_cells>=5,]
   }
   if(any(table(factor(sm$group,levels=c('reference','target')))<2)) next
   for(assay in c('RNA','ATAC')) {
    counts <- if(assay=='RNA') rp else ap
    message(region,' ',nm,' ',mode,' ',assay)
    tag<-paste(region,nm,mode,assay,sep='_')
    fit <- fit_one(counts[,sm$key,drop=FALSE],sm,paired,if(assay=='RNA')10 else 3)
    tab<-fit$table
    if(assay=='ATAC') tab<-cbind(tab,ann[match(tab$id,ann$peak_id),c('gene','SYMBOL','geneId','annotation','distanceToTSS')])
    write_tsv(tab,paste0('tables/',tag,'.tsv'))
    write_tsv(cbind(sm,fit$norm[,c('lib.size','norm.factors')]),paste0('qc/',tag,'_normalization.tsv'))
    summary_rows[[tag]]<-data.frame(region,contrast=nm,analysis=mode,assay,n_target=sum(sm$group=='target'),n_reference=sum(sm$group=='reference'),n_tested=nrow(tab),n_up=sum(tab$category=='Upregulated'),n_down=sum(tab$category=='Downregulated'),n_fdr=sum(tab$FDR<.05),min_cells=min(sm$n_cells))
    if(mode=='all_cells') results[[paste(nm,assay,sep='_')]]<-fit
   }
  }
  rf<-results[[paste0(nm,'_RNA')]];af<-results[[paste0(nm,'_ATAC')]]
  # Each gene receives equal weight after averaging its assigned peaks; animal is the replicate.
  for(scope in c('promoter','all_linked_peaks')) {
   keep<-!is.na(ann$gene) & rowSums(ap[,si$key,drop=FALSE])>0 & if(scope=='promoter')ann$promoter else TRUE
   npeak<-table(ann$gene[keep]); gmat<-rowsum(af$cpm[keep,,drop=FALSE],ann$gene[keep],reorder=TRUE)/as.numeric(npeak[sort(names(npeak))])
   stopifnot(identical(rownames(gmat),sort(names(npeak))))
   cats<-setNames(rf$table$category,rf$table$id)
   for(cat in c('Upregulated','Downregulated','Non-DEG')) {
    genes<-intersect(names(cats)[cats==cat],rownames(gmat))
    if(!length(genes)) next
    vals<-colMeans(gmat[genes,,drop=FALSE])
    df<-data.frame(region,contrast=nm,scope,category=cat,si,n_genes=length(genes),mean_peak_CPM=as.numeric(vals))
    access_all[[paste(region,nm,scope,cat)]]<-df
   }
  }
  # Descriptive DAR rates and exploratory gene-level Fisher tests, restricted to RNA- and ATAC-tested genes.
  dt<-af$table;dt$gene<-ann$gene[match(dt$id,ann$peak_id)]; dt$rna_category<-rf$table$category[match(dt$gene,rf$table$id)]
  dt$dar<-dt$FDR<.05 & abs(dt$logFC)>=.5
  write_tsv(dt,paste0('tables/',region,'_',nm,'_DAR_DEG_join.tsv'))
  for(cat in c('Upregulated','Downregulated','Non-DEG')) {
   ss<-dt[!is.na(dt$rna_category)&dt$rna_category==cat,,drop=FALSE]
   genes<-unique(ss$gene);hitgenes<-unique(ss$gene[ss$dar])
   overlap_all[[paste(region,nm,cat)]]<-data.frame(region,contrast=nm,category=cat,n_genes_with_tested_peaks=length(genes),n_genes_with_DAR=length(hitgenes),n_tested_peaks=nrow(ss),n_DAR=sum(ss$dar),n_increased_DAR=sum(ss$dar&ss$logFC>0),n_decreased_DAR=sum(ss$dar&ss$logFC<0))
  }
 }
 saveRDS(results,file.path(out,'inputs',paste0(region,'_model_results.rds')))
 # Reconstruct the manuscript's cell-level SCT Wilcoxon comparison for a matched motif sensitivity analysis.
 prcells<-rownames(md)[md$behavior_group=='P_R']; sub<-subset(obj,cells=prcells)
 sub$fos_group<-ifelse(sub$IEG1>0,'Fos_positive','Fos_negative')
 Idents(sub)<-'fos_group';DefaultAssay(sub)<-'SCT'
 markers<-FindMarkers(sub,ident.1='Fos_positive',ident.2='Fos_negative',assay='SCT',test.use='wilcox',logfc.threshold=0,min.pct=.01,verbose=FALSE)
 markers$id<-rownames(markers);markers$category<-classify(markers$avg_log2FC,markers$p_val_adj)
 write_tsv(markers,paste0('tables/',region,'_PR_FosPositive_vs_FosNegative_SCT_celllevel.tsv'))
 old<-as.data.frame(fread(file.path(out,'inputs',paste0(region,'_VGLUT1_DEG_peaks.csv'))))
 pb<-results[['PR_FosPositive_vs_FosNegative_RNA']]$table
 sets<-list(all_DEG_pseudobulk=pb$id[pb$category %in% c('Upregulated','Downregulated')],all_DEG_celllevel=markers$id[markers$category %in% c('Upregulated','Downregulated')])
 sets$GO_subset_celllevel<-intersect(sets$all_DEG_celllevel,unique(old$SYMBOL))
 sets$GO_subset_pseudobulk<-intersect(sets$all_DEG_pseudobulk,unique(old$SYMBOL))
 for(sn in names(sets)) {
  selected<-ann[ann$gene %in% sets[[sn]],]
  bed<-data.frame(chr=selected$seqnames,start=selected$start-1L,end=selected$end,id=selected$peak_id)
  fwrite(bed,file.path(out,'motifs',paste0(region,'_',sn,'.bed')),sep='\t',col.names=FALSE)
  write_tsv(data.frame(gene=sets[[sn]]),paste0('motifs/',region,'_',sn,'_genes.tsv'))
 }
 fwrite(data.frame(chr=ann$seqnames,start=ann$start-1L,end=ann$end,id=ann$peak_id),file.path(out,'motifs',paste0(region,'_accessible_background.bed')),sep='\t',col.names=FALSE)
 write_tsv(data.frame(set=names(sets),n_genes=sapply(sets,length),n_peaks=sapply(sets,function(g)sum(ann$gene %in% g))),paste0('motifs/',region,'_set_counts.tsv'))
 rm(obj,sub,rna,atac,rp,ap,results);gc()
}
summary<-do.call(rbind,summary_rows);write_tsv(summary,'analysis_summary.tsv')
access<-do.call(rbind,access_all);write_tsv(access,'tables/accessibility_by_gene_set_and_animal.tsv')
overlap<-do.call(rbind,overlap_all);write_tsv(overlap,'tables/DAR_rates_by_DEG_class.tsv')
for(nm in unique(access$contrast)) {
 d<-access[access$contrast==nm,];d$category<-factor(d$category,levels=c('Upregulated','Downregulated','Non-DEG'))
 p<-ggplot(d,aes(category,mean_peak_CPM,color=group))+geom_point(position=position_dodge(width=.5),size=2)+stat_summary(fun=mean,geom='point',position=position_dodge(width=.5),shape=18,size=4)+facet_grid(scope~region,scales='free_y')+scale_color_manual(values=c(reference='#667c91',target='#bf4c3b'))+labs(title=gsub('_',' ',nm),subtitle='Dots: animal pseudobulks; diamonds: group means. Gene sets defined by the matching RNA contrast.',x=NULL,y='Mean normalized accessibility (CPM per peak, then per gene)',color='Contrast group',caption='Promoters: original ChIPseeker promoter annotations (TSS +/- 2 kb). Non-DEG means not significant, not equivalent.')+theme_bw(base_size=11)+theme(axis.text.x=element_text(angle=15,hjust=1),plot.caption=element_text(size=8))
 ggsave(file.path(out,'plots',paste0(nm,'_accessibility.pdf')),p,width=10,height=7)
 ggsave(file.path(out,'plots',paste0(nm,'_accessibility.png')),p,width=10,height=7,dpi=180)
}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_tsv(data.frame(file=c('BLA_VGLUT1.rds','PC_VGLUT1.rds'),md5=unname(tools::md5sum(c('BLA_VGLUT1.rds','PC_VGLUT1.rds')))),'inputs/RDS_md5.tsv')
print(summary)
