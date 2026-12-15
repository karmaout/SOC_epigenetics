#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(ggrepel);library(patchwork)})
source('scripts/vglut1_volcano_style.R')
root <- 'results/reviewer_revision_20261108'
out <- 'reports/figures/reviewer_core_20261116/05_accessibility_volcano_plots'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
contrasts <- c('FosPositive_PR_vs_UR','FosNegative_PR_vs_UR','PR_FosPositive_vs_FosNegative')
expected <- fread(file.path(root,'analysis_summary.tsv'))
expected <- expected[analysis=='all_cells' & assay=='ATAC']
tables <- list(); metadata <- list()
for(con in contrasts)for(reg in c('BLA','PC')) {
  path <- file.path(root,'tables',paste0(reg,'_',con,'_all_cells_ATAC.tsv'))
  d <- fread(path); stopifnot(!anyDuplicated(d$id),all(is.finite(d$logFC)),
      all(is.finite(d$PValue)),all(is.finite(d$FDR)),all(d$PValue>=0 & d$PValue<=1),all(d$FDR>=0 & d$FDR<=1))
  row <- expected[region==reg & contrast==con]
  d[,status:=fifelse(FDR<.05 & logFC>=.5,'Higher accessibility',
                    fifelse(FDR<.05 & logFC<=-.5,'Lower accessibility','Not significant'))]
  stopifnot(nrow(row)==1,nrow(d)==row$n_tested,
            sum(d$status=='Higher accessibility')==row$n_up,sum(d$status=='Lower accessibility')==row$n_down,
            max(abs(p.adjust(d$PValue,'BH')-d$FDR))<1e-10)
  tag <- paste(reg,con,sep='_'); tables[[tag]] <- d
  metadata[[tag]] <- data.table(region=reg,contrast=con,source=path,n_tested=nrow(d),
      n_higher=sum(d$status=='Higher accessibility'),n_lower=sum(d$status=='Lower accessibility'),
      minimum_P=min(d$PValue),minimum_FDR=min(d$FDR),n_target=row$n_target,n_reference=row$n_reference,
      model=if(con=='PR_FosPositive_vs_FosNegative')'Paired by animal within PR' else 'Unpaired PR versus UR within Fos class')
}
metadata <- rbindlist(metadata)
stopifnot(nrow(metadata)==6,sum(metadata$n_tested)==416019,sum(metadata$n_higher)==0,sum(metadata$n_lower)==1)
fwrite(metadata,file.path(out,'volcano_summary.tsv'),sep='\t')
significant <- rbindlist(lapply(names(tables),function(tag){
  z <- copy(tables[[tag]][status!='Not significant']);z[,comparison:=tag];z
}),fill=TRUE)
fwrite(significant,file.path(out,'significant_ATAC_peaks.tsv'),sep='\t')

fdr_limits <- volcano_limits(tables)
p_limits <- list(x=fdr_limits$x,y=c(0,1.10*max(vapply(tables,function(d)max(-log10(pmax(d$PValue,.Machine$double.xmin))),numeric(1)))))
colors <- c('Lower accessibility'='#2C7BB6','Not significant'='grey72','Higher accessibility'='#D7191C')
titles <- c(FosPositive_PR_vs_UR='PR vs UR | Fos+',FosNegative_PR_vs_UR='PR vs UR | Fos-',PR_FosPositive_vs_FosNegative='Fos+ vs Fos- | PR')

make_plot <- function(tag,statistic) {
  d <- copy(tables[[tag]]);m <- metadata[paste(region,contrast,sep='_')==tag]
  limits <- if(statistic=='FDR')fdr_limits else p_limits
  target <- if(m$contrast=='PR_FosPositive_vs_FosNegative')'Fos+' else 'PR'
  reference <- if(m$contrast=='PR_FosPositive_vs_FosNegative')'Fos-' else 'UR'
  d[,plot_y:=-log10(pmax(get(statistic),.Machine$double.xmin))]
  labels <- d[status!='Not significant']
  labels[,peak_label:=paste0('chr',sub('-',':',id,fixed=TRUE))]
  d[,status:=factor(status,levels=names(colors))]
  p <- ggplot(d,aes(logFC,plot_y,color=status))+
    geom_point(size=.48,alpha=.42,show.legend=TRUE)+
    geom_point(data=d[status!='Not significant'],size=2.2,alpha=.95,show.legend=FALSE)+
    geom_vline(xintercept=c(-.5,.5),linetype='dashed',color='grey55',linewidth=.45)+
    ggrepel::geom_text_repel(data=labels,aes(label=peak_label),size=3.4,color='black',
       seed=20261116,nudge_y=.45,box.padding=.4,min.segment.length=0,max.overlaps=Inf,show.legend=FALSE)+
    scale_color_manual(values=colors,limits=names(colors),drop=FALSE)+
    coord_cartesian(xlim=limits$x,ylim=limits$y,clip='off')+
    labs(title=paste(ifelse(m$region=='PC','pPC',m$region),titles[[m$contrast]],sep=' | '),
      subtitle=paste0(format(m$n_tested,big.mark=',',trim=TRUE),' peaks; ',m$n_higher,' higher / ',m$n_lower,' lower',
        if(m$contrast=='PR_FosPositive_vs_FosNegative')'; 3 paired animals' else '; 3 PR + 3 UR animals'),
      x=paste0('log2 accessibility fold change (',target,' / ',reference,')'),
      y=if(statistic=='FDR')expression(-log[10]('BH-adjusted P (FDR)')) else expression(-log[10]('unadjusted P')),
      color=NULL)+theme_classic(base_size=12)+
    theme(plot.title=element_text(size=13,face='bold'),plot.subtitle=element_text(size=10),
      legend.position='bottom',legend.text=element_text(size=10),plot.margin=margin(10,14,8,10))
  if(statistic=='FDR')p <- p+geom_hline(yintercept=-log10(.05),linetype='dashed',color='grey55',linewidth=.45)
  p+guides(color=guide_legend(override.aes=list(size=2.5,alpha=1)))
}
save_pair <- function(p,name,w,h) {
  ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=180,bg='white')
  ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,device=grDevices::pdf,useDingbats=FALSE)
}
caption <- 'Colors: BH FDR < 0.05 and |log2FC| >= 0.5. Gray: does not meet both criteria. Each dot is one tested ATAC peak.'
plots <- lapply(names(tables),make_plot,statistic='PValue');names(plots) <- names(tables)
for(i in seq_along(plots))save_pair(plots[[i]]+labs(caption=paste0(caption,'\nY-axis uses unadjusted P; a high point alone does not establish significance.')),
    paste0('V',sprintf('%02d',i),'_',names(plots)[i],'_ATAC_volcano'),8,6)
for(statistic in c('PValue','FDR')) {
  pp <- if(statistic=='PValue')plots else lapply(names(tables),make_plot,statistic='FDR')
  grid <- wrap_plots(pp,ncol=2,guides='collect')+plot_annotation(
    title='Differential chromatin accessibility in VGLUT1 neurons',
    subtitle=if(statistic=='FDR')'Adjusted-P view: all panels use the same axes; horizontal line marks FDR = 0.05.' else
      'Standard volcano view: all panels use the same axes. Colors use FDR, not the unadjusted P values on the y-axis.',
    caption=paste0(caption,'\nPositive: higher in PR for the first two rows; higher in Fos+ for the last row. Saved primary pseudobulk edgeR results.'),
    theme=theme(plot.title=element_text(size=20,face='bold'),plot.subtitle=element_text(size=11),plot.caption=element_text(size=10))) & theme(legend.position='bottom')
  save_pair(grid,if(statistic=='PValue')'V07_Accessibility_volcano_overview' else 'V08_Accessibility_volcano_FDR_overview',16,16)
}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
print(metadata)
