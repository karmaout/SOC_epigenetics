#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root<-'results/trajectory_20261110';set.seed(20261110)
permutations<-replicate(9999,sample.int(12))

fl_test<-function(y,X,j) {
  n<-length(y);p<-ncol(X);stopifnot(n==12,nrow(X)==n,qr(X)$rank==p,n>p,all(is.finite(y)))
  inv<-solve(crossprod(X));K<-inv%*%t(X);beta<-drop(K%*%y);res<-y-drop(X%*%beta)
  if(sd(y)<1e-12)return(list(estimate=0,se=0,low=0,high=0,p_permutation=1,p_lm=1,df=n-p,loo_sign_agreement=1,loo_min=0,loo_max=0))
  se<-sqrt(sum(res^2)/(n-p)*inv[j,j]);observed<-beta[j]/se
  X0<-X[,-j,drop=FALSE];fit0<-lm.fit(X0,y)
  Y<-matrix(fit0$fitted.values,n,ncol(permutations))+matrix(fit0$residuals[permutations],n,ncol(permutations))
  B<-K%*%Y;E<-Y-X%*%B
  Tperm<-B[j,]/sqrt(colSums(E^2)/(n-p)*inv[j,j])
  stopifnot(all(is.finite(Tperm)))
  loo<-vapply(seq_len(n),function(i){z<-lm.fit(X[-i,,drop=FALSE],y[-i]);stopifnot(z$rank==p);z$coefficients[j]},numeric(1))
  list(estimate=beta[j],se=se,low=beta[j]-qt(.975,n-p)*se,high=beta[j]+qt(.975,n-p)*se,
       p_permutation=(1+sum(abs(Tperm)>=abs(observed)-1e-12))/(ncol(permutations)+1),
       p_lm=2*pt(-abs(observed),n-p),df=n-p,loo_sign_agreement=mean(sign(loo)==sign(beta[j])),loo_min=min(loo),loo_max=max(loo))
}
exact_two_groups<-function(y,paired) {
  stopifnot(length(y)==6,sum(paired)==3,all(is.finite(y)))
  sets<-combn(6,3);effects<-apply(sets,2,function(i)mean(y[i])-mean(y[-i]))
  observed<-mean(y[paired])-mean(y[!paired])
  c(estimate=observed,p_exact=mean(abs(effects)>=abs(observed)-1e-12))
}
# Check the regression statistic against lm, sign/offset invariance, and exact-test resolution.
testX<-cbind(1,phase=rep(c(-.5,.5),each=6),pairing=rep(rep(c(-.5,.5),each=3),2))
testX<-cbind(testX,interaction=testX[,2]*testX[,3]);testY<-drop(testX%*%c(3,1,.5,-.2))+rnorm(12)
a<-fl_test(testY,testX,2);b<-fl_test(-testY+5,testX,2);reference<-summary(lm(testY~testX-1))$coefficients[2,]
stopifnot(abs(a$estimate-reference[1])<1e-10,abs(a$p_lm-reference[4])<1e-10,a$p_permutation==b$p_permutation,
          abs(exact_two_groups(1:6,c(FALSE,FALSE,FALSE,TRUE,TRUE,TRUE))['p_exact']-.1)<1e-12)

condition<-list();within_phase<-list();eligibility<-list();gene_cor<-list();stability<-list();samples_all<-list()
for(region_name in c('BLA','PC')) {
  input<-readRDS(file.path(root,'inputs',paste0(region_name,'_trajectory_input.rds')))
  values<-readRDS(file.path(root,'models',paste0(region_name,'_primary_values.rds')))
  md<-as.data.table(input$metadata)
  sm<-fread(file.path(root,'tables',paste0(region_name,'_animal_trajectory_summaries.tsv')));samples_all[[region_name]]<-sm
  st<-fread(file.path(root,'qc',paste0(region_name,'_trajectory_stability.tsv')))
  stability[[region_name]]<-st[,.(n_sensitivities=.N,n_pass=sum(matched & n_shared>=100 & is.finite(rho) & abs(rho)>=.7),
      stable=.N==3 && all(matched & n_shared>=100 & is.finite(rho) & abs(rho)>=.7),
      minimum_abs_rho=if(all(is.finite(rho)))min(abs(rho)) else NA_real_),by=.(region,lineage)]
  for(lineage_name in unique(sm$lineage)) {
    ss<-sm[lineage==lineage_name][order(library_id)]
    stopifnot(nrow(ss)==12,all(table(ss$behavior_group)==3),length(unique(ss$animal_id))==12)
    phase<-ifelse(grepl('_R$',ss$behavior_group),.5,-.5);paired<-ifelse(startsWith(ss$behavior_group,'P'),.5,-.5)
    X<-cbind(intercept=1,phase=phase,pairing=paired,interaction=phase*paired)
    covariates<-scale(as.matrix(ss[,.(mean_log_RNA,mean_percent_mt)]))
    stopifnot(all(is.finite(covariates)))
    designs<-list(primary=X,QC_adjusted=cbind(X,covariates))
    for(endpoint in c('mean_pseudotime','membership_fraction')) {
      eligible<-endpoint=='membership_fraction' || all(ss$n_curve_cells>=20 & is.finite(ss$mean_pseudotime))
      eligibility[[length(eligibility)+1]]<-data.table(region=region_name,lineage=lineage_name,endpoint=endpoint,
        eligible=eligible,min_curve_cells=min(ss$n_curve_cells),n_animals=12L,reason=if(eligible)'eligible' else 'Fewer than 20 high-weight cells in at least one animal')
      if(!eligible)next
      y<-ss[[endpoint]]
      for(model in names(designs)) {
        xx<-designs[[model]]
        stopifnot(qr(xx)$rank==ncol(xx))
        for(j in 2:4)condition[[length(condition)+1]]<-cbind(data.table(region=region_name,lineage=lineage_name,
            endpoint=endpoint,model=model,term=colnames(X)[j],n_animals=12L),as.data.table(fl_test(y,xx,j)))
      }
      for(ph in c('A','R')) {
        keep<-endsWith(ss$behavior_group,paste0('_',ph));z<-exact_two_groups(y[keep],paired[keep]>.0)
        within_phase[[length(within_phase)+1]]<-data.table(region=region_name,lineage=lineage_name,endpoint=endpoint,
           phase=ph,contrast=if(ph=='R')'PR_minus_UR' else 'PA_minus_UA',n_target=3L,n_reference=3L,estimate=z['estimate'],p_exact=z['p_exact'])
      }
    }
    j<-match(lineage_name,colnames(values$pt));stopifnot(!is.na(j),identical(rownames(values$pt),md$cell))
    for(lib in unique(md$library_id)) {
      cells<-which(md$library_id==lib & values$weights[,j]>=.5 & is.finite(values$pt[,j]))
      if(length(cells)<20)next
      quality<-cbind(1,rank(log1p(md$nCount_RNA[cells])),rank(md$percent.mt[cells]))
      pt_resid<-lm.fit(quality,rank(values$pt[cells,j]))$residuals
      for(gene in colnames(input$activity)) {
        y<-input$activity[cells,gene];expressing<-sum(y>0);rho<-NA_real_
        if(expressing>=5 && length(unique(y))>1 && sd(pt_resid)>1e-12) {
          y_resid<-lm.fit(quality,rank(y))$residuals
          if(sd(y_resid)>1e-12)rho<-cor(pt_resid,y_resid)
        }
        gene_cor[[length(gene_cor)+1]]<-data.table(region=region_name,lineage=lineage_name,library_id=lib,
          animal_id=as.character(md$animal_id[cells[1]]),behavior_group=as.character(md$behavior_group[cells[1]]),gene=gene,
          n_cells=length(cells),n_expressing=expressing,partial_rank_rho=rho,
          pseudotime_depth_rho=cor(values$pt[cells,j],md$nCount_RNA[cells],method='spearman'),
          pseudotime_mito_rho=cor(values$pt[cells,j],md$percent.mt[cells],method='spearman'))
      }
    }
  }
}
cond<-rbindlist(condition);secondary<-rbindlist(within_phase);elig<-rbindlist(eligibility);st<-rbindlist(stability)
cond[,q_BH:=p.adjust(p_permutation,'BH'),by=model]
cond<-merge(cond,st,by=c('region','lineage'),all.x=TRUE,sort=FALSE)
adjusted<-cond[model=='QC_adjusted',.(region,lineage,endpoint,term,q_QC_adjusted=q_BH,estimate_QC_adjusted=estimate)]
cond<-merge(cond,adjusted,by=c('region','lineage','endpoint','term'),all.x=TRUE,sort=FALSE)
cond[,passes_tested_sensitivities:=q_BH<.05 & q_QC_adjusted<.05 & stable & loo_sign_agreement>=.9 & sign(estimate)==sign(estimate_QC_adjusted)]
secondary[,q_BH_secondary:=p.adjust(p_exact,'BH')];stopifnot(all(secondary$p_exact>=.1-1e-12))
gc<-rbindlist(gene_cor)
activity<-gc[,{
  r<-partial_rank_rho[is.finite(partial_rank_rho) & abs(partial_rank_rho)>1e-12];n<-length(r)
  list(n_informative_animals=n,n_positive=sum(r>0),n_negative=sum(r<0),median_partial_rho=if(n)median(r) else NA_real_,
    p_sign=if(n>=8)binom.test(sum(r>0),n,p=.5)$p.value else NA_real_,
    median_pseudotime_depth_rho=median(pseudotime_depth_rho,na.rm=TRUE),median_pseudotime_mito_rho=median(pseudotime_mito_rho,na.rm=TRUE))
},by=.(region,lineage,gene)]
activity[!is.na(p_sign),q_BH:=p.adjust(p_sign,'BH')]
activity<-merge(activity,st,by=c('region','lineage'),all.x=TRUE,sort=FALSE)
fwrite(cond,file.path(root,'tables/condition_association_tests.tsv'),sep='\t')
fwrite(secondary,file.path(root,'tables/within_phase_exact_tests.tsv'),sep='\t')
fwrite(elig,file.path(root,'qc/condition_test_eligibility.tsv'),sep='\t')
fwrite(st,file.path(root,'qc/trajectory_stability_summary.tsv'),sep='\t')
fwrite(gc,file.path(root,'tables/heldout_activity_correlations_by_animal.tsv'),sep='\t')
fwrite(activity,file.path(root,'tables/heldout_activity_association_tests.tsv'),sep='\t')
summary<-cond[,.(n_tests=.N,n_nominal=sum(p_permutation<.05),n_FDR=sum(q_BH<.05),best_q=min(q_BH),n_pass_sensitivities=sum(passes_tested_sensitivities)),by=.(region,model)]
fwrite(summary,file.path(root,'tables/condition_test_summary.tsv'),sep='\t')

samples<-rbindlist(samples_all);samples[,panel:=paste(ifelse(region=='PC','pPC','BLA'),lineage)]
samples[,behavior_group:=factor(behavior_group,levels=c('U_A','P_A','U_R','P_R'))]
colors<-c(U_A='#8299aa',P_A='#c98b53',U_R='#426b8a',P_R='#ad4438')
for(endpoint in c('mean_pseudotime','membership_fraction')) {
  p<-ggplot(samples,aes(behavior_group,.data[[endpoint]],color=behavior_group))+geom_point(position=position_jitter(width=.08,seed=20261110),size=2)+
    stat_summary(fun=mean,geom='point',shape=18,size=3,color='black')+facet_wrap(~panel,ncol=3)+
    scale_color_manual(values=colors)+theme_bw(base_size=10)+theme(legend.position='none')+
    labs(title=if(endpoint=='mean_pseudotime')'Animal-level positions along each trajectory' else 'Animal-level lineage membership',
      subtitle='One point per animal; diamonds are group means',x=NULL,y=if(endpoint=='mean_pseudotime')'Weighted mean pseudotime (0-1)' else 'Fractional lineage membership',
      caption='Progression tests require >=20 high-weight cells in every animal; eligibility is recorded for every lineage.')
  ggsave(file.path(root,'plots',paste0('animal_',endpoint,'.png')),p,width=10,height=max(5,ceiling(length(unique(samples$panel))/3)*2.6),dpi=170)
}
activity[,panel:=paste(ifelse(region=='PC','pPC','BLA'),lineage)]
activity[,label:=ifelse(is.na(q_BH),'nt',ifelse(q_BH<.05,'*',''))]
p<-ggplot(activity,aes(panel,gene,fill=median_partial_rho))+geom_tile(color='white')+geom_text(aes(label=label),size=5)+
  scale_fill_gradient2(low='#276686',mid='white',high='#b44835',midpoint=0,limits=c(-1,1),na.value='grey90')+
  theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())+
  labs(title='Held-out activity-gene associations',subtitle='Median of within-animal rank correlations adjusted for RNA depth and mitochondrial percentage',x=NULL,y=NULL,fill='Partial rho',
    caption='* BH FDR < 0.05 across tested gene/panel-lineage comparisons. nt: fewer than 8 informative animals.\nGene symbols were excluded from PCA. These are state associations, not evidence of temporal transitions.')
ggsave(file.path(root,'plots/heldout_activity_associations.png'),p,width=10,height=5.5,dpi=170)
print(summary);print(st);print(activity[!is.na(q_BH)][order(q_BH),.(region,lineage,gene,n_informative_animals,median_partial_rho,p_sign,q_BH,stable)])
writeLines(capture.output(sessionInfo()),file.path(root,'logs/statistics_sessionInfo.txt'))
