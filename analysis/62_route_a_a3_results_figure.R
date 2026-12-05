#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
root <- normalizePath(getwd(), winslash='/', mustWork=TRUE)
in_dir <- file.path(root,'data','route_a_a3_cohort_platform_specificity_2026-11-24')
out_dir <- file.path(root,'artifacts','validation','route_a_a3_cohort_platform_specificity_2026-11-24')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
m <- fread(file.path(in_dir,'A3_program_cohort_metrics.csv'))
l <- fread(file.path(in_dir,'A3_leave_one_cohort_out.csv'))
d <- fread(file.path(in_dir,'A3_AD_disease_context_metrics.csv'))
stopifnot(nrow(m)==6L, nrow(l)==7L, nrow(d)==3L)
cohort_levels <- c('GSE14905','GSE41664','GSE201827','GSE6710','GSE154200','GSE121212')
m[,cohort:=factor(cohort,levels=rev(cohort_levels))]
m[,status_label:=factor(status,levels=c('supported','uncertain','not_supported','not_evaluable_auc_ceiling'),labels=c('Supported','Uncertain','Not supported','AUC ceiling'))]
status_shape <- c('Supported'=16,'Uncertain'=17,'Not supported'=15,'AUC ceiling'=4)
platform_col <- c('GPL570'='#0072B2','GPL96'='#009E73','RNA-seq'='#D55E00')
pA <- ggplot(m,aes(x=delta_auc,y=cohort,color=platform))+
  geom_vline(xintercept=0,linewidth=.35,color='#777777')+
  geom_vline(xintercept=.03,linewidth=.55,linetype='dashed',color='#B2182B')+
  geom_errorbar(aes(xmin=delta_auc_ci_low,xmax=delta_auc_ci_high),orientation='y',width=.18,linewidth=.65)+
  geom_point(aes(shape=status_label),size=3,stroke=.85)+
  scale_color_manual(values=platform_col,drop=FALSE)+
  scale_shape_manual(values=status_shape,drop=FALSE)+
  scale_x_continuous(limits=c(-.03,.60),breaks=seq(0,.5,.1),labels=function(x)sprintf('%.1f',x),expand=c(0,0))+
  labs(title='A  Psoriasis cohorts by platform',x='Delta AUC with 95% patient bootstrap CI',y=NULL,color='Platform',shape='Frozen status')+
  theme_classic(base_family='Arial',base_size=9.2)+
  theme(plot.title=element_text(face='bold',size=11),legend.position='bottom',legend.box='vertical',legend.title=element_text(size=8),legend.text=element_text(size=7.7),legend.key.height=unit(.32,'cm'),panel.grid.major.x=element_line(color='#E5E5E5',linewidth=.3),axis.text=element_text(color='#1A1A1A'),plot.margin=margin(6,8,4,6))
l[,removed_cohort:=factor(removed_cohort,levels=c('none',rev(cohort_levels)))]
l[,supported_label:=paste0(supported,' / ',uncertain,' / ',not_supported,' / ',not_evaluable)]
l[,change_label:=ifelse(removed_cohort=='none','Reference',sprintf('%+.3f',delta_from_full))]
l[,label_x:=weightedDelta]
l[removed_cohort=='GSE154200',label_x:=weightedDelta-0.007]
l[removed_cohort %in% c('GSE14905','GSE41664'),label_x:=weightedDelta-0.004]
l[,panel_b_label:=ifelse(removed_cohort=='none','Reference',sprintf('%+.3f',delta_from_full))]
l[removed_cohort=='GSE154200',panel_b_label:='']
l[,panel_b_row:=seq_len(.N)]
l[removed_cohort=='GSE14905',panel_b_label_y:=weightedDelta+0.0045]
l[removed_cohort=='GSE41664',panel_b_label_y:=weightedDelta-0.0045]
l[removed_cohort=='GSE201827',panel_b_label_y:=weightedDelta]
l[removed_cohort=='GSE6710',panel_b_label_y:=weightedDelta]
l[removed_cohort=='GSE121212',panel_b_label_y:=weightedDelta]
l[removed_cohort=='none',panel_b_label_y:=weightedDelta]
pB <- ggplot(l,aes(x=removed_cohort,y=weightedDelta))+
  geom_hline(yintercept=l[removed_cohort=='none',weightedDelta],linewidth=.45,linetype='dotted',color='#777777')+
  geom_segment(aes(xend=removed_cohort,yend=l[removed_cohort=='none',weightedDelta]),color='#BDBDBD',linewidth=.5)+
  geom_text(aes(x=removed_cohort,y=.052,label=change_label),hjust=0,size=2.75,color='#333333')+
  geom_point(aes(color=supported),size=3)+
  scale_color_gradient(low='#9ECAE1',high='#08519C',name='Supported cohorts remaining')+
  scale_y_continuous(limits=c(.05,.165),breaks=seq(.06,.16,.02),labels=function(x)sprintf('%.2f',x),expand=c(0,0))+
  coord_flip()+
  labs(title='B  Leave-one-cohort-out descriptive influence',x='Removed cohort',y='Patient-weighted cohort Delta AUC')+
  theme_classic(base_family='Arial',base_size=9.2)+
  theme(plot.title=element_text(face='bold',size=11),legend.position='bottom',legend.title=element_text(size=8),legend.text=element_text(size=7.7),plot.margin=margin(6,8,4,22))
d[,analysis_set:=factor(analysis_set,levels=c('AD_all_complete_pairs','AD_acute_sensitivity','GSE121212_PSO_reference'),labels=c('AD all (27)','AD acute (21)','PSO reference (27)'))]
d[,status_label:=factor(status,levels=c('supported','uncertain','not_supported','not_evaluable_auc_ceiling'),labels=c('Supported','Uncertain','Not supported','AUC ceiling'))]
pC <- ggplot(d,aes(x=delta_auc,y=analysis_set,color=analysis_set))+
  geom_vline(xintercept=0,linewidth=.35,color='#777777')+
  geom_vline(xintercept=.03,linewidth=.55,linetype='dashed',color='#B2182B')+
  geom_errorbar(aes(xmin=delta_auc_ci_low,xmax=delta_auc_ci_high),orientation='y',width=.18,linewidth=.65)+
  geom_point(aes(shape=status_label),size=3,stroke=.85)+
  scale_color_manual(values=c('AD all (27)'='#CC79A7','AD acute (21)'='#E69F00','PSO reference (27)'='#0072B2'),guide='none')+
  scale_shape_manual(values=status_shape,drop=FALSE,name='Frozen status')+
  scale_x_continuous(limits=c(-.04,.15),breaks=seq(0,.15,.05),labels=function(x)sprintf('%.2f',x),expand=c(0,0))+
  labs(title='C  Disease-context matrix',x='Delta AUC with 95% patient bootstrap CI',y=NULL)+
  theme_classic(base_family='Arial',base_size=9.2)+
  theme(plot.title=element_text(face='bold',size=11),legend.position='bottom',legend.title=element_text(size=8),legend.text=element_text(size=7.7),legend.key.height=unit(.32,'cm'),panel.grid.major.x=element_line(color='#E5E5E5',linewidth=.3),axis.text=element_text(color='#1A1A1A'),plot.margin=margin(6,8,4,6))
fig <- pA / (pB | pC) + plot_layout(heights=c(1.15,1))
fig <- fig + plot_annotation(caption='LOO-patient nonnegative ridge logistic models (lambda = 1); 2,000 patient bootstrap replicates; support requires lower 95% CI >= 0.03.\nGSE6710 is an AUC ceiling, not a negative result. AD and psoriasis predictions are reported separately and never pooled.',theme=theme(plot.caption=element_text(family='Arial',size=6.8,color='#4D4D4D',hjust=0,lineheight=1.08)))
source <- rbind(
  data.table(panel='A',analysis_set=as.character(m$cohort),cohort=as.character(m$cohort),platform=m$platform,patients=m$pairs,samples=m$samples,estimate=m$delta_auc,ci_low=m$delta_auc_ci_low,ci_high=m$delta_auc_ci_high,status=m$status),
  data.table(panel='B',analysis_set=as.character(l$removed_cohort),cohort=as.character(l$removed_cohort),platform='',patients=l$validPairs,samples=NA_integer_,estimate=l$weightedDelta,ci_low=NA_real_,ci_high=NA_real_,status=paste0('supported=',l$supported,';uncertain=',l$uncertain,';not_supported=',l$not_supported,';not_evaluable=',l$not_evaluable)),
  data.table(panel='C',analysis_set=as.character(d$analysis_set),cohort=as.character(d$analysis_set),platform='',patients=d$patients,samples=d$samples,estimate=d$delta_auc,ci_low=d$delta_auc_ci_low,ci_high=d$delta_auc_ci_high,status=d$status))
fwrite(source,file.path(out_dir,'Figure_A3_source_data.csv'))
png_file <- file.path(out_dir,'Figure_A3_cohort_platform_specificity.png')
pdf_file <- file.path(out_dir,'Figure_A3_cohort_platform_specificity.pdf')
ggsave(png_file,fig,width=11.2,height=8.2,dpi=300,bg='white')
ggsave(pdf_file,fig,width=11.2,height=8.2,device=cairo_pdf,bg='white')
stopifnot(file.exists(png_file),file.exists(pdf_file),file.info(png_file)$size>50000,file.info(pdf_file)$size>5000)
cat('Created',png_file,'
Created',pdf_file,'
')
