options(stringsAsFactors=FALSE);library(data.table)
root <- Sys.getenv("SPIRE_ANALYSIS_ROOT", unset="")
work <- Sys.getenv("SPIRE_OUTPUT_ROOT", unset="")
run <- Sys.getenv("SPIRE_FROZEN_INPUT_DIR", unset="")
if (!nzchar(run) || !nzchar(work)) stop("Set SPIRE_FROZEN_INPUT_DIR and SPIRE_OUTPUT_ROOT")
out <- file.path(work, "R3_Sample_Dispersion"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
canon<-function(x)fifelse(x=="GPI","GIA",x); B<-c("Macrophage","DC","T cell","FLS")
samp<-fread(file.path(run,"generated_step1/sample_level_mean_AUCell.csv"));samp[,model_id:=canon(model_id)];raw<-fread(file.path(run,"generated_step1/model_equal_source_mean_AUCell.csv"));raw[,model_id:=canon(model_id)];p<-grep("^HALLMARK_",names(raw),value=TRUE)
# fixed R1-B center/scale from model-level profiles
pars<-rbindlist(lapply(unique(raw$model_id),function(m){x<-raw[model_id==m&cell_type%in%B];data.table(model_id=m,pathway=p,center=colMeans(as.matrix(x[,..p])),scale=apply(as.matrix(x[,..p]),2,sd))}))
human<-raw[model_id=="hsRA"&cell_type%in%B]; hm<-list();for(ct in B){v<-(as.numeric(human[cell_type==ct,..p])-pars[model_id=="hsRA",center])/pars[model_id=="hsRA",scale];hm[[ct]]<-v}
ans<-list();k<-1L
for(m in setdiff(unique(samp$model_id),"hsRA")){for(ct in B){ss<-samp[model_id==m&cell_type==ct];if(!nrow(ss))next;pa<-pars[model_id==m];for(i in seq_len(nrow(ss))){v<-(as.numeric(ss[i,..p])-pa$center)/pa$scale;ans[[k]]<-data.table(model_id=m,source_id=ss$source_id[i],sample_id=ss$sample_id[i],compartment=ct,rho_to_fixed_human=cor(v,hm[[ct]],method="spearman"));k<-k+1L}}}
a<-rbindlist(ans);fwrite(a,file.path(out,"R3_sample_level_correlations.csv"))
r1<-fread(file.path(work,"R1_Unified_Background/R1_matched_correlations.csv"))[background_variant=="B"];setnames(r1,c("human_compartment","spearman_rho"),c("compartment","rho_model_level"))
su<-a[,.(n_biological_samples=.N,rho_min=min(rho_to_fixed_human),rho_max=max(rho_to_fixed_human),rho_median_if_n_ge_3=ifelse(.N>=3,median(rho_to_fixed_human),NA_real_),dispersion_estimable=.N>=2,coverage_note=ifelse(.N==1,"n=1; dispersion_estimable=FALSE","observed sample dispersion")),by=.(model_id,source_id,compartment)];su<-merge(su,r1[,.(model_id,compartment,rho_model_level)],by=c("model_id","compartment"),all.x=TRUE);setcolorder(su,c("model_id","source_id","compartment","n_biological_samples","rho_model_level","rho_min","rho_max","rho_median_if_n_ge_3","dispersion_estimable","coverage_note"));fwrite(su,file.path(out,"R3_sample_dispersion_summary.csv"))
writeLines(c("# R3 interpretation","Each rho is an observed biological or pooled-biological sample correlation to the fixed human R1-B reference. Fixed model-level centers/scales were applied; samples were not independently re-z-scored. Ranges are observed sample dispersion, not confidence intervals or standard errors."),file.path(out,"R3_interpretation.md"))
