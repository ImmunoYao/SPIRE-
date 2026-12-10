options(stringsAsFactors=FALSE);library(data.table)
root <- Sys.getenv("SPIRE_ANALYSIS_ROOT", unset="")
work <- Sys.getenv("SPIRE_OUTPUT_ROOT", unset="")
run <- Sys.getenv("SPIRE_FROZEN_INPUT_DIR", unset="")
if (!nzchar(run) || !nzchar(work)) stop("Set SPIRE_FROZEN_INPUT_DIR and SPIRE_OUTPUT_ROOT")
out <- file.path(work, "R5_Downsampling_QC"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
canon<-function(x)fifelse(x=="GPI","GIA",x);B<-c("Macrophage","DC","T cell","FLS");cells<-fread(file.path(run,"generated_step1/harmonized_cell_level_AUCell.csv"));cells[,model_id:=canon(model_id)];p<-grep("^HALLMARK_",names(cells),value=TRUE)
cnt<-cells[model_id!="hsRA"&cell_type%in%B,.(n_cells=.N),by=.(model_id,source_id,sample_id,compartment=cell_type)];baselev<-cnt[,.(N_c=min(n_cells)),by=.(model_id,compartment)]
lev<-rbindlist(lapply(c(1,.75,.5),function(f){x<-copy(baselev);x[,fraction:=f];x[,target_n:=floor(N_c*f)];x[,status:=ifelse(target_n<20,"NOT_RUN_SMALL_N","RUN")];x}));fwrite(lev,file.path(out,"R5_cellcount_levels.csv"))
todo<-lev[status=="RUN"];seed<-CJ(row_id=seq_len(nrow(todo)),repeat_index=1:100);seed<-merge(seed,todo[,.(row_id=.I,model_id,compartment,fraction,target_n)],by="row_id");seed[,seed:=141500L+.I];fwrite(seed,file.path(out,"R5_seed_manifest.csv"))
raw<-fread(file.path(run,"generated_step1/model_equal_source_mean_AUCell.csv"));raw[,model_id:=canon(model_id)];h<-raw[model_id=="hsRA"&cell_type%in%B];hm<-list();for(ct in B){hm[[ct]]<-(as.numeric(h[cell_type==ct,..p])-colMeans(as.matrix(h[,..p])))/apply(as.matrix(h[,..p]),2,sd)}
res<-list();k<-1L
for(j in seq_len(nrow(todo))){m<-todo$model_id[j];ct<-todo$compartment[j];n<-todo$target_n[j];str<-cnt[model_id==m&compartment==ct];base<-raw[model_id==m&cell_type%in%B]
for(rr in 1:100){set.seed(141500L+(j-1L)*100L+rr);means<-list();for(i in seq_len(nrow(str))){x<-cells[model_id==m&source_id==str$source_id[i]&sample_id==str$sample_id[i]&cell_type==ct];means[[i]]<-colMeans(as.matrix(x[sample(.N,n),..p]))};ids<-split(seq_len(nrow(str)),str$source_id);src<-do.call(rbind,lapply(ids,function(ii)colMeans(do.call(rbind,means[ii]))));new<-colMeans(src);mat<-as.matrix(base[,..p]);mat[base$cell_type==ct,]<-new;z<-scale(mat);res[[k]]<-data.table(model_id=m,compartment=ct,N_c=todo$N_c[j],fraction=todo$fraction[j],target_n=n,repeat_index=rr,rho_matched=cor(z[base$cell_type==ct,],hm[[ct]],method="spearman"));k<-k+1L}} 
ans<-rbindlist(res);fwrite(ans,file.path(out,"R5_downsampling_qc.csv"));su<-ans[,.(n_repeats=.N,rho_min=min(rho_matched),rho_max=max(rho_matched),rho_median=median(rho_matched),rho_mean=mean(rho_matched)),by=.(model_id,compartment,N_c,fraction,target_n)];fwrite(su,file.path(out,"R5_summary_by_compartment.csv"));writeLines(c("# R5 interpretation","Monte Carlo repeats are computational stability replicates, not biological replicates. No P values, confidence intervals, or standard errors are reported."),file.path(out,"R5_interpretation.md"))
