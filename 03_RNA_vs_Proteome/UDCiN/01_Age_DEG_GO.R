# HC15 UDC-iN age-dependent RNA-seq
options(error=NULL)
set.seed(123)
cran <- c('readxl','readr','dplyr','ggplot2','ggrepel','statmod')
bioc <- c('edgeR','limma','clusterProfiler','org.Hs.eg.db','AnnotationDbi')
for(p in cran) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
for(p in bioc) if(!requireNamespace(p,quietly=TRUE)) BiocManager::install(p,ask=FALSE,update=FALSE)
suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(org.Hs.eg.db)})
# Run from this analysis directory, or override paths via environment variables.
input_dir <- path.expand(Sys.getenv("INPUT_DIR", unset = "data"))
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
counts_path <- path.expand(Sys.getenv("COUNT_FILE", unset = file.path(input_dir, "RNAseq_gene_count_matrix_HC15_UDCiN_Age.csv")))
meta_path <- path.expand(Sys.getenv("METADATA_FILE", unset = file.path(input_dir, "RNA-seq_Donor information.xlsx")))
for (f in c(counts_path, meta_path)) if (!file.exists(f)) stop("Missing input: ", f)
root <- file.path(results_dir, "01_Age_DEG_GO")
ensure_dir <- function(path){dir.create(path,recursive=TRUE,showWarnings=FALSE);if(!dir.exists(path)||file.access(path,2)!=0L) stop('Cannot write to: ',path)}
ensure_dir(root)
write_csv <- function(x,name){ensure_dir(root);utils::write.csv(x,file.path(root,name),row.names=FALSE,na='')}
write_text <- function(x,name){ensure_dir(root);writeLines(x,file.path(root,name))}
fdr_cutoff <- .05; go_fdr_cutoff <- .05; min_count <- 10L; min_samples <- 3L; top_n <- 10L; label_n <- 8L
shared <- c('HC_1','HC_3','HC_4','HC_6','HC_12','HC_13','HC_16','HC_17','HC_14','HC_11')
m0 <- as.data.frame(readxl::read_excel(meta_path))
required <- c('FASTQ name','Donor ID','Sex','Age','Condition','Cell type','Batch')
if(!all(required %in% names(m0))) stop('Missing metadata columns')
meta_original <- m0 %>% dplyr::transmute(Sample=trimws(as.character(`FASTQ name`)),Donor=trimws(as.character(`Donor ID`)),Sex=trimws(as.character(Sex)),Age=as.numeric(Age),Dx=trimws(as.character(Condition)),CellType=trimws(as.character(`Cell type`)),Batch=trimws(as.character(Batch))) %>% dplyr::filter(Dx=='HC',Donor %in% shared,CellType=='UDC-iN') %>% dplyr::arrange(Age,Donor)
stopifnot(nrow(meta_original)==10L,base::setequal(meta_original$Donor,shared),!anyNA(meta_original),all(nzchar(meta_original$Batch)),length(unique(meta_original$Batch))==1L)
meta_original$Source <- 'Original'
# Additional samples use study-specific sample IDs; count-matrix headers must match exactly.
extra <- data.frame(Sample=c('UDCiN_HC_7_1','UDCiN_HC_8_1','UDCiN_HC_9_1','UDCiN_HC_10_1','HC_2_1'),Donor=c('HC_7','HC_8','HC_9','HC_10','HC_2'),Sex=c('Male','Female','Male','Male','Female'),Age=c(18,28,19,20,12),Dx='HC',CellType='UDC-iN',Batch=c('1','1','1','1','Unknown'),Source=c(rep('Additional',4),'counts_full_FASTQ'))
meta <- rbind(meta_original,extra) %>% dplyr::arrange(Age,Donor)
rownames(meta)<-NULL
stopifnot(nrow(meta)==15L,!anyDuplicated(meta$Donor),!anyDuplicated(meta$Sample),all(meta$Dx=='HC'),all(meta$CellType=='UDC-iN'),!'HC_5' %in% meta$Donor,!anyNA(meta),all(is.finite(meta$Age)),all(meta$Sex %in% c('Female','Male')))
meta$Sex <- factor(meta$Sex,levels=c('Female','Male'))
stopifnot(length(unique(meta$Sex))==2L)
meta$Age10 <- (meta$Age-mean(meta$Age))/10
write_csv(meta,'HC_Included_Samples.csv')
raw <- readr::read_csv(counts_path,show_col_types=FALSE,name_repair='minimal')
stopifnot('Gene' %in% names(raw),!anyDuplicated(names(raw)))
raw$Gene <- trimws(as.character(raw$Gene))
stopifnot(!anyNA(raw$Gene),all(nzchar(raw$Gene)),!anyDuplicated(raw$Gene),base::setequal(setdiff(names(raw),'Gene'),meta$Sample))
mat <- as.matrix(raw[,meta$Sample,drop=FALSE]);storage.mode(mat)<-'numeric';rownames(mat)<-raw$Gene
stopifnot(nrow(mat)==77078L,ncol(mat)==15L,identical(colnames(mat),meta$Sample),all(is.finite(mat)),all(mat>=0),all(abs(mat-round(mat))<1e-7),all(colSums(mat)>0))
design <- model.matrix(~ Age10 + Sex,data=meta);rownames(design)<-meta$Sample
stopifnot(qr(design)$rank==ncol(design),nrow(design)-ncol(design)>=2L)
write_csv(data.frame(Sample=meta$Sample,design,check.names=FALSE),'Design_Matrix.csv')
n_expressed_samples <- rowSums(mat>=min_count)
keep <- n_expressed_samples>=min_samples
write_csv(data.frame(Metric=c('Genes_before_filtering','Genes_after_filtering','Genes_excluded','Minimum_raw_count','Minimum_samples'),Value=c(nrow(mat),sum(keep),sum(!keep),min_count,min_samples)),'Filtering_Summary.csv')
write_csv(data.frame(Gene=rownames(mat),Samples_Count_GE10=n_expressed_samples,Retained=keep),'Gene_Filtering_Status.csv')
stopifnot(sum(keep)>=100L)
dge <- edgeR::DGEList(counts=mat)
dge <- dge[keep,,keep.lib.sizes=FALSE]
stopifnot(all(dge$samples$lib.size>0))
dge <- edgeR::calcNormFactors(dge,method='TMM')
write_csv(data.frame(Sample=rownames(dge$samples),dge$samples,check.names=FALSE),'TMM_Normalization_Factors.csv')
v <- limma::voom(dge,design,plot=FALSE)
fit <- limma::eBayes(limma::lmFit(v,design),trend=FALSE,robust=FALSE)
all_genes <- rownames(dge)
valid_symbols <- base::intersect(all_genes,AnnotationDbi::keys(org.Hs.eg.db,keytype='SYMBOL'))
stopifnot(length(valid_symbols)>0L)
ids_map <- AnnotationDbi::mapIds(org.Hs.eg.db,keys=valid_symbols,column='ENTREZID',keytype='SYMBOL',multiVals='first')
annotation <- data.frame(Gene=all_genes,ENTREZID=unname(as.character(ids_map[all_genes])))
write_csv(annotation,'Gene_Annotation.csv')
res <- limma::topTable(fit,coef='Age10',number=Inf,sort.by='none',adjust.method='BH')
res$Gene <- rownames(res)
res <- dplyr::left_join(res,annotation,by='Gene');res<-res[match(all_genes,res$Gene),,drop=FALSE]
res$Regulation <- dplyr::case_when(is.finite(res$adj.P.Val)&is.finite(res$logFC)&res$adj.P.Val<fdr_cutoff&res$logFC>0 ~ 'UP',is.finite(res$adj.P.Val)&is.finite(res$logFC)&res$adj.P.Val<fdr_cutoff&res$logFC<0 ~ 'DOWN',TRUE ~ 'NS')
res$negLog10Padj <- -log10(pmax(res$adj.P.Val,.Machine$double.xmin))
res <- res %>% dplyr::select(Gene,ENTREZID,logFC,AveExpr,t,P.Value,adj.P.Val,B,Regulation,negLog10Padj)
deg_all <- res %>% dplyr::filter(Regulation!='NS') %>% dplyr::arrange(adj.P.Val,dplyr::desc(abs(logFC)))
deg_up <- deg_all %>% dplyr::filter(Regulation=='UP');deg_down <- deg_all %>% dplyr::filter(Regulation=='DOWN')
write_csv(res,'All_Genes.csv');write_csv(deg_up,'UP_Genes.csv');write_csv(deg_down,'DOWN_Genes.csv');write_csv(deg_all,'All_Significant_Genes.csv')
# Volcano: black labels near points; no change to selection or statistics
vol <- res %>% dplyr::filter(is.finite(logFC),is.finite(negLog10Padj))
stopifnot(nrow(vol)>0L)
lab <- vol %>% dplyr::filter(Regulation!='NS') %>% dplyr::group_by(Regulation) %>% dplyr::arrange(adj.P.Val,dplyr::desc(abs(logFC)),.by_group=TRUE) %>% dplyr::slice_head(n=label_n) %>% dplyr::ungroup()
write_csv(lab,'Volcano_Labeled_Genes.csv')
xmax <- max(.5,ceiling(max(abs(vol$logFC))*2)/2)
ymax <- max(max(vol$negLog10Padj),-log10(fdr_cutoff))
p_volcano <- ggplot(vol,aes(logFC,negLog10Padj))+
 geom_point(data=dplyr::filter(vol,Regulation=='NS'),color='#C9CDD1',size=.85,alpha=.4)+
 geom_point(data=dplyr::filter(vol,Regulation!='NS'),aes(color=Regulation),size=1.15,alpha=.8)+
 geom_vline(xintercept=0,linetype='dashed',linewidth=.35,color='grey55')+
 geom_hline(yintercept=-log10(fdr_cutoff),linetype='dashed',linewidth=.35,color='grey55')+
 ggrepel::geom_text_repel(data=lab,aes(label=Gene),color='black',size=3.6,box.padding=.5,point.padding=.25,nudge_y=ymax*.045,force=2,force_pull=1,max.overlaps=Inf,max.iter=100000,max.time=20,min.segment.length=0,segment.color='grey65',segment.size=.25,seed=123,show.legend=FALSE)+
 scale_color_manual(values=c(UP='#CC6859',DOWN='#3C78A6',NS='#C9CDD1'))+
 scale_x_continuous(limits=c(-xmax*1.12,xmax*1.12),expand=expansion(mult=.03))+
 scale_y_continuous(limits=c(0,ymax*1.25),expand=expansion(mult=c(.02,.02)))+
 labs(title='UDC-iN',x=expression(log[2]~'expression change per 10 years'),y=expression(-log[10]*'(adjusted '~italic(P)*')'))+
 theme_classic(base_size=12)+theme(plot.title=element_text(size=16,face='bold',color='black'),axis.title=element_text(size=14,color='black'),axis.text=element_text(size=12,color='black'),axis.line=element_line(linewidth=.55),axis.ticks=element_line(linewidth=.45),legend.position='none',plot.margin=margin(20,25,20,25))
ensure_dir(root)
ggsave(file.path(root,'Volcano_UDCiN_Age.png'),p_volcano,width=11,height=7.5,units='in',dpi=600,bg='white')
ggsave(file.path(root,'Volcano_UDCiN_Age.pdf'),p_volcano,width=11,height=7.5,units='in',device='pdf',bg='white')
if (interactive()) print(p_volcano)
# GO BP ORA: CSV only
valid_res <- res %>% dplyr::filter(is.finite(adj.P.Val),!is.na(ENTREZID),nzchar(ENTREZID))
universe <- unique(valid_res$ENTREZID)
write_csv(data.frame(ENTREZID=universe),'GO_Background_Universe.csv')
go_summary <- list()
for(direction in c('UP','DOWN')){
 selected_ids <- base::intersect(unique(valid_res$ENTREZID[valid_res$Regulation==direction]),universe)
 all_go <- data.frame(ID=character(),Description=character(),GeneRatio=character(),BgRatio=character(),pvalue=numeric(),p.adjust=numeric(),qvalue=numeric(),geneID=character(),Count=integer(),NegLog10Padj=numeric())
 if(length(selected_ids)>=5L){
 eg <- clusterProfiler::enrichGO(gene=selected_ids,universe=universe,OrgDb=org.Hs.eg.db,keyType='ENTREZID',ont='BP',pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500,readable=TRUE)
 if(!is.null(eg)){tmp<-as.data.frame(eg);if(nrow(tmp)>0L) all_go<-tmp %>% dplyr::arrange(p.adjust,dplyr::desc(Count),ID) %>% dplyr::mutate(NegLog10Padj=-log10(pmax(p.adjust,.Machine$double.xmin)))}
 }
 sig <- all_go %>% dplyr::filter(is.finite(p.adjust),p.adjust<go_fdr_cutoff)
 top <- sig %>% dplyr::slice_head(n=top_n)
 write_csv(all_go,paste0('GO_BP_',direction,'_All.csv'));write_csv(sig,paste0('GO_BP_',direction,'_Significant.csv'));write_csv(top,paste0('GO_BP_',direction,'_Top10.csv'))
 go_summary[[direction]]<-data.frame(Direction=direction,Input_Genes=length(selected_ids),Background_Genes=length(universe),GO_All=nrow(all_go),GO_Significant=nrow(sig))
}
write_csv(dplyr::bind_rows(go_summary),'GO_Analysis_Summary.csv')
summary_df <- data.frame(Contrast='UDCiN_Age',N_Donors=nrow(meta),N_Samples=ncol(mat),Age_Min=min(meta$Age),Age_Max=max(meta$Age),Age_Mean=mean(meta$Age),Genes_Before_Filtering=nrow(mat),Genes_After_Filtering=sum(keep),Genes_Excluded=sum(!keep),Genes_With_Valid_Adjusted_P=sum(is.finite(res$adj.P.Val)),UP=nrow(deg_up),DOWN=nrow(deg_down),FDR005=nrow(deg_all),GO_Background_Genes=length(universe),GO_UP_Significant=go_summary[['UP']]$GO_Significant,GO_DOWN_Significant=go_summary[['DOWN']]$GO_Significant)
write_csv(summary_df,'Analysis_Summary.csv')
write_text(c(paste('Count matrix:',counts_path),paste('Metadata:',meta_path),'HC15 UDC-iN; prespecified 15 HC donors included','Raw count >=10 in >=3 samples; no filterByExpr','TMM after filtering; voom; limma; ~ Age10 + Sex','Age10 centered per decade; eBayes trend=FALSE robust=FALSE','No batch adjustment; possible age/source confounding; no duplicateCorrelation','BH adjusted P <0.05; no absolute logFC cutoff','GO BP ORA; SYMBOL to ENTREZID first; tested mapped universe; UP/DOWN separately; minimum 5 input genes; minGSSize=10; maxGSSize=500; pvalueCutoff=1; qvalueCutoff=1; BH adjusted P <0.05; CSV only','Volcano: black labels near points; top 8 per direction; PNG 600 dpi and PDF; seed=123'),'Analysis_Settings.txt')
write_text(capture.output(sessionInfo()),'R_SessionInfo.txt')
expected <- c('HC_Included_Samples.csv','Design_Matrix.csv','Filtering_Summary.csv','Gene_Filtering_Status.csv','TMM_Normalization_Factors.csv','Gene_Annotation.csv','All_Genes.csv','UP_Genes.csv','DOWN_Genes.csv','All_Significant_Genes.csv','Volcano_Labeled_Genes.csv','Volcano_UDCiN_Age.png','Volcano_UDCiN_Age.pdf','GO_Background_Universe.csv',paste0('GO_BP_',rep(c('UP','DOWN'),each=3),'_',rep(c('All','Significant','Top10'),2),'.csv'),'GO_Analysis_Summary.csv','Analysis_Summary.csv','Analysis_Settings.txt','R_SessionInfo.txt')
check <- data.frame(File=expected,Exists=file.exists(file.path(root,expected)))
write_csv(check,'Output_File_Check.csv');stopifnot(all(check$Exists))
print(summary_df);cat('\nCompleted: ',root,'\n')