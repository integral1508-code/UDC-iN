# UDC-iN common HC9 RNA–protein age slopes: GO CC primary and RPL/RPS sensitivity; mean bars
# Original proteomics age slopes / FDR are NEVER recalculated.
# Input: paired RNA counts, sample metadata, and saved proteomics age-model results.
cran <- c('readxl','readr','dplyr','tidyr','ggplot2','statmod')
bioc <- c('edgeR','limma','org.Hs.eg.db','GO.db','AnnotationDbi')
for(p in cran) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
for(p in bioc) if(!requireNamespace(p,quietly=TRUE)) BiocManager::install(p,ask=FALSE,update=FALSE)
suppressPackageStartupMessages({library(ggplot2);library(limma);library(edgeR)})
set.seed(123)
# Run from this analysis directory, or override paths via environment variables.
input_dir <- path.expand(Sys.getenv("INPUT_DIR", unset = "data"))
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
counts_path <- path.expand(Sys.getenv("COUNT_FILE", unset = file.path(input_dir, "RNAseq_gene_count_matrix_22samples_GEO(1).csv")))
meta_path <- path.expand(Sys.getenv("METADATA_FILE", unset = file.path(input_dir, "RNA-seq_Donor information(6).xlsx")))
for (f in c(counts_path, meta_path)) if (!file.exists(f)) stop("Missing input: ", f)
# By default, use the sibling 02_Proteomics directory in the repository.
root <- path.expand(Sys.getenv(
  "PROTEOMICS_RESULTS_DIR",
  unset = file.path("..", "..", "02_Proteomics", "Age_dependent", "results", "01_Age_DEP_GO")
))
out <- file.path(results_dir, "02_RNA_Protein_Discordance")
outdir <- out
dir.create(out,recursive=TRUE,showWarnings=FALSE)
writecsv <- function(x,name) utils::write.csv(x,file.path(out,name),row.names=FALSE,na='')
saveplot <- function(p,name,w,h){ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,bg='white');ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=600,bg='white')}
fmt_p <- function(p)if(!is.finite(p)) 'NA' else if(p<.001)format(p,scientific=TRUE,digits=2)else sprintf('%.3f',p)
shared <- c('Control-1','Control-4','Control-5','Control-8','EK-0124','TMGH-6','TMGH-32','EK-0166','EK-0029')
m0 <- as.data.frame(readxl::read_excel(meta_path))
req <- c('FASTQ name','Donor ID','Sex','Age','Condition','Cell type','Batch')
if(!all(req %in% names(m0)))stop('Missing metadata columns: ',paste(setdiff(req,names(m0)),collapse=', '))
meta <- dplyr::transmute(m0,Sample=as.character(`FASTQ name`),Donor=as.character(`Donor ID`),Sex=as.character(Sex),Age=as.numeric(Age),Dx=as.character(Condition),CellType=as.character(`Cell type`),Batch=as.character(Batch))
meta <- dplyr::arrange(dplyr::filter(meta,Dx=='HC',Donor %in% shared,CellType %in% c('UDC','UDC-iN')),Age,Donor,CellType)
if(nrow(meta)!=18||length(unique(meta$Donor))!=9||!all(table(meta$Donor,meta$CellType)==1))stop('Expected 9 matched adult HC donor pairs')
if(length(unique(meta$Batch))!=1)stop('RNA Batch is not constant; review design')
meta$CellType <- factor(meta$CellType,levels=c('UDC','UDC-iN'))
meta$Sex <- factor(meta$Sex)
meta$Age10 <- (meta$Age-mean(unique(meta[,c('Donor','Age')])$Age))/10
writecsv(meta,'Included_RNA_Samples.csv')
# Original code prespecifies nine shared RNA donors. Check protein metadata
# by age and sex when identifiers differ; this is a consistency check, not proof of identity.
provenance <- file.path(root,'HC_Included_Samples.csv')
if(!file.exists(provenance)) stop('Missing original proteome HC_Included_Samples.csv')
pm <- read.csv(provenance,check.names=FALSE,colClasses='character')
if(!all(c('Donor','CellType','Sex','Age_map') %in% names(pm))) stop('Missing protein donor metadata columns')
if(nrow(pm)!=18 || length(unique(pm$Donor))!=9 || !all(table(pm$Donor,pm$CellType)==1)) stop('Original proteome is not 9 paired donors')
rm <- unique(data.frame(RNADonor=meta$Donor,Age=meta$Age,Sex=tolower(trimws(as.character(meta$Sex)))))
pp <- unique(data.frame(ProteinDonor=pm$Donor,Age=as.numeric(pm$Age_map),Sex=tolower(trimws(pm$Sex))))
if(nrow(rm)!=9 || nrow(pp)!=9 || anyNA(rm) || anyNA(pp) || anyDuplicated(rm$RNADonor) || anyDuplicated(pp$ProteinDonor)) stop('Inconsistent donor metadata')
cross <- path.expand(Sys.getenv("CROSSWALK_FILE", unset = file.path(input_dir, "CommonHC9_Donor_Crosswalk.csv")))
if(file.exists(cross)) {
  cw <- read.csv(cross,colClasses='character')
  method <- 'User supplied crosswalk'
} else if(setequal(rm$RNADonor,pp$ProteinDonor)) {
  cw <- data.frame(ProteinDonor=pp$ProteinDonor,RNADonor=pp$ProteinDonor)
  method <- 'Identical donor IDs'
} else {
  if(anyDuplicated(rm[,c('Age','Sex')]) || anyDuplicated(pp[,c('Age','Sex')])) stop('Ambiguous age/sex matching; supply verified donor crosswalk')
  cw <- merge(pp,rm,by=c('Age','Sex'))[,c('ProteinDonor','RNADonor')]
  method <- 'Original prespecified HC9; inferred unique age/sex match (identity not independently verified)'
}
if(!all(c('ProteinDonor','RNADonor') %in% names(cw)) || nrow(cw)!=9 || anyDuplicated(cw$ProteinDonor) || anyDuplicated(cw$RNADonor) || !setequal(cw$ProteinDonor,pp$ProteinDonor) || !setequal(cw$RNADonor,rm$RNADonor)) stop('Donor matching incomplete; review metadata')
check <- merge(merge(cw,rm,by='RNADonor'),pp,by='ProteinDonor',suffixes=c('_RNA','_Protein'))
if(nrow(check)!=9 || anyNA(check) || any(check$Age_RNA!=check$Age_Protein) || any(check$Sex_RNA!=check$Sex_Protein)) stop('Donor age/sex mismatch')
check$Match_Method <- method
writecsv(check,'Verified_Common_Donors.csv')
print(check)
if(grepl('inferred',method)) warning('Donor identity inferred from original HC9 list and unique age/sex matches; confirm against original donor records before publication.')
raw <- readr::read_csv(counts_path,show_col_types=FALSE,name_repair='minimal')
if(!all(c('Gene',meta$Sample) %in% names(raw)))stop('Count matrix lacks required samples')
ids <- trimws(as.character(raw$Gene));ok <- !is.na(ids)&nzchar(ids)
mat <- as.matrix(raw[ok,meta$Sample,drop=FALSE]);storage.mode(mat)<-'numeric'
if(any(!is.finite(mat))||any(mat<0)||any(abs(mat-round(mat))>1e-7))stop('Counts must be nonnegative integers')
mat <- rowsum(mat,group=ids[ok],reorder=FALSE)
dge <- edgeR::DGEList(counts=mat)
keep <- edgeR::filterByExpr(dge,group=meta$CellType)
dge <- edgeR::calcNormFactors(dge[keep,,keep.lib.sizes=FALSE],method='TMM')
design <- model.matrix(~Age10*CellType+Sex,data=meta)
if(qr(design)$rank!=ncol(design))stop('RNA design rank deficient')
v0 <- limma::voom(dge,design,plot=FALSE)
dc0 <- limma::duplicateCorrelation(v0,design,block=meta$Donor)
v <- limma::voom(dge,design,plot=FALSE,block=meta$Donor,correlation=dc0$consensus.correlation)
dc <- limma::duplicateCorrelation(v,design,block=meta$Donor)
fit <- limma::lmFit(v,design,block=meta$Donor,correlation=dc$consensus.correlation)
inter <- grep('^Age10:CellType',colnames(design),value=TRUE)
if(length(inter)!=1)stop('RNA interaction term missing')
cm <- matrix(0,ncol(design),3,dimnames=list(colnames(design),c('UDC_Age','UDCiN_Age','Interaction')))
cm['Age10','UDC_Age'] <- 1
cm[c('Age10',inter),'UDCiN_Age'] <- 1
cm[inter,'Interaction'] <- 1
fit <- limma::eBayes(limma::contrasts.fit(fit,cm),trend=FALSE)
rna <- dplyr::bind_rows(lapply(colnames(cm),function(nm){z<-limma::topTable(fit,coef=nm,number=Inf,sort.by='none',adjust.method='BH');data.frame(Gene=rownames(z),Contrast=nm,RNA_Slope=z$logFC,RNA_P=z$P.Value,RNA_FDR=z$adj.P.Val)}))
writecsv(rna,'RNA_Age_Slopes_All.csv')
getprotein <- function(nm){f<-file.path(root,nm,'All_Proteins.csv');if(!file.exists(f))stop('Missing original proteomics: ',f);z<-readr::read_csv(f,show_col_types=FALSE);req<-c('ProteinID','SYMBOL','Accession','logFC','P.Value','adj.P.Val');if(!all(req %in% names(z)))stop('Missing protein result columns');dplyr::transmute(z,Gene=trimws(as.character(SYMBOL)),ProteinID=as.character(ProteinID),Accession=as.character(Accession),Contrast=nm,Protein_Slope=as.numeric(logFC),Protein_P=as.numeric(P.Value),Protein_FDR=as.numeric(adj.P.Val))}
protein_all <- dplyr::bind_rows(lapply(colnames(cm),getprotein))
protein_all <- dplyr::filter(protein_all,is.finite(Protein_Slope))
# Map RNA symbols and Ensembl IDs to Entrez; discard ambiguous mappings.
db <- org.Hs.eg.db::org.Hs.eg.db
map_unique <- function(ids,keytype,column) {
  ids <- intersect(unique(ids),AnnotationDbi::keys(db,keytype=keytype))
  if(!length(ids)) return(setNames(character(),character()))
  AnnotationDbi::mapIds(db,keys=ids,keytype=keytype,column=column,multiVals='asNA')
}
r <- dplyr::filter(rna,Contrast=='UDCiN_Age')
r$logFC <- r$RNA_Slope; r$adj.P.Val <- r$RNA_FDR
r$Entrez <- unname(map_unique(r$Gene,'SYMBOL','ENTREZID')[r$Gene])
ens <- sub('\\.[0-9]+$','',r$Gene)
idx <- is.na(r$Entrez) & grepl('^ENSG',ens)
r$Entrez[idx] <- unname(map_unique(ens[idx],'ENSEMBL','ENTREZID')[ens[idx]])
p <- dplyr::filter(protein_all,Contrast=='UDCiN_Age')
p$OriginalSymbol <- p$Gene; p$logFC <- p$Protein_Slope; p$adj.P.Val <- p$Protein_FDR
# Re-map strictly rather than using the original first-hit annotation.
p$Entrez <- unname(map_unique(p$Accession,'UNIPROT','ENTREZID')[p$Accession])
# Require agreement with original symbol when both mappings exist.
ps <- unname(map_unique(p$OriginalSymbol,'SYMBOL','ENTREZID')[p$OriginalSymbol])
conflict <- !is.na(ps)&!is.na(p$Entrez)&ps!=p$Entrez
p$Entrez[conflict] <- NA_character_
# Conservative one-to-one mapping: exclude all duplicate gene IDs, not by significance.
unique_rows <- function(d,label) {
  valid <- !is.na(d$Entrez)&nzchar(d$Entrez)
  dup <- valid & (duplicated(d$Entrez)|duplicated(d$Entrez,fromLast=TRUE))
  write.csv(d[!valid|dup,],file.path(outdir,paste0(label,'_Excluded_Mapping.csv')),row.names=FALSE)
  d[valid&!dup,]
}
r <- unique_rows(r,'RNA'); p <- unique_rows(p,'Protein')
a <- data.frame(Entrez=r$Entrez,RNA_ID=r$Gene,RNA_slope=r$logFC,RNA_FDR=r$adj.P.Val)
b <- data.frame(Entrez=p$Entrez,Accession=p$Accession,Protein_slope=p$logFC,Protein_FDR=p$adj.P.Val)
d <- merge(a,b,by='Entrez')
d$Symbol <- unname(map_unique(d$Entrez,'ENTREZID','SYMBOL')[d$Entrez])
if(nrow(d)<100) stop('Too few matched genes')
# GOALL includes descendant annotations. Primary definition: GO CC only.
go_ids <- list(Ribosomal=c('GO:0022625','GO:0022627'),RNA_splicing='GO:0008380',mRNA_processing='GO:0006397',Ribosome_biogenesis='GO:0042254')
for(nm in names(go_ids)) {
  z <- AnnotationDbi::select(db,keys=go_ids[[nm]],keytype='GOALL',columns='ENTREZID')
  d[[nm]] <- d$Entrez %in% z$ENTREZID
}
# Sensitivity analysis: same GO CC membership restricted to RPL/RPS.
ribo_symbol <- !is.na(d$Symbol) & grepl('^(RPL[0-9]+[A-Z]*[0-9]*|RPLP[012]|RPS[0-9]+[A-Z]*[0-9]*)$', d$Symbol)
d$Ribosomal_RPL_RPS <- d$Ribosomal & ribo_symbol
writecsv(d[d$Ribosomal,c('Entrez','Symbol','Accession')],'Ribosomal_GO_CC_Genes.csv')
writecsv(d[d$Ribosomal_RPL_RPS,c('Entrez','Symbol','Accession')],'Ribosomal_RPL_RPS_Genes.csv')
writecsv(d[d$Ribosomal & !d$Ribosomal_RPL_RPS,c('Entrez','Symbol','Accession')],'Ribosomal_GO_CC_Only_Genes.csv')
d$Delta_slope <- d$RNA_slope-d$Protein_slope
write.csv(d,file.path(outdir,'All_Common_Genes.csv'),row.names=FALSE)
write.csv(d[,c('Entrez','Symbol',names(go_ids),'Ribosomal_RPL_RPS')],file.path(outdir,'Gene_Set_Annotation.csv'),row.names=FALSE)
write.csv(d[d$RNA_slope*d$Protein_slope<0,],file.path(outdir,'Discordant_Genes.csv'),row.names=FALSE)
write.csv(d[d$RNA_slope*d$Protein_slope<0 & d$RNA_FDR<.05 & d$Protein_FDR<.05,],file.path(outdir,'Significant_Discordant_Genes.csv'),row.names=FALSE)
library(ggplot2)
labels <- c(All='All matched genes',Ribosomal='Cytosolic ribosomal proteins (GO CC)',Ribosomal_RPL_RPS='Cytosolic ribosomal proteins (RPL/RPS sensitivity)',RNA_splicing='RNA splicing',mRNA_processing='mRNA processing',Ribosome_biogenesis='Ribosome biogenesis')
save_plot <- function(g,n) {
  ggsave(file.path(outdir,paste0(n,'.png')),g,width=7,height=6,dpi=600,bg='white')
  ggsave(file.path(outdir,paste0(n,'.pdf')),g,width=7,height=6,bg='white')
}
base <- theme_classic(base_size=14)+theme(plot.title=element_text(face='bold',size=15),plot.subtitle=element_text(size=11))
summary_rows <- list()
for(metric in 'slope') {
  x <- paste0('RNA_',metric); y <- paste0('Protein_',metric)
  v <- d[is.finite(d[[x]])&is.finite(d[[y]]),]
  if(nrow(v)<3L) { warning('Skipping metric: ',metric); next }
  v$X <- v[[x]]; v$Y <- v[[y]]
  unit <- 'Age effect (log2FC / 10 years)'
  for(nm in names(labels)) {
    sel <- if(nm=='All') rep(TRUE,nrow(v)) else v[[nm]]
    sub <- v[sel,]
    if(nrow(sub)<3) next
    # Regression always describes the entire common-gene background.
    fit <- lm(Y~X,data=v); sm <- summary(fit)
    stat <- sprintf('R² = %.4f\nP = %.3g\nn = %s',sm$r.squared,coef(sm)[2,4],format(nrow(v),big.mark=','))
    g <- ggplot(v,aes(X,Y))+geom_point(color='grey70',alpha=.35,size=.9)+
      geom_hline(yintercept=0,linetype='dashed',color='grey55')+geom_vline(xintercept=0,linetype='dashed',color='grey55')
    if(nm!='All') g <- g+geom_point(data=sub,color='#CC6859',size=2,alpha=.85)
    g <- g+geom_smooth(method='lm',formula=y~x,se=FALSE,color='black',linewidth=.7)+
      annotate('label',x=Inf,y=Inf,label=stat,hjust=1.05,vjust=1.1,size=3.5)+
      labs(title='UDC-iN | RNA–protein age effects',subtitle=paste0(labels[[nm]],' (n = ',nrow(sub),')'),x=paste('RNA',unit),y=paste('Protein',unit))+base
    save_plot(g,paste('Scatter',metric,nm,sep='_'))
    summary_rows[[paste(metric,nm)]] <- data.frame(Metric=metric,Set=nm,N=nrow(sub),RNA_mean=mean(sub$X),Protein_mean=mean(sub$Y),RNA_median=median(sub$X),Protein_median=median(sub$Y),RNA_abs_median=median(abs(sub$X)),Protein_abs_median=median(abs(sub$Y)),RNA_up_Protein_down=sum(sub$X>0&sub$Y<0),RNA_down_Protein_up=sum(sub$X<0&sub$Y>0),Both_up=sum(sub$X>0&sub$Y>0),Both_down=sum(sub$X<0&sub$Y<0),Zero_either=sum(sub$X==0|sub$Y==0))
    if(nm=='All') next
    long <- rbind(data.frame(Gene=sub$Entrez,Omics='RNA',Value=sub$X),data.frame(Gene=sub$Entrez,Omics='Protein',Value=sub$Y))
    long$Omics <- factor(long$Omics,levels=c('RNA','Protein'))
    g <- ggplot(long,aes(Omics,Value))+geom_hline(yintercept=0,linetype='dashed',color='grey55')+
      geom_line(aes(group=Gene),color='grey75',alpha=.35)+geom_point(color='grey40',alpha=.5,size=1.5)+
      stat_summary(fun=mean,fun.min=mean,fun.max=mean,geom='crossbar',width=.28,colour='#CC6859',linewidth=1.2)+
      labs(title=labels[[nm]],subtitle=paste0('Matched genes (n = ',nrow(sub),'); red horizontal bars: mean'),x=NULL,y=unit)+base
    save_plot(g,paste('Paired',metric,nm,sep='_'))
    save_plot(g,paste('Paired',metric,nm,'Mean',sep='_'))
    g_median <- ggplot(long,aes(Omics,Value))+geom_hline(yintercept=0,linetype='dashed',color='grey55')+
      geom_line(aes(group=Gene),color='grey75',alpha=.35)+geom_point(color='grey40',alpha=.5,size=1.5)+
      stat_summary(fun=median,fun.min=median,fun.max=median,geom='crossbar',width=.28,colour='#CC6859',linewidth=1.2)+
      labs(title=labels[[nm]],subtitle=paste0('Matched genes (n = ',nrow(sub),'); red horizontal bars: median'),x=NULL,y=unit)+base
    save_plot(g_median,paste('Paired',metric,nm,'Median',sep='_'))
  }
}
write.csv(do.call(rbind,summary_rows),file.path(outdir,'Gene_Set_Summary.csv'),row.names=FALSE)
writeLines(c('RNA paired joint model; original protein slopes and FDR retained.','Slope-only integration: log2FC per 10 years; no Pearson or partial correlation analysis.','Strict unique Entrez mapping; duplicate genes excluded.','GOALL gene sets; primary cytosolic large/small subunit GO membership without symbol restriction; sensitivity analysis intersects with RPL/RPS symbols (including RPLP0/P1/P2). Separate mean and median plots; red horizontal bars show the indicated statistic.','Regression P values descriptive: genes not independent.','Prespecified common HC9 donor cohort; original protein results reused. Age/sex matching alone does not independently verify donor identity.','No mitochondrial ribosome-specific analysis.'),file.path(outdir,'Analysis_Settings.txt'))
capture.output(sessionInfo(),file=file.path(outdir,'R_SessionInfo.txt'))
message('Integration completed: ',outdir)
