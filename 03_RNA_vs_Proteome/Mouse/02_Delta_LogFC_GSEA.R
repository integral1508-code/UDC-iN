# Mouse cortex, supplementary S2 and S6; exploratory delta-logFC GSEA
cran <- c('readxl','dplyr'); bioc <- c('fgsea','org.Mm.eg.db','AnnotationDbi','GO.db','BiocParallel')
for(p in cran) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
for(p in bioc) if(!requireNamespace(p,quietly=TRUE)) BiocManager::install(p,ask=FALSE,update=FALSE)
# Run from this analysis directory, or override paths via environment variables.
input_dir <- path.expand(Sys.getenv("INPUT_DIR", unset = "data"))
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
pfile <- path.expand(Sys.getenv("PROTEOME_FILE", unset = file.path(input_dir, "1-s2.0-S0896627326008263-mmc3.xlsx")))
rfile <- path.expand(Sys.getenv("RNA_FILE", unset = file.path(input_dir, "1-s2.0-S0896627326008263-mmc7.xlsx")))
for (f in c(pfile, rfile)) if (!file.exists(f)) stop("Missing input: ", f)
out <- file.path(results_dir, "02_Delta_LogFC_GSEA")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
db <- org.Mm.eg.db::org.Mm.eg.db
writecsv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
map <- function(x,key) { x <- as.character(x); k <- intersect(unique(x),AnnotationDbi::keys(db,keytype=key)); if(!length(k)) return(rep(NA_character_,length(x))); unname(AnnotationDbi::mapIds(db,k,'ENTREZID',key,multiVals='asNA')[x]) }
unique_rows <- function(x,n) { ok <- !is.na(x$Entrez)&nzchar(x$Entrez); dup <- ok & (duplicated(x$Entrez)|duplicated(x$Entrez,fromLast=TRUE)); writecsv(x[!ok|dup,],n); x[ok&!dup,] }
comparisons <- c('12M vs 3M','24M vs 3M','24M vs 12M'); results <- list(); counts <- list()
for(i in seq_along(comparisons)) {
 cmp <- comparisons[i]; tag <- gsub(' ','_',cmp,fixed=TRUE)
 r <- as.data.frame(readxl::read_excel(rfile,sheet=paste0('RNA-seq (',cmp,')')))
 p <- as.data.frame(readxl::read_excel(pfile,sheet=paste0('Proteomics (',cmp,')')))
 r$Entrez <- map(trimws(r$Gene),'SYMBOL'); p$Entrez <- map(trimws(p$UniProtID),'UNIPROT'); ps <- map(trimws(p[['gene symbol']]),'SYMBOL'); conflict <- !is.na(ps)&!is.na(p$Entrez)&ps!=p$Entrez; p$Entrez[conflict] <- NA_character_
 r <- unique_rows(r,paste0(tag,'_RNA_Excluded.csv')); p <- unique_rows(p,paste0(tag,'_Protein_Excluded.csv'))
 d <- merge(data.frame(Entrez=r$Entrez,Symbol=r$Gene,RNA_logFC=r$logFC,RNA_FDR=r$adj.P.Val),data.frame(Entrez=p$Entrez,UniProt=p$UniProtID,Protein_logFC=p$logFC,Protein_FDR=p$adj.P.Val),by='Entrez')
 d <- d[is.finite(d$RNA_logFC)&is.finite(d$Protein_logFC),]; d$Delta_logFC <- d$RNA_logFC-d$Protein_logFC; d <- d[order(-d$Delta_logFC,d$Entrez),]; if(nrow(d)<100) stop('Too few genes')
 writecsv(d,paste0(tag,'_Ranked_Genes.csv'))
 ann <- AnnotationDbi::select(db,keys=d$Entrez,keytype='ENTREZID',columns=c('GOALL','ONTOLOGYALL')); ann <- unique(ann[!is.na(ann$GOALL)&ann$ONTOLOGYALL=='BP',c('ENTREZID','GOALL')]); pathways <- split(ann$ENTREZID,ann$GOALL)
 stats <- setNames(d$Delta_logFC,d$Entrez); set.seed(123)
 f <- as.data.frame(fgsea::fgseaMultilevel(pathways=pathways,stats=stats,minSize=10,maxSize=500,nPermSimple=10000,eps=0,gseaParam=1,scoreType='std',BPPARAM=BiocParallel::SerialParam()))
 f$Description <- unname(AnnotationDbi::mapIds(GO.db::GO.db,keys=f$pathway,column='TERM',keytype='GOID',multiVals='first')[f$pathway]); f$Comparison <- cmp; f$Direction <- ifelse(f$NES>0,'RNA > Protein','Protein > RNA'); f$leadingEdge <- vapply(f$leadingEdge,paste,collapse=';',FUN.VALUE=character(1)); f <- f[order(f$padj),]; sig <- f[!is.na(f$padj)&f$padj<.05,]; writecsv(f,paste0(tag,'_GO_BP_All.csv')); writecsv(sig,paste0(tag,'_GO_BP_FDR005.csv')); results[[i]] <- f; counts[[i]] <- data.frame(Comparison=cmp,Matched=nrow(d),Tested=nrow(f),NA_FDR=sum(is.na(f$padj)),Positive=sum(sig$NES>0),Negative=sum(sig$NES<0))
}
a <- do.call(rbind,results); writecsv(a,'GO_BP_All_Comparisons.csv'); writecsv(a[!is.na(a$padj)&a$padj<.05,],'GO_BP_FDR005_All_Comparisons.csv'); writecsv(do.call(rbind,counts),'Summary.csv'); capture.output(sessionInfo(),file=file.path(out,'R_SessionInfo.txt'))
