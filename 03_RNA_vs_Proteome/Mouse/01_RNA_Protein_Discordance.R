# Mouse cortex, supplementary S2 and S6; gene-level RNA–protein discordance
cran <- c('readxl','dplyr','ggplot2'); bioc <- c('org.Mm.eg.db','AnnotationDbi','GO.db')
for(p in cran) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
for(p in bioc) if(!requireNamespace(p,quietly=TRUE)) BiocManager::install(p,ask=FALSE,update=FALSE)
# Run from this analysis directory, or override paths via environment variables.
input_dir <- path.expand(Sys.getenv("INPUT_DIR", unset = "data"))
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
pfile <- path.expand(Sys.getenv("PROTEOME_FILE", unset = file.path(input_dir, "1-s2.0-S0896627326008263-mmc3.xlsx")))
rfile <- path.expand(Sys.getenv("RNA_FILE", unset = file.path(input_dir, "1-s2.0-S0896627326008263-mmc7.xlsx")))
for (f in c(pfile, rfile)) if (!file.exists(f)) stop("Missing input: ", f)
out <- file.path(results_dir, "01_RNA_Protein_Discordance")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
db <- org.Mm.eg.db::org.Mm.eg.db
writecsv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
map <- function(x,key) { x <- as.character(x); k <- intersect(unique(x),AnnotationDbi::keys(db,keytype=key)); if(!length(k)) return(rep(NA_character_,length(x))); unname(AnnotationDbi::mapIds(db,k,'ENTREZID',key,multiVals='asNA')[x]) }
unique_rows <- function(x,n) { ok <- !is.na(x$Entrez)&nzchar(x$Entrez); dup <- ok & (duplicated(x$Entrez)|duplicated(x$Entrez,fromLast=TRUE)); writecsv(x[!ok|dup,],n); x[ok&!dup,] }
library(ggplot2)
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
 sets <- list(Ribosomal=c('GO:0022625','GO:0022627'),RNA_splicing='GO:0008380',mRNA_processing='GO:0006397',Ribosome_biogenesis='GO:0042254')
 for(nm in names(sets)) {
  a <- AnnotationDbi::select(db,keys=sets[[nm]],keytype='GOALL',columns='ENTREZID')
  d[[nm]] <- d$Entrez %in% a$ENTREZID
 }
 d$Ribosomal_Rpl_Rps <- d$Ribosomal & grepl('^(Rpl[0-9]+[a-z]*[0-9]*|Rplp[012]|Rps[0-9]+[a-z]*[0-9]*)$',d$Symbol)
 writecsv(d,paste0(tag,'_All_Common_Genes.csv'))
 saveplot <- function(g,n) {ggsave(file.path(out,paste0(tag,'_',n,'.pdf')),g,width=7,height=6,bg='white');ggsave(file.path(out,paste0(tag,'_',n,'.png')),g,width=7,height=6,dpi=600,bg='white')}
 base <- theme_classic(base_size=14)
 fit <- lm(Protein_logFC~RNA_logFC,data=d)
 for(nm in c('All',names(sets),'Ribosomal_Rpl_Rps')) {
  z <- if(nm=='All') d else d[d[[nm]],]
  if(!nrow(z)) next
  results[[length(results)+1]] <- data.frame(Comparison=cmp,Set=nm,N=nrow(z),RNA_mean=mean(z$RNA_logFC),Protein_mean=mean(z$Protein_logFC),RNA_median=median(z$RNA_logFC),Protein_median=median(z$Protein_logFC),Delta_median=median(z$Delta_logFC),RNA_up_Protein_down=sum(z$RNA_logFC>0&z$Protein_logFC<0),RNA_down_Protein_up=sum(z$RNA_logFC<0&z$Protein_logFC>0),Both_up=sum(z$RNA_logFC>0&z$Protein_logFC>0),Both_down=sum(z$RNA_logFC<0&z$Protein_logFC<0),Zero_either=sum(z$RNA_logFC==0|z$Protein_logFC==0))
  g <- ggplot(d,aes(RNA_logFC,Protein_logFC))+geom_point(colour='grey70',alpha=.35,size=.9)+geom_hline(yintercept=0,linetype=2,colour='grey55')+geom_vline(xintercept=0,linetype=2,colour='grey55')
  if(nm!='All') g <- g+geom_point(data=z,colour='#CC6859',size=2,alpha=.85)
  g <- g+geom_smooth(method='lm',formula=y~x,se=FALSE,colour='black')+labs(title=cmp,subtitle=sprintf('%s (n = %d); all-gene R² = %.4f',nm,nrow(z),summary(fit)$r.squared),x='RNA log2FC',y='Protein log2FC')+base
  saveplot(g,paste0('Scatter_',nm))
  if(nm=='All') next
  long <- rbind(data.frame(Gene=z$Entrez,Omics='RNA',Value=z$RNA_logFC),data.frame(Gene=z$Entrez,Omics='Protein',Value=z$Protein_logFC));long$Omics <- factor(long$Omics,levels=c('RNA','Protein'))
  for(method in c('Mean','Median')) {
   fun <- if(method=='Mean') mean else median
   g <- ggplot(long,aes(Omics,Value))+geom_hline(yintercept=0,linetype=2,colour='grey55')+geom_line(aes(group=Gene),colour='grey75',alpha=.35)+geom_point(colour='grey40',alpha=.5,size=1.5)+stat_summary(fun=fun,fun.min=fun,fun.max=fun,geom='crossbar',width=.28,colour='#CC6859',linewidth=1.2)+labs(title=cmp,subtitle=paste(nm,'|',method,'| n =',nrow(z)),x=NULL,y='log2FC')+base
   saveplot(g,paste('Paired',nm,method,sep='_'))
  }
 }
 writecsv(d[d$RNA_logFC*d$Protein_logFC<0,],paste0(tag,'_Discordant_Genes.csv'))
 writecsv(d[which(d$RNA_logFC*d$Protein_logFC<0 & d$RNA_FDR<.05 & d$Protein_FDR<.05),],paste0(tag,'_Significant_Discordant_Genes.csv'))
}
writecsv(do.call(rbind,results),'Gene_Set_Summary.csv')
capture.output(sessionInfo(),file=file.path(out,'R_SessionInfo.txt'))
