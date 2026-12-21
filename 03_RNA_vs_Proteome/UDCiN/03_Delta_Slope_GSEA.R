# GSEA of RNA minus protein age-associated slopes
local({
# UDC-iN RNA minus protein age-effect preranked GSEA
# Input: existing integration output; no model refitting.
options(stringsAsFactors=FALSE)
cran <- c('ggplot2','msigdbr')
bioc <- c('fgsea','AnnotationDbi','org.Hs.eg.db','GO.db')
missing <- cran[!vapply(cran,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,repos='https://cloud.r-project.org')
missing <- bioc[!vapply(bioc,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) {
  if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
  BiocManager::install(missing,ask=FALSE,update=FALSE)
}
library(ggplot2)
set.seed(2026)
# Run from this analysis directory, or override paths via environment variables.
input_dir <- path.expand(Sys.getenv("INPUT_DIR", unset = "data"))
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
input <- file.path(results_dir, "02_RNA_Protein_Discordance", "All_Common_Genes.csv")
if (!file.exists(input)) stop("Run 02_RNA_Protein_Discordance.R first: ", input)
out <- file.path(results_dir, "03_Delta_Slope_GSEA")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(input,colClasses='character',check.names=FALSE)
required <- c('Entrez','RNA_slope','Protein_slope')
if(!all(required %in% names(d))) stop('Missing columns: ',paste(setdiff(required,names(d)),collapse=', '))
d$RNA_slope <- as.numeric(d$RNA_slope); d$Protein_slope <- as.numeric(d$Protein_slope)
d$Entrez <- trimws(d$Entrez)
if(anyNA(d$Entrez) || any(!grepl('^[0-9]+$',d$Entrez)) || anyDuplicated(d$Entrez)) stop('Invalid or duplicate Entrez IDs; inspect integration output')
if(any(!is.finite(d$RNA_slope) | !is.finite(d$Protein_slope))) stop('Non-finite slopes in input')
delta <- d$RNA_slope-d$Protein_slope
if('Delta_slope' %in% names(d) && !isTRUE(all.equal(delta,as.numeric(d$Delta_slope),tolerance=1e-8))) stop('Delta_slope differs from RNA minus Protein')
d$Delta_slope <- delta
d <- d[order(-d$Delta_slope,d$Entrez),]
stats <- setNames(d$Delta_slope,d$Entrez)
if(length(unique(stats))<2) stop('Ranking has no variation')
if(anyDuplicated(stats)) warning('Tied scores present; deterministic Entrez ordering used, tied ranks may affect GSEA')
write.csv(d,file.path(out,'Ranked_All_Common_Genes.csv'),row.names=FALSE)
write.table(data.frame(Entrez=names(stats),Delta=unname(stats)),file.path(out,'DeltaSlope.rnk'),sep='\t',row.names=FALSE,col.names=FALSE,quote=FALSE)
# GOALL includes propagated ancestor annotations. Restrict to ranked universe.
db <- org.Hs.eg.db::org.Hs.eg.db
valid <- intersect(names(stats),AnnotationDbi::keys(db,keytype='ENTREZID'))
go <- AnnotationDbi::select(db,keys=valid,keytype='ENTREZID',columns=c('GOALL','ONTOLOGYALL'))
go <- go[!is.na(go$GOALL),]
sets <- list(); labels <- list()
for(ont in c('BP','CC')) {
  x <- go[go$ONTOLOGYALL==ont,]; key <- paste0('GO_',ont)
  sets[[key]] <- lapply(split(x$ENTREZID,x$GOALL),unique)
  valid_go <- intersect(names(sets[[key]]), AnnotationDbi::keys(GO.db::GO.db,keytype='GOID'))
  terms <- if(length(valid_go)) AnnotationDbi::mapIds(GO.db::GO.db,keys=valid_go,column='TERM',keytype='GOID',multiVals='first') else setNames(character(),character())
  labels[[key]] <- terms
}
# MSigDB curated Reactome and KEGG (legacy and/or Medicus, separately).
# Requires current msigdbr API and internet for first retrieval.
collections <- msigdbr::msigdbr_collections()
subs <- unique(collections$gs_subcollection[collections$gs_collection=='C2'])
chosen <- subs[grepl('^CP:REACTOME$|^CP:KEGG($|_)',subs)]
if(!any(chosen=='CP:REACTOME') || !any(grepl('^CP:KEGG',chosen))) stop('Reactome or KEGG collections unavailable in installed MSigDB release')
versions <- character()
for(sub in chosen) {
  m <- msigdbr::msigdbr(species='Homo sapiens',collection='C2',subcollection=sub)
  key <- gsub('^CP:','',sub)
  m <- m[!is.na(m$ncbi_gene) & as.character(m$ncbi_gene) %in% names(stats),]
  sets[[key]] <- lapply(split(as.character(m$ncbi_gene),m$gs_name),unique)
  labels[[key]] <- setNames(gsub('_',' ',names(sets[[key]])),names(sets[[key]]))
  versions <- c(versions,paste(key,paste(unique(m$db_version),collapse=',')))
}
writeLines(c(paste('Input:',input),paste('Ranked genes:',length(stats)), 'Ranking: RNA_slope - Protein_slope; log2FC per 10 years','fgseaMultilevel; gseaParam=1; minSize=10; maxSize=500; eps=0; nPermSimple=10000; nproc=1; seed=2026','BH within each collection and additionally across all tested pathways','GO: org.Hs.eg.db GOALL; Reactome/KEGG: MSigDB',versions),file.path(out,'Analysis_Settings.txt'))
all_results <- list(); leading <- list(); warning_log <- character()
saveRDS(list(sets=sets,labels=labels,stats=stats),file.path(out,'GeneSets_and_Ranks.rds'))
for(key in names(sets)) {
  pathways <- lapply(sets[[key]],function(x) intersect(x,names(stats)))
  pathways <- pathways[lengths(pathways)>=10 & lengths(pathways)<=500]
  if(!length(pathways)) { warning('No eligible pathways: ',key); next }
  set.seed(2026)
  res <- withCallingHandlers(as.data.frame(fgsea::fgseaMultilevel(pathways=pathways,stats=stats,minSize=10,maxSize=500,gseaParam=1,eps=0,nPermSimple=10000,nproc=1,scoreType='std')), warning=function(w) {
    warning_log <<- c(warning_log,paste(key,conditionMessage(w),sep=': '))
  })
  res$padj <- p.adjust(res$pval,method='BH',n=nrow(res))
  res$Collection <- key
  res$Description <- unname(labels[[key]][res$pathway]); res$Description[is.na(res$Description)] <- res$pathway[is.na(res$Description)]
  res$leadingEdge <- vapply(res$leadingEdge,paste,collapse=';',FUN.VALUE=character(1))
  all_results[[key]] <- res
  leading[[key]] <- pathways
}
if(!length(all_results)) stop('No GSEA results')
all <- do.call(rbind,all_results); rownames(all)<-NULL
all$FDR_global <- p.adjust(all$pval,method='BH',n=nrow(all))
failed <- all[!is.finite(all$NES)|!is.finite(all$pval)|!is.finite(all$padj),]
write.csv(failed,file.path(out,'GSEA_Unresolved_NA.csv'),row.names=FALSE)
writeLines(warning_log,file.path(out,'GSEA_Warnings.txt'))
diagnostics <- do.call(rbind,lapply(split(all,all$Collection),function(r) data.frame(Collection=r$Collection[1],Tested=nrow(r),Unresolved=sum(!is.finite(r$NES)|!is.finite(r$pval)|!is.finite(r$padj)),Positive=sum(r$padj<.05 & r$NES>0,na.rm=TRUE),Negative=sum(r$padj<.05 & r$NES<0,na.rm=TRUE))))
write.csv(diagnostics,file.path(out,'GSEA_Diagnostics.csv'),row.names=FALSE)
print(diagnostics)
if(nrow(failed)) warning(nrow(failed),' pathways remain unresolved; see GSEA_Unresolved_NA.csv')
all <- all[order(all$padj,all$pval,na.last=TRUE),]
write.csv(all,file.path(out,'GSEA_All_Collections.csv'),row.names=FALSE)
write.csv(subset(all,!is.na(padj)&padj<0.05),file.path(out,'GSEA_Significant_FDR005.csv'),row.names=FALSE)
save_plot <- function(p,name,w=9,h=6) {
  ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=600,bg='white')
  ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,bg='white')
}
for(key in names(all_results)) {
  r <- all[all$Collection==key,]
  write.csv(r,file.path(out,paste0(key,'_All.csv')),row.names=FALSE)
  sig <- r[is.finite(r$NES)&!is.na(r$padj)&r$padj<0.05,]
  write.csv(sig,file.path(out,paste0(key,'_FDR005.csv')),row.names=FALSE)
  # Only significant pathways; up to 10 per NES direction.
  top <- rbind(head(sig[sig$NES>0,],10),head(sig[sig$NES<0,],10))
  if(nrow(top)) {
    top$Label <- factor(paste0(top$Description,' [',top$pathway,']'),levels=paste0(top$Description,' [',top$pathway,']')[order(top$NES)])
    top$Direction <- ifelse(top$NES>0,'RNA > Protein','Protein > RNA')
    p <- ggplot(top,aes(NES,Label,fill=Direction))+geom_col(width=.75)+geom_vline(xintercept=0,colour='grey40')+scale_fill_manual(values=c('RNA > Protein'='#C96858','Protein > RNA'='#527FB8'))+labs(title=paste(key,'| Delta-slope GSEA'),subtitle='FDR < 0.05 within collection',x='Normalized enrichment score (NES)',y=NULL,fill=NULL)+theme_classic(base_size=11)+theme(legend.position='bottom')
    save_plot(p,paste0(key,'_Top_NES'),12,max(4,1.7+.35*nrow(top)))
  }
  if(nrow(top)) {
    top$Comparison <- 'UDC-iN'
    top$Significance <- -log10(pmax(top$padj,.Machine$double.xmin))
    dot <- ggplot(top,aes(Comparison,Label))+geom_point(aes(size=Significance,fill=NES),shape=21,colour='grey25')+scale_fill_gradient2(low='#397B89',mid='white',high='#FFAD32',midpoint=0)+scale_size_continuous(range=c(3,10))+labs(title=paste(key,'| Delta-slope GSEA'),subtitle='Top significant pathways by direction',x=NULL,y=NULL,fill='NES',size='-log10(FDR)')+theme_bw(base_size=11)
    save_plot(dot,paste0(key,'_Dotplot'),9,max(5,2+.32*nrow(top)))
  }
  # Enrichment curves: top 3 significant pathways in each direction.
  curves <- rbind(head(sig[sig$NES>0,],3),head(sig[sig$NES<0,],3))
  for(i in seq_len(nrow(curves))) {
    z <- curves[i,]; p <- fgsea::plotEnrichment(leading[[key]][[z$pathway]],stats)+labs(title=z$Description,subtitle=sprintf('NES = %.3f | FDR = %.3g',z$NES,z$padj),x='Rank (RNA minus Protein age effect)')+theme_classic(base_size=12)
    save_plot(p,paste0(key,'_Curve_',i),8,5)
  }
}
# Explicit report for target pathways, irrespective of significance.
pattern <- 'ribosom|translat|peptide.chain.elongation|rna.splic|mrna.process'
write.csv(all[grepl(pattern,all$Description,ignore.case=TRUE),],file.path(out,'Target_Pathways_All_FDR.csv'),row.names=FALSE)
target_ids <- c('GO:0002181','GO:0006412','GO:0008380','GO:0006397','GO:0042254','GO:0042255','GO:0042274','GO:0042273','GO:0022626')
write.csv(all[all$pathway %in% target_ids,],file.path(out,'Priority_GO_Terms.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'R_SessionInfo.txt'))
message('Completed: ',out)
})
