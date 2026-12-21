# Compare significant GO BP pathways by GO ID and NES direction.
# Base R only. No GSEA recalculation or figures.
# Run from this analysis directory. Use the corresponding generated results.
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
human_results <- path.expand(Sys.getenv("HUMAN_RESULTS_DIR", unset = file.path("..", "UDCiN", "results")))
mouse_results <- path.expand(Sys.getenv("MOUSE_RESULTS_DIR", unset = file.path("..", "Mouse", "results")))
out <- file.path(results_dir, "02_GO_BP_Overlap")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
files <- c(
 Human=file.path(human_results, "03_Delta_Slope_GSEA", "GO_BP_FDR005.csv"),
 Mouse_12M_vs_3M=file.path(mouse_results, "02_Delta_LogFC_GSEA", "12M_vs_3M_GO_BP_FDR005.csv"),
 Mouse_24M_vs_3M=file.path(mouse_results, "02_Delta_LogFC_GSEA", "24M_vs_3M_GO_BP_FDR005.csv"),
 Mouse_24M_vs_12M=file.path(mouse_results, "02_Delta_LogFC_GSEA", "24M_vs_12M_GO_BP_FDR005.csv")
)
if (!all(file.exists(files))) stop("Missing GSEA output: ", paste(files[!file.exists(files)], collapse="; "))
read_go <- function(f) {
 x <- read.csv(f,check.names=FALSE,stringsAsFactors=FALSE)
 req <- c('pathway','Description','NES','padj')
 if(!all(req %in% names(x))) stop('Missing columns: ',f)
 x$pathway <- trimws(x$pathway)
 if(anyNA(x$pathway)||any(!grepl('^GO:[0-9]{7}$',x$pathway))||anyDuplicated(x$pathway)) stop('Invalid or duplicated GO IDs: ',f)
 if(!is.numeric(x$NES)||!is.numeric(x$padj)) stop('Non-numeric NES/FDR: ',f)
 x <- x[is.finite(x$NES)&is.finite(x$padj)&x$padj>=0&x$padj<0.05,,drop=FALSE]
 x$Direction <- ifelse(x$NES>0,'UP',ifelse(x$NES<0,'DOWN','ZERO'))
 x
}
d <- lapply(files,read_go)
write_out <- function(x,n) write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='')
# Keep each dataset's original significant results, separated by direction.
for(n in names(d)) for(s in c('UP','DOWN')) write_out(d[[n]][d[[n]]$Direction==s,,drop=FALSE],paste(n,s,sep='_'))
# Join by GO ID, retaining each dataset's own description and statistics.
join_go <- function(keys,all_rows=FALSE) {
 z <- lapply(keys,function(k) {
  x <- d[[k]][,c('pathway','Description','NES','padj','Direction')]
  names(x) <- c('GO_ID',paste(k,c('Description','NES','FDR','Direction'),sep='_'))
  x
 })
 x <- Reduce(function(a,b) merge(a,b,by='GO_ID',all=all_rows,sort=FALSE),z)
 x[order(x$GO_ID),,drop=FALSE]
}
compare <- function(keys,label) {
 x <- join_go(keys)
 nes <- as.matrix(x[,paste0(keys,'_NES'),drop=FALSE])
 up <- rowSums(nes>0)==length(keys)
 down <- rowSums(nes<0)==length(keys)
 opposite <- rowSums(nes>0)>0 & rowSums(nes<0)>0
 x$Pattern <- ifelse(up,'Common_UP',ifelse(down,'Common_DOWN',ifelse(opposite,'Opposite','Other')))
 write_out(x,paste0(label,'_All_Common'))
 write_out(x[up,,drop=FALSE],paste0(label,'_Common_UP'))
 write_out(x[down,,drop=FALSE],paste0(label,'_Common_DOWN'))
 write_out(x[opposite,,drop=FALSE],paste0(label,'_Opposite'))
 data.frame(Comparison=label,Common_Total=nrow(x),Common_UP=sum(up),Common_DOWN=sum(down),Opposite=sum(opposite),Other=sum(!up&!down&!opposite))
}
s <- lapply(names(d)[-1],function(k) compare(c('Human',k),paste0('Human_vs_',k)))
s[[4]] <- compare(names(d),'All_4')
write_out(do.call(rbind,s),'Overlap_Summary')
write_out(join_go(names(d),all_rows=TRUE),'All_Significant_Pathways_Wide')
write_out(do.call(rbind,lapply(names(d),function(k) data.frame(Dataset=k,Total=nrow(d[[k]]),UP=sum(d[[k]]$Direction=='UP'),DOWN=sum(d[[k]]$Direction=='DOWN')))),'Dataset_Summary')
print(do.call(rbind,s),row.names=FALSE)
message('Completed: ',out)

# Record runtime versions for reproducibility.
capture.output(sessionInfo(), file = file.path(out, "R_SessionInfo.txt"))
