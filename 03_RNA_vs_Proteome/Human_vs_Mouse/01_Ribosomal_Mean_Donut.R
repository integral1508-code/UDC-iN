# GO CC only: cytosolic large/small ribosomal subunits; no RPL/RPS restriction.
# Read existing summaries; no reanalysis or gene selection changes.
if (!requireNamespace('ggplot2', quietly=TRUE)) install.packages('ggplot2', repos='https://cloud.r-project.org')
library(ggplot2)
# Run from this analysis directory. Use the corresponding generated results.
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
human_results <- path.expand(Sys.getenv("HUMAN_RESULTS_DIR", unset = file.path("..", "UDCiN", "results")))
mouse_results <- path.expand(Sys.getenv("MOUSE_RESULTS_DIR", unset = file.path("..", "Mouse", "results")))
mfile <- file.path(mouse_results, "01_RNA_Protein_Discordance", "Gene_Set_Summary.csv")
hfile <- file.path(human_results, "02_RNA_Protein_Discordance", "Gene_Set_Summary.csv")
out <- file.path(results_dir, "01_Ribosomal_Mean_Donut")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if (!all(file.exists(c(mfile,hfile)))) stop('Missing Gene_Set_Summary.csv: ',paste(c(mfile,hfile)[!file.exists(c(mfile,hfile))],collapse='; '))
m <- read.csv(mfile,check.names=FALSE); h <- read.csv(hfile,check.names=FALSE)
req <- c('Set','N','RNA_mean','Protein_mean')
stopifnot(all(c(req,'Comparison') %in% names(m)),all(req %in% names(h)))
if ('Metric' %in% names(h)) h <- h[h$Metric=='slope',,drop=FALSE]
comparisons <- c('12M vs 3M','24M vs 3M','24M vs 12M')
make_plot <- function(ms,hs,tag,title) {
 a <- m[m$Set==ms,,drop=FALSE]; b <- h[h$Set==hs,,drop=FALSE]
 if(nrow(a)!=3 || anyDuplicated(a$Comparison) || !setequal(a$Comparison,comparisons) || nrow(b)!=1) stop('Unexpected summary rows for ',tag)
 a <- a[match(comparisons,a$Comparison),]
 wide <- data.frame(Comparison=c(comparisons,'UDC-iN'),Species=c(rep('Mouse cerebral cortex',3),'Human UDC-iN'),Unit=c(rep('log2FC between age groups',3),'log2FC per 10 years'),N=c(a$N,b$N),RNA=c(a$RNA_mean,b$RNA_mean),Protein=c(a$Protein_mean,b$Protein_mean))
 if(any(!is.finite(as.matrix(wide[,c('N','RNA','Protein')])))) stop('Nonfinite summary values')
 d <- rbind(transform(wide[,1:4],Omics='RNA',Mean=wide$RNA),transform(wide[,1:4],Omics='Protein',Mean=wide$Protein))
 d$Comparison <- factor(d$Comparison,levels=wide$Comparison); d$Omics <- factor(d$Omics,levels=c('RNA','Protein'))
 d$Species <- factor(d$Species,levels=c('Mouse cerebral cortex','Human UDC-iN'))
 pd <- position_dodge(width=.76)
 p <- ggplot(d,aes(Comparison,Mean,fill=Omics,group=Omics)) + geom_hline(yintercept=0,linewidth=.5) + geom_col(position=pd,width=.70) + geom_text(aes(label=sprintf('%.3f',Mean),vjust=ifelse(Mean>=0,-.45,1.45)),position=pd,size=3.4) + facet_grid(.~Species,scales='free_x',space='free_x') + scale_fill_manual(values=c(RNA='#CC6859',Protein='#477DA6')) + scale_y_continuous(expand=expansion(mult=c(.17,.17))) + labs(title=title,x=NULL,y='Mean age-associated effect (log2 scale)',fill=NULL,caption='Mouse: log2FC between age groups. Human: log2FC per 10 years.') + theme_classic(base_size=12) + theme(legend.position='top',strip.background=element_blank(),strip.text=element_text(face='bold'),panel.spacing=grid::unit(1.1,'lines'),axis.text.x=element_text(colour='black'),plot.caption=element_text(hjust=0),plot.title=element_text(size=13))
 write.csv(wide,file.path(out,paste0(tag,'_Source_Data.csv')),row.names=FALSE)
 ggsave(file.path(out,paste0(tag,'.pdf')),p,width=8,height=4.5,bg='white')
 ggsave(file.path(out,paste0(tag,'.png')),p,width=8,height=4.5,dpi=600,bg='white')
 if (interactive()) print(p)
}
make_plot('Ribosomal','Ribosomal','Ribosomal_GO_CC_Mean','Age-associated changes in cytosolic ribosomal genes')
# Donut plots from the same gene-set summaries (no new filtering).
keys <- c('RNA_up_Protein_down','Both_down','Both_up','RNA_down_Protein_up','Zero_either')
labels <- c('RNA up / Protein down','RNA down / Protein down','RNA up / Protein up','RNA down / Protein up','Either effect = 0')
cols <- setNames(c('#1F77B4','#FF7F0E','#2CA02C','#D62728','#AAAAAA'),labels)
make_donuts <- function(ms,hs,tag,title) {
 if(!all(keys %in% names(m)) || !all(keys %in% names(h))) stop('Missing quadrant counts in summaries')
 a <- m[m$Set==ms,,drop=FALSE]; b <- h[h$Set==hs,,drop=FALSE]
 if(nrow(a)!=3 || anyDuplicated(a$Comparison) || !setequal(a$Comparison,comparisons) || nrow(b)!=1) stop('Unexpected rows: ',tag)
 a <- a[match(comparisons,a$Comparison),,drop=FALSE]
 z <- rbind(a[,c('N',keys)],b[,c('N',keys)])
 names4 <- c(comparisons,'Human UDC-iN')
 all_data <- list(); panels <- list()
 for(i in seq_len(4)) {
  n <- z$N[i]; counts <- as.numeric(unlist(z[i,keys],use.names=FALSE))
  if(!is.finite(n) || n<=0 || any(!is.finite(counts)) || any(counts<0 | counts!=round(counts)) || sum(counts)!=n) stop('Invalid quadrant counts: ',tag,' / ',names4[i])
  q <- data.frame(Comparison=names4[i],N=n,Category=factor(labels,levels=labels),Count=counts,Percent=100*counts/n)
  all_data[[i]] <- q
  show <- q[q$Count>0,,drop=FALSE]
  legend_labels <- setNames(paste0(labels,': ',counts),labels)
  p <- ggplot(show,aes(x=2,y=Percent,fill=Category)) + geom_col(width=1,colour='white',linewidth=.45,position=position_stack(reverse=TRUE)) + coord_polar(theta='y',start=0) + xlim(.5,2.5) + scale_y_continuous(limits=c(0,100),expand=c(0,0)) + scale_fill_manual(values=cols,breaks=as.character(show$Category),labels=legend_labels[as.character(show$Category)]) + annotate('text',x=.5,y=0,label=sprintf('%.1f%%',q$Percent[1]),size=8,fontface='bold') + labs(title=title,subtitle=sprintf('%s (n = %d)',names4[i],n),fill=NULL) + theme_void(base_size=12) + theme(plot.title=element_text(hjust=.5),plot.subtitle=element_text(hjust=.5),legend.position='right',plot.margin=margin(10,10,10,10))
  stem <- paste0(tag,'_',gsub('[^A-Za-z0-9]+','_',names4[i]))
  ggsave(file.path(out,paste0(stem,'.pdf')),p,width=8,height=4.5,bg='white')
  ggsave(file.path(out,paste0(stem,'.png')),p,width=8,height=4.5,dpi=600,bg='white')
  if (interactive()) print(p)
  q$Panel <- sprintf('%s\n(n = %d)',names4[i],n)
  panels[[i]] <- q
 }
 write.csv(do.call(rbind,all_data),file.path(out,paste0(tag,'_Source_Data.csv')),row.names=FALSE)
 # Four-panel overview, common legend and central percentage.
 dd <- do.call(rbind,panels); dd$Panel <- factor(dd$Panel,levels=vapply(panels,function(x)x$Panel[1],character(1)))
 center <- dd[dd$Category==labels[1],,drop=FALSE]
 p4 <- ggplot(dd[dd$Count>0,],aes(x=2,y=Percent,fill=Category)) + geom_col(width=1,colour='white',linewidth=.45,position=position_stack(reverse=TRUE)) + coord_polar(theta='y',start=0) + xlim(.5,2.5) + scale_y_continuous(limits=c(0,100),expand=c(0,0)) + facet_wrap(~Panel,nrow=1) + geom_text(data=center,aes(x=.5,y=0,label=sprintf('%.1f%%',Percent)),inherit.aes=FALSE,size=5,fontface='bold') + scale_fill_manual(values=cols) + labs(title=title,fill=NULL) + theme_void(base_size=12) + theme(legend.position='bottom',strip.text=element_text(face='bold'),plot.title=element_text(hjust=.5),plot.margin=margin(10,10,10,10)) + guides(fill=guide_legend(nrow=2))
 ggsave(file.path(out,paste0(tag,'_All_4.pdf')),p4,width=11,height=4,bg='white')
 ggsave(file.path(out,paste0(tag,'_All_4.png')),p4,width=11,height=4,dpi=600,bg='white')
 if (interactive()) print(p4)
}
make_donuts('Ribosomal','Ribosomal','Ribosomal_GO_CC_Donut','Ribosomal transcript-protein discordance')

# Record runtime versions for reproducibility.
capture.output(sessionInfo(), file = file.path(out, "R_SessionInfo.txt"))
