# GO BP overlap dot plots; no GSEA recalculation
if (!requireNamespace('ggplot2', quietly=TRUE)) install.packages('ggplot2', repos='https://cloud.r-project.org')
library(ggplot2)
# Run from this analysis directory. Use the corresponding generated results.
results_dir <- path.expand(Sys.getenv("OUTPUT_DIR", unset = "results"))
human_results <- path.expand(Sys.getenv("HUMAN_RESULTS_DIR", unset = file.path("..", "UDCiN", "results")))
mouse_results <- path.expand(Sys.getenv("MOUSE_RESULTS_DIR", unset = file.path("..", "Mouse", "results")))
out <- file.path(results_dir, "03_GO_BP_Dotplot_Venn")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
files <- c(
 file.path(mouse_results, "02_Delta_LogFC_GSEA", "12M_vs_3M_GO_BP_FDR005.csv"),
 file.path(mouse_results, "02_Delta_LogFC_GSEA", "24M_vs_3M_GO_BP_FDR005.csv"),
 file.path(mouse_results, "02_Delta_LogFC_GSEA", "24M_vs_12M_GO_BP_FDR005.csv"),
 file.path(human_results, "03_Delta_Slope_GSEA", "GO_BP_FDR005.csv")
)
if (!all(file.exists(files))) stop("Missing GSEA output: ", paste(files[!file.exists(files)], collapse="; "))
labels <- c('12M vs 3M','24M vs 3M','24M vs 12M','UDC-iN')
a <- lapply(seq_along(files),function(i){
 d <- read.csv(files[i],check.names=FALSE)
 stopifnot(all(c('pathway','Description','NES','padj') %in% names(d)))
 d <- d[is.finite(d$NES)&is.finite(d$padj)&d$padj>=0&d$padj<0.05,]
 stopifnot(!anyDuplicated(d$pathway))
 d$Comparison <- labels[i]; d[,c('pathway','Description','NES','padj','Comparison')]
})
h <- a[[4]]; m <- do.call(rbind,a[1:3]); all <- do.call(rbind,a)
common <- intersect(h$pathway,m$pathway)
concordant <- unique(unlist(lapply(a[1:3],function(d){z<-merge(h,d,by='pathway');z$pathway[z$NES.x*z$NES.y>0]})))
all$AbsNES <- abs(all$NES)
all$SignedLogFDR <- sign(all$NES) * -log10(pmax(all$padj, .Machine$double.xmin))
colour_limit <- max(c(1, abs(all$SignedLogFDR[all$pathway %in% common])))
positions <- setNames(c(1,2,3,4.7), labels)
sz <- max(c(3, all$AbsNES[all$pathway %in% common]))
plot_set <- function(ids,name){
 if(!length(ids)) return(invisible(NULL))
 hh <- h[match(ids,h$pathway),]; hh <- hh[order(-abs(hh$NES),hh$pathway),]
 # Human descriptions used consistently across species; GO IDs remain unique.
 desc <- setNames(hh$Description,hh$pathway)
 d <- all[all$pathway %in% ids,]; d$Term <- factor(d$pathway,levels=rev(hh$pathway)); d$Comparison <- factor(d$Comparison,levels=labels)
 d$X <- unname(positions[as.character(d$Comparison)])
 d$Direction <- factor(ifelse(d$NES>0,'Positive NES',ifelse(d$NES<0,'Negative NES','Zero NES')),levels=c('Positive NES','Negative NES','Zero NES'))
 p <- ggplot(d,aes(X,Term)) + geom_vline(xintercept=unname(positions),colour='grey90',linewidth=.5) +
 geom_point(aes(size=AbsNES,colour=SignedLogFDR)) + geom_text(aes(label=sprintf('%.2f',NES)),nudge_x=.13,hjust=0,size=3.3,colour='grey25') +
 scale_x_continuous(breaks=unname(positions),labels=labels,limits=c(.65,5.45),expand=c(0,0),sec.axis=dup_axis(breaks=c(2,4.7),labels=c('Mouse cerebral cortex','Human'),name=NULL)) +
 scale_y_discrete(labels=function(x) vapply(desc[x],function(s) paste(strwrap(s,48),collapse='\n'),character(1))) +
 scale_size_area(name='|NES|',max_size=9,limits=c(0,sz),breaks=c(1.5,2,2.5,3)) +
 scale_colour_gradient2(low='#315A9B',mid='#F2F2F2',high='#B33B2E',midpoint=0,limits=c(-colour_limit,colour_limit),name='Signed -log10(FDR)') +
 labs(x=NULL,y=NULL) + theme_classic(base_size=12) + theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(face='bold',colour='black'),axis.text.x.top=element_text(face='bold',colour='black',margin=margin(b=8)),axis.text.y=element_text(colour='black'),legend.position='right',panel.grid=element_blank())
 height <- max(3.2,1.6+.48*length(ids))
 ggsave(file.path(out,paste0(name,'.pdf')),p,width=12,height=height,bg='white')
 ggsave(file.path(out,paste0(name,'.png')),p,width=12,height=height,dpi=600,bg='white')
 write.csv(d,file.path(out,paste0(name,'_Source_Data.csv')),row.names=FALSE)
}
plot_set(common,'All_Shared_Pathways')
plot_set(concordant,'Concordant_Pathways')
for(i in 1:3){z<-merge(h,a[[i]],by='pathway');plot_set(z$pathway[z$NES.x*z$NES.y>0],paste0('Concordant_Mouse_',gsub(' ','_',labels[i])))}
# Shared significant pathway counts, matched by GO ID.
counts <- do.call(rbind,lapply(1:3,function(i){
 z <- merge(h,a[[i]],by='pathway')
 data.frame(Comparison=labels[i],Direction=c('Common UP','Common DOWN','Opposite direction'),
 Count=c(sum(z$NES.x>0 & z$NES.y>0),sum(z$NES.x<0 & z$NES.y<0),sum(z$NES.x*z$NES.y<0)))
}))
counts$Comparison <- factor(counts$Comparison,levels=labels[1:3])
counts$Direction <- factor(counts$Direction,levels=c('Opposite direction','Common DOWN','Common UP'))
totals <- aggregate(Count~Comparison,counts,sum)
write.csv(counts,file.path(out,'Shared_Pathway_Counts_Source_Data.csv'),row.names=FALSE)
write.csv(totals,file.path(out,'Shared_Pathway_Totals.csv'),row.names=FALSE)
p_counts <- ggplot(counts,aes(Comparison,Count,fill=Direction))+
 geom_col(width=.55)+
 geom_text(aes(label=ifelse(Count>0,as.character(Count),'')),position=position_stack(vjust=.5),size=4,colour='black')+
 geom_text(data=totals,aes(x=Comparison,y=Count,label=Count),inherit.aes=FALSE,vjust=-.55,size=4)+
 scale_fill_manual(values=c('Common UP'='#CC6859','Common DOWN'='#477DA6','Opposite direction'='#AAAAAA'),breaks=c('Common UP','Common DOWN','Opposite direction'),drop=FALSE)+
 scale_y_continuous(breaks=function(x) pretty(x,n=5),expand=expansion(mult=c(0,.15),add=c(0,.5)))+
 labs(x='Mouse cerebral cortex',y='Number of shared pathways',fill=NULL)+
 theme_classic(base_size=13)+theme(legend.position='bottom',axis.text=element_text(colour='black'))
ggsave(file.path(out,'Shared_Pathway_Counts.pdf'),p_counts,width=6.8,height=4.4,bg='white')
ggsave(file.path(out,'Shared_Pathway_Counts.png'),p_counts,width=6.8,height=4.4,dpi=600,bg='white')
# Mouse-reference coverage: denominator is all significant mouse GO BP terms.
coverage <- do.call(rbind,lapply(1:3,function(i){
 z <- a[[i]]; hn <- h$NES[match(z$pathway,h$pathway)]
 do.call(rbind,lapply(c('All','Positive NES','Negative NES'),function(k){
  ix <- switch(k,All=rep(TRUE,nrow(z)), 'Positive NES'=z$NES>0,'Negative NES'=z$NES<0)
  n <- sum(ix); same <- sum(ix & z$NES*hn>0,na.rm=TRUE); opp <- sum(ix & z$NES*hn<0,na.rm=TRUE)
  data.frame(Comparison=labels[i],Mouse_direction=k,Mouse_total=n,Concordant=same,Opposite=opp,Other=n-same-opp,Concordance_pct=if(n>0)100*same/n else NA_real_)
 }))
}))
write.csv(coverage,file.path(out,'Mouse_Reference_Coverage.csv'),row.names=FALSE)
coverage$Comparison <- factor(coverage$Comparison,levels=labels[1:3])
coverage$Mouse_direction <- factor(coverage$Mouse_direction,levels=c('All','Positive NES','Negative NES'))
coverage$Label <- sprintf('%d/%d (%.1f%%)',coverage$Concordant,coverage$Mouse_total,coverage$Concordance_pct)
p_cov <- ggplot(coverage,aes(Comparison,Concordance_pct,fill=Mouse_direction)) + geom_col(width=.55) + geom_text(aes(label=Label),vjust=-.6,size=3.5) + facet_wrap(~Mouse_direction,nrow=1) + scale_fill_manual(values=c('All'='grey45','Positive NES'='#CC6859','Negative NES'='#477DA6')) + scale_y_continuous(limits=c(0,max(20,max(coverage$Concordance_pct,na.rm=TRUE)*1.25)),expand=expansion(mult=c(0,0))) + labs(x=NULL,y='Mouse pathways concordant in UDC-iNs (%)') + theme_classic(base_size=12) + theme(legend.position='none',axis.text.x=element_text(angle=30,hjust=1),strip.background=element_blank())
ggsave(file.path(out,'Mouse_Reference_Coverage.pdf'),p_cov,width=10,height=4,bg='white')
ggsave(file.path(out,'Mouse_Reference_Coverage.png'),p_cov,width=10,height=4,dpi=600,bg='white')
# Two-set Venn diagrams, separated by NES direction.
venn_panel <- function(i, direction) {
 m_i <- a[[i]]
 positive <- direction == "Positive NES"
 mouse <- m_i$pathway[if(positive) m_i$NES>0 else m_i$NES<0]
 human <- h$pathway[if(positive) h$NES>0 else h$NES<0]
 shared <- intersect(mouse,human)
 ids <- sort(union(mouse,human))
 n <- length(shared); nm <- length(mouse); nh <- length(human)
 pct <- if(nm>0) 100*n/nm else NA_real_
 stem <- paste0("Venn_",if(positive) "Positive_" else "Negative_",gsub(" ","_",labels[i]))
 d <- data.frame(GO_ID=ids,Mouse=ids %in% mouse,Human=ids %in% human)
 d$Region <- ifelse(d$Mouse & d$Human,"Shared",ifelse(d$Mouse,"Mouse only","Human only"))
 d$Description <- h$Description[match(ids,h$pathway)]
 missing <- is.na(d$Description); d$Description[missing] <- m_i$Description[match(ids[missing],m_i$pathway)]
 d$Mouse_NES <- m_i$NES[match(ids,m_i$pathway)]; d$Human_NES <- h$NES[match(ids,h$pathway)]
 d$Mouse_FDR <- m_i$padj[match(ids,m_i$pathway)]; d$Human_FDR <- h$padj[match(ids,h$pathway)]
 write.csv(d,file.path(out,paste0(stem,"_Membership.csv")),row.names=FALSE)
 summary <- data.frame(Comparison=labels[i],Direction=direction,Mouse_total=nm,Human_total=nh,Mouse_only=nm-n,Shared=n,Human_only=nh-n,Coverage_pct=pct)
 write.csv(summary,file.path(out,paste0(stem,"_Counts.csv")),row.names=FALSE)
 # Fixed-area schematic circles; disjoint when intersection is empty.
 col <- if(positive) "#CC6859" else "#477DA6"
 centers <- if(n==0) c(-1.06,1.06) else c(-.60,.60)
 theta <- seq(0,2*pi,length.out=361)
 circles <- do.call(rbind,lapply(1:2,function(j) data.frame(x=centers[j]+cos(theta),y=sin(theta),Group=c("Mouse","Human")[j])))
 text_x <- if(n==0) centers else c(-1.02,1.02)
 p <- ggplot(circles,aes(x,y,group=Group)) + geom_polygon(fill=col,alpha=.23,colour=col,linewidth=.7) +
 annotate("text",x=centers,y=1.23,label=c(sprintf("Mouse (n = %d)",nm),sprintf("UDC-iN (n = %d)",nh)),size=3.4) +
 annotate("text",x=text_x,y=0,label=c(nm-n,nh-n),size=5) +
 annotate("text",x=0,y=0,label=if(n==0) "" else as.character(n),size=5,fontface="bold") +
 annotate("text",x=0,y=-1.28,label=if(nm>0) sprintf("Mouse coverage: %d/%d (%.1f%%)",n,nm,pct) else "Mouse coverage: NA",size=3.5) +
 coord_fixed(xlim=c(-2.25,2.25),ylim=c(-1.48,1.5),expand=FALSE) +
 labs(title=labels[i],subtitle=direction) + theme_void(base_size=12) +
 theme(plot.title=element_text(hjust=.5,face="bold"),plot.subtitle=element_text(hjust=.5,colour=col,face="bold"),plot.margin=margin(8,8,8,8))
 ggsave(file.path(out,paste0(stem,".pdf")),p,width=5,height=3.8,bg="white")
 ggsave(file.path(out,paste0(stem,".png")),p,width=5,height=3.8,dpi=600,bg="white")
 list(plot=p,summary=summary)
}
res <- lapply(c("Positive NES","Negative NES"),function(direction) lapply(1:3,function(i) venn_panel(i,direction)))
write.csv(do.call(rbind,lapply(unlist(res,recursive=FALSE),function(z) z$summary)),file.path(out,"Venn_Coverage_Summary.csv"),row.names=FALSE)
# Combined 2 x 3 panel using base grid (no additional packages).
draw_combined <- function(){
 grid::grid.newpage(); grid::pushViewport(grid::viewport(layout=grid::grid.layout(2,3)))
 for(r in 1:2) for(j in 1:3) print(res[[r]][[j]]$plot,vp=grid::viewport(layout.pos.row=r,layout.pos.col=j))
 grid::popViewport()
}
grDevices::pdf(file.path(out,"Venn_All_Comparisons.pdf"),width=15,height=7.6); draw_combined(); grDevices::dev.off()
grDevices::png(file.path(out,"Venn_All_Comparisons.png"),width=15,height=7.6,units="in",res=600,bg="white"); draw_combined(); grDevices::dev.off()

# Record runtime versions for reproducibility.
capture.output(sessionInfo(), file = file.path(out, "R_SessionInfo.txt"))
