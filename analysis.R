# "#E64B35"	"#91D1C2"
# 1.GEO ####
load(file = "E:/DATA/public_data/humon_gtf.RData")
GEO_ID <- "Psoriasis"#
ids <- readRDS(file = "E:/DATA/GSE/GPL/GPL570-54675.rds")
soft <- getGEO(filename ="./rawdata/GSE20521_family.soft.gz") 
GPL_data <- soft@gpls[[gpl_number]]@dataTable@table # GPL14663

GPL_data <- read.table("./rawdata/GPL13497-9755.txt",header = TRUE,fill =T,
                       sep = "\t",comment.char ="#",stringsAsFactors =FALSE,quote ="")
ids <- GPL_data[,c(1,7)]
colnames(ids)[2] <- "Symbol"
ids <- ids %>% filter(Symbol!="")
ids <- ids %>%
  separate(mrna_assignment, into = c("NCBI_ID","database","Symbol","Other"), sep = " // ", extra = "merge")
ids <- ids %>% select(1,4)
ids <- ids %>% filter(str_detect(Symbol,"Mus musculus"))
ids$Symbol <- gsub(".*\\(|\\).*","",ids$Symbol)
saveRDS(ids,file = "E:/DATA/GSE/GPL/GPL13497-9755.rds")
rm(GPL_data)

# library(devtools)
# install_github("jmzeng1314/AnnoProbe")
library(AnnoProbe)
gpl='GPL16956'
probe2gene=idmap(gpl,type='pipe')
head(probe2gene)
ids <- probe2gene
colnames(ids) <- c("ID","Symbol")




# 1-3 GSE30999 ####
gse_num <- "GSE30999" # GSE165004,GSE22490
GSE_data <- getGEO(gse_num, destdir = "./rawdata/", getGPL = F)
pd <- pData(GSE_data[[1]]) 
gpl_number <- GSE_data[[1]]@annotation
exp <- exprs(GSE_data[[1]]) %>% as.data.frame()
# exp <- exp[,Group$sample]
exp <- exp[intersect(rownames(exp),ids$ID),]
nameid <- ids[ids$ID %in% rownames(exp),]
exp <- exp[nameid$ID,]
table(nameid$ID==rownames(exp))
last_data <- cbind(nameid,exp)
last_data[is.na(last_data)] <- 0
last_data <- last_data[,-1]
colnames(last_data)[1] <- "Symbol"
last_data <- last_data[!str_detect(last_data$Symbol," /// ")&!last_data$Symbol=="",]
last_data <- aggregate(. ~ Symbol, data = last_data, mean)
last_data[, 2:ncol(last_data)] <- as.data.frame(lapply(last_data[, 2:ncol(last_data)], as.numeric))
rownames(last_data) <- last_data$Symbol
last_data <- last_data[,-1] 
dim(last_data);range(last_data)
if(max(last_data)>100){
  last2_data <- log2(last_data+1)
}else{last2_data <- last_data}
range(last2_data)
last2_data <- last2_data[rowSums(last2_data>0)>ncol(last2_data)*0.5,]
range(last2_data)
length(intersect(rownames(last2_data),last_gtf$gene_name))
last2_data <- last2_data[intersect(rownames(last2_data),last_gtf$gene_name),]

pd2 <- pd %>% dplyr::select(2,8)
# table(pd2$title)
Group <- ifelse(str_detect(pd2$source_name_ch1,"NL"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
# Group <- ifelse(str_detect(pd2$characteristics_ch1.2,"Normal"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
colnames(Group)[1] <- "group"
Group$group <-  factor(Group$group,levels = c("Control",GEO_ID))  
Group <- rbind(Group[Group$group=="Control",],Group[Group$group==GEO_ID,])
Group <- Group %>%filter(group %in% c("Control", GEO_ID)) %>%as.data.frame()
table(Group$group)
last2_data <- last2_data[,Group$sample]
range(last2_data)
write.csv(last2_data,paste0(gse_num,"_mRNA_Expr_matrix.csv"),quote = F,row.names = T)
write.csv(Group,paste0(gse_num,"_group.csv"),quote = F,row.names = F)
# gse_num <- "GSE77298"
save(last2_data,Group,file = paste0(gse_num,"_matrix.RData"))
rm(last_gtf,exp)
save.image(file = paste0(gse_num,".RData"))
rm(list = ls())

# 1-3 GSE13355 cel####
gse_num <- "GSE13355" 
GSE_data <- getGEO(gse_num, destdir = "./rawdata/", getGPL = F)
pd <- pData(GSE_data[[1]]) 
gpl_number <- GSE_data[[1]]@annotation

#options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
library(Biobase)
library(oligo)
celFiles <- list.celfiles('./rawdata/GSE13355_RAW/',listGzipped = T,full.name=TRUE)
options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
exon_data <- oligo::read.celfiles(celFiles) 
dim(exprs(exon_data)) 
exon_data_rma <- oligo::rma(exon_data)
exp_probe <- Biobase::exprs(exon_data_rma)
dim(exp_probe)
dat <- exp_probe
colnames(dat) <- sapply(strsplit(colnames(dat), "\\."), `[`, 1)
# exp <- exp[,Group$sample]
exp <- dat[intersect(rownames(dat),ids$ID),]
nameid <- ids[ids$ID %in% rownames(exp),]
exp <- exp[nameid$ID,]
table(nameid$ID==rownames(exp))
last_data <- cbind(nameid,exp)
last_data[is.na(last_data)] <- 0
last_data <- last_data[,-1]
colnames(last_data)[1] <- "Symbol"
last_data <- last_data[!str_detect(last_data$Symbol," /// ")&!last_data$Symbol=="",]
last_data <- aggregate(. ~ Symbol, data = last_data, mean)
last_data[, 2:ncol(last_data)] <- as.data.frame(lapply(last_data[, 2:ncol(last_data)], as.numeric))
rownames(last_data) <- last_data$Symbol
last_data <- last_data[,-1] 
dim(last_data);range(last_data)
if(max(last_data)>100){
  last2_data <- log2(last_data+1)
}else{last2_data <- last_data}
range(last2_data)
last2_data <- last2_data[rowSums(last2_data>0)>ncol(last2_data)*0.5,]
range(last2_data)
length(intersect(rownames(last2_data),last_gtf$gene_name))
last2_data <- last2_data[intersect(rownames(last2_data),last_gtf$gene_name),]

pd2 <- pd %>% dplyr::select(2,19)
pd2 <- pd2 %>% dplyr::filter(!str_detect(description,"NN"))
Group <- ifelse(str_detect(pd2$description,"PN"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
# Group <- ifelse(str_detect(pd2$characteristics_ch1.2,"Normal"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
colnames(Group)[1] <- "group"
Group$group <-  factor(Group$group,levels = c("Control",GEO_ID))  
Group <- rbind(Group[Group$group=="Control",],Group[Group$group==GEO_ID,])
Group <- Group %>%filter(group %in% c("Control", GEO_ID)) %>%as.data.frame()
table(Group$group)
last2_data <- last2_data[,Group$sample]
range(last2_data)
write.csv(last2_data,paste0(gse_num,"_mRNA_Expr_matrix.csv"),quote = F,row.names = T)
write.csv(Group,paste0(gse_num,"_group.csv"),quote = F,row.names = F)
# gse_num <- "GSE77298"
save(last2_data,Group,file = paste0(gse_num,"_matrix.RData"))
rm(last_gtf,exp)
save.image(file = paste0(gse_num,".RData"))
rm(list = ls())

# 1-3 GSE14905 ####
gse_num <- "GSE14905" # GSE165004,GSE22490
GSE_data <- getGEO(gse_num, destdir = "./rawdata/", getGPL = F)
pd <- pData(GSE_data[[1]]) 
gpl_number <- GSE_data[[1]]@annotation
exp <- exprs(GSE_data[[1]]) %>% as.data.frame()
# exp <- exp[,Group$sample]
exp <- exp[intersect(rownames(exp),ids$ID),]
nameid <- ids[ids$ID %in% rownames(exp),]
exp <- exp[nameid$ID,]
table(nameid$ID==rownames(exp))
last_data <- cbind(nameid,exp)
last_data[is.na(last_data)] <- 0
last_data <- last_data[,-1]
colnames(last_data)[1] <- "Symbol"
last_data <- last_data[!str_detect(last_data$Symbol," /// ")&!last_data$Symbol=="",]
last_data <- aggregate(. ~ Symbol, data = last_data, mean)
last_data[, 2:ncol(last_data)] <- as.data.frame(lapply(last_data[, 2:ncol(last_data)], as.numeric))
rownames(last_data) <- last_data$Symbol
last_data <- last_data[,-1] 
dim(last_data);range(last_data)
if(max(last_data)>100){
  last2_data <- log2(last_data+1)
}else{last2_data <- last_data}
range(last2_data)
last2_data <- last2_data[rowSums(last2_data>0)>ncol(last2_data)*0.5,]
range(last2_data)
length(intersect(rownames(last2_data),last_gtf$gene_name))
last2_data <- last2_data[intersect(rownames(last2_data),last_gtf$gene_name),]

pd2 <- pd %>% dplyr::select(2,38)
pd2 <- pd2 %>% dplyr::filter(`skin:ch1`!="normal")
Group <- ifelse(str_detect(pd2$`skin:ch1`,"non"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
# Group <- ifelse(str_detect(pd2$characteristics_ch1.2,"Normal"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
colnames(Group)[1] <- "group"
Group$group <-  factor(Group$group,levels = c("Control",GEO_ID))  
Group <- rbind(Group[Group$group=="Control",],Group[Group$group==GEO_ID,])
Group <- Group %>%filter(group %in% c("Control", GEO_ID)) %>%as.data.frame()
table(Group$group)
last2_data <- last2_data[,Group$sample]
range(last2_data)
# write.csv(last2_data,paste0(gse_num,"_mRNA_Expr_matrix.csv"),quote = F,row.names = T)
# write.csv(Group,paste0(gse_num,"_group.csv"),quote = F,row.names = F)
# gse_num <- "GSE77298"
save(last2_data,Group,file = paste0(gse_num,"_matrix.RData"))
rm(last_gtf,exp)
save.image(file = paste0(gse_num,".RData"))
rm(list = ls())

# 1-3 GSE53552 ####
gse_num <- "GSE53552" # GSE165004,GSE22490
GSE_data <- getGEO(gse_num, destdir = "./rawdata/", getGPL = F)
pd <- pData(GSE_data[[1]]) 
gpl_number <- GSE_data[[1]]@annotation

#options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
library(Biobase)
library(oligo)
celFiles <- list.celfiles('./rawdata/GSE53552_RAW/',listGzipped = T,full.name=TRUE)
options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
exon_data <- oligo::read.celfiles(celFiles) 
dim(exprs(exon_data)) 
exon_data_rma <- oligo::rma(exon_data)
exp_probe <- Biobase::exprs(exon_data_rma)
dim(exp_probe)
dat <- exp_probe
colnames(dat) <- sapply(strsplit(colnames(dat), "_"), `[`, 1)

exp <- dat[intersect(rownames(dat),ids$ID),]
nameid <- ids[ids$ID %in% rownames(exp),]
exp <- exp[nameid$ID,]
table(nameid$ID==rownames(exp))
last_data <- cbind(nameid,exp)
last_data[is.na(last_data)] <- 0
last_data <- last_data[,-1]
colnames(last_data)[1] <- "Symbol"
last_data <- last_data[!str_detect(last_data$Symbol," /// ")&!last_data$Symbol=="",]
last_data <- aggregate(. ~ Symbol, data = last_data, mean)
last_data[, 2:ncol(last_data)] <- as.data.frame(lapply(last_data[, 2:ncol(last_data)], as.numeric))
rownames(last_data) <- last_data$Symbol
last_data <- last_data[,-1] 
dim(last_data);range(last_data)
if(max(last_data)>100){
  last2_data <- log2(last_data+1)
}else{last2_data <- last_data}
range(last2_data)
last2_data <- last2_data[rowSums(last2_data>0)>ncol(last2_data)*0.5,]
range(last2_data)
length(intersect(rownames(last2_data),last_gtf$gene_name))
last2_data <- last2_data[intersect(rownames(last2_data),last_gtf$gene_name),]

pd2 <- pd %>% dplyr::select(2,39,40)
pd2 <- pd2 %>% dplyr::filter(`time:ch1`=="pre-dose")
Group <- ifelse(str_detect(pd2$`tissue:ch1`,"non"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
# Group <- ifelse(str_detect(pd2$characteristics_ch1.2,"Normal"),"Control",GEO_ID) %>% as.data.frame() %>% mutate(sample=rownames(pd2))
colnames(Group)[1] <- "group"
Group$group <-  factor(Group$group,levels = c("Control",GEO_ID))  
Group <- rbind(Group[Group$group=="Control",],Group[Group$group==GEO_ID,])
Group <- Group %>%filter(group %in% c("Control", GEO_ID)) %>%as.data.frame()
table(Group$group)
last2_data <- last2_data[,Group$sample]
range(last2_data)
# write.csv(last2_data,paste0(gse_num,"_mRNA_Expr_matrix.csv"),quote = F,row.names = T)
# write.csv(Group,paste0(gse_num,"_group.csv"),quote = F,row.names = F)
# gse_num <- "GSE77298"
save(last2_data,Group,file = paste0(gse_num,"_matrix.RData"))
rm(last_gtf,exp)
save.image(file = paste0(gse_num,".RData"))
rm(list = ls())

# 2-1 DEGs ####
dir.create("./DEGs")
setwd("./DEGs/")
Psoriasis <- list.files("../cleandata/",pattern = "*_matrix.RData")
table(Group$group)
for (i in gsub("_matrix.RData","",Psoriasis)){
  load(paste0("../cleandata/",i,"_matrix.RData"))
  Group <- Group %>% column_to_rownames(var = "sample")
  design <- model.matrix(~0+Group$group)
  # design <- design %>% as.data.frame %>% select(c(2,1))
  colnames(design)<-c("Control","Psoriasis")
  fit <- lmFit(last2_data,design)
  contrast.matrix <- makeContrasts(Psoriasis-Control,levels=design)
  fit2 <- contrasts.fit(fit,contrast.matrix)
  fit2 <- eBayes(fit2)
  options(digits = 4)
  deg <- topTable(fit2,coef=1,adjust="BH",number = dim(last2_data)[1])
  deg <- deg %>% mutate(direction = if_else(adj.P.Val > 0.05 | abs(logFC) < 1, 'stable',
                                            if_else(logFC >= 1,'up', 'down')))
  print(group_by(deg ,direction) %>% summarise(count=n()))
  deg_up <- filter(deg, direction == 'up')
  deg_down <- filter(deg, direction == 'down')
  deg_p <-  filter(deg, direction %in% c('up', 'down'))
  geneFC <- c(rownames(deg_up),rownames(deg_down))
  # write.csv(as.data.frame(deg_p),"DEG_upDown.csv",row.names =T,quote = F)
  # write.csv(as.data.frame(deg),"DEG.csv",row.names =T,quote = F)
  # save.image(file = "./DEGs.RData")
  up <- rownames(deg_up)
  down <- rownames(deg_down)
  save(deg,deg_down,deg_p,deg_up,up,down,file = paste0(i,"_DEGs.RData"))
}
write.csv(as.data.frame(deg_p),"DEG_upDown.csv",row.names =T,quote = F)
write.csv(as.data.frame(deg),"DEG.csv",row.names =T,quote = F)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(ggfun)
library(grid)
library(readxl)
deg$symbol <- rownames(deg)
up_down5 <- deg %>% group_by(direction) %>% slice_max((order_by = abs(logFC)),n=5) %>% filter(direction!="stable")
xmin <- 8
ymin <- 80
down <- 113
up <- 316
cut_FC <- 1
cut_xlim <- 10
ggplot(data=deg,aes(x=logFC,y=-log10(adj.P.Val)))+
  geom_point(alpha=0.6,aes(size=-log10(adj.P.Val),color=logFC))+
  scale_color_gradientn(colours=c("#2166ac","#4393c3","#ffffbf","#de77ae","#c51b7d"),values=seq(0,1,0.2))+
  geom_point(data=up_down5,aes(x=logFC,y=-log10(adj.P.Val),size=-log10(adj.P.Val)),shape=21,color="#000000",fill="#ff7f00")+
  geom_text_repel(data=up_down5,aes(x=logFC,y=-log10(adj.P.Val),label=up_down5$symbol),
                  nudge_x=0.6,box.padding=0.5,nudge_y=1,segment.curvature=-0.1,
                  segment.ncp=3,segment.angle=20)+
  scale_size(range=c(2,10),guide=guide_legend(override.aes=list(fill=NA)))+
  scale_y_continuous(expand=expansion(mult=c(0.1,0.2)))+
  xlim(c(-cut_xlim,cut_xlim))+
  geom_vline(xintercept=c(-cut_FC,cut_FC),lty=4,col="black",lwd=0.8)+
  geom_hline(yintercept=-log10(0.05),lty=4,col="black",lwd=0.8)+
  xlab('log2foldchange')+ylab('-log10(adj.P.Val)')+
  theme_bw()+
  theme(plot.title=element_text(size=15,hjust=0.5),
        legend.background=element_roundrect(color='#808080',linetype=1),
        axis.text=element_text(size=12.5,color="#000000"),
        axis.title=element_text(size=15,color="#000000"))+
  coord_cartesian(clip="off")+
  annotation_custom(grob=grid::segmentsGrob(y0=unit(-10,"pt"),y1=unit(-10,"pt"),
                                            arrow=arrow(angle=45,length=unit(.2,"cm"),ends="first"),
                                            gp=grid::gpar(lwd=3,col="#74add1")),
                    xmin=-xmin,xmax=-(xmin+1),ymin=ymin,ymax=ymin+0.1)+
  annotation_custom(grob=grid::textGrob(label=paste0("Down(",down,")"),gp=grid::gpar(col="#74add1")),
                    xmin=-xmin,xmax=-(xmin+1),ymin=ymin+0.1,ymax=ymin+0.1)+
  annotation_custom(grob=grid::segmentsGrob(y0=unit(-10,"pt"),y1=unit(-10,"pt"),
                                            arrow=arrow(angle=45,length=unit(.2,"cm"),ends="last"),
                                            gp=grid::gpar(lwd=3,col="#d73027")),
                    xmin=xmin,xmax=(xmin+1),ymin=ymin,ymax=ymin+0.1)+
  annotation_custom(grob=grid::textGrob(label=paste0("Up(",up,")"),gp=grid::gpar(col="#d73027")),
                    xmin=xmin,xmax=(xmin+1),ymin=ymin+0.1,ymax=ymin+0.1)
ggsave(filename="volcano_plot.pdf",height=6,width=8)

library(pheatmap)
deg_p
deg_heatmap <- rbind(filter(deg_p, direction == 'up') %>% arrange(desc(abs(logFC))) %>% head(20),
                     filter(deg_p, direction == 'down') %>% arrange(desc(abs(logFC))) %>% head(20))
data_heatmap <- last2_data[rownames(last2_data) %in% rownames(deg_heatmap),]
data_heatmap <- log(data_heatmap+1)
data_heatmap <- as.matrix(data_heatmap)
data_heatmap <- t(scale(t(data_heatmap)))
range(data_heatmap)
# pheatmap(data_heatmap)
rownames(Group) <- NULL
Group <- Group %>% column_to_rownames(var = "sample")
pdf("heatmap.pdf", width = 8, height = 8)
ann_colors = list(group = c("Control"="#82ABA3", "Psoriasis"="#EC8F3F"))
pheatmap(data_heatmap,
         cluster_rows = T,
         scale="none",
         cluster_cols = F,
         fontsize_row = 10,
         fontsize_col = 10,
         show_colnames = FALSE,annotation_col = Group,annotation_colors = ann_colors,
         color = colorRampPalette(c("#4d97cd", "white", "#db6968"))(100),cutree_cols = 2)
dev.off()
Group <- Group %>% rownames_to_column(var = "sample")

# 3 Venn ####
dir.create("./03_Venn/")
setwd("./03_Venn/")
modules_gene <- read.csv("Z:/202606/Psoriasis_HGS-X006019-26-04/GSE228421/12_hdWGCNA/modules_gene.csv",row.names = 1)
scRNA_DEGs <- read.csv("Z:/202606/Psoriasis_HGS-X006019-26-04/GSE228421/13_DEGs/DEG_FC0.25_pval.csv",row.names = 1)
scRNA_up <- scRNA_DEGs[scRNA_DEGs$avg_log2FC>0.25,]
scRNA_down <- scRNA_DEGs[scRNA_DEGs$avg_log2FC<0.25,]
# GSE30999_DEGs.RData 
load("./GSE30999_DEGs.RData")
GSE30999_DEGs <- rownames(deg_p)
GSE30999_up <- rownames(deg_up)
GSE30999_down <- rownames(deg_down)
# load("./GSE14905_DEGs.RData")
# GSE14905_DEGs <- rownames(deg_p)
# GSE14905_up <- rownames(deg_up)
# GSE14905_down <- rownames(deg_down)
load("./GSE13355_DEGs.RData")
GSE13355_DEGs <- rownames(deg_p)
GSE13355_up <- rownames(deg_up)
GSE13355_down <- rownames(deg_down)

gs <- c(intersect(intersect(intersect(GSE30999_up,GSE13355_up),rownames(scRNA_up)),modules_gene$gene_name),
        intersect(intersect(intersect(GSE30999_down,GSE13355_down),
                            rownames(scRNA_down)),modules_gene$gene_name))

venn_up <- list(`GSE30999 up`=GSE30999_up,`GSE13355 up`=GSE13355_up,
                `scRNA up`=rownames(scRNA_up),hdWGCNA=modules_gene$gene_name)
p1 <- ggvenn(venn_up,show_percentage = T,show_elements = F,label_sep = ",",text_size = 4,text_color = "black",
             digits = 1,stroke_color = "white",
             fill_color = c("#8ECFC9","#EC8F3F","#82B0D2","#82ABA3"),# 
             set_name_color = c("#8ECFC9","#EC8F3F","#82B0D2","#82ABA3"),
             set_name_size = 6,stroke_size = 0.5)
pdf(file="venn_up.pdf",width=11.5,height=5.5,onefile=FALSE)
print(p1)
dev.off()
write.csv(data.frame(Symbol=gs),file = "./venn_up.csv",row.names = F,quote = F)

venn_down <- list(`GSE30999 down`=GSE30999_down,`GSE13355 down`=GSE13355_down,
                  `scRNA down`=rownames(scRNA_down),hdWGCNA=modules_gene$gene_name)
p1 <- ggvenn(venn_down,show_percentage = T,show_elements = F,label_sep = ",",text_size = 4,text_color = "black",
             digits = 1,stroke_color = "white",
             fill_color = c("#8ECFC9","#EC8F3F","#82B0D2","#82ABA3"),# 
             set_name_color = c("#8ECFC9","#EC8F3F","#82B0D2","#82ABA3"),
             set_name_size = 6,stroke_size = 0.5)
pdf(file="venn_down.pdf",width=11.5,height=5.5,onefile=FALSE)
print(p1)
dev.off()


library(clusterProfiler)
ID_enrich <- AnnotationDbi::select(org.Hs.eg.db, keys = gs, keytype = "SYMBOL",columns = c('ENTREZID'))
write.csv(as.data.frame(ID_enrich),"./enrich_gene.csv")

de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'hsa', keyType = 'kegg',pAdjustMethod = 'none',pvalueCutoff = 0.05, qvalueCutoff = 0.2)
kegg_ego <- setReadable(de_kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg_data <- kegg_ego@result %>% filter(pvalue<0.05)
utils::write.csv(kegg_data,"./KEGG_enrich.csv")
dim(kegg_data) # 10 

de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                   OrgDb = org.Hs.eg.db,     
                   keyType = "ENTREZID",       
                   ont = 'ALL',               
                   qvalueCutoff = 0.2,       # 0.2-1
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "none",
                   readable=TRUE)
write.csv(as.data.frame(de_ego),"./GO_enrich.csv")
GO_data <- de_ego@result %>% filter(pvalue<0.05)
nrow(GO_data) # 316
dplyr::group_by(GO_data,ONTOLOGY) %>% dplyr::summarise(count=n()) # BP-275,CC-3,MF-38

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
kegg_data2 <- kegg_data2 %>% dplyr::filter(!str_detect(Description,"disease"))
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -pvalue) %>% dplyr::arrange(order_by = pvalue) %>% dplyr::slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-pvalue) %>% dplyr::slice(1:5) %>% dplyr::mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, pvalue) %>%
  dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-1
xaxis_max <- max(-log10(use_pathway$pvalue)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =10.5, height =8)
use_pathway %>%
  ggplot(aes(-log10(pvalue), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.6, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2.3, size =3.5, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,2),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()

# 4 Machine ####
dir.create("../04_Machine")
setwd("../04_Machine/")
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE30999_matrix.RData")
# 4-1 Lasso####
library(pROC)
library(glmnet)
library(tidyr)
library(tidyverse)
lasso.v <- last2_data[gs,]
lasso.v <- t(lasso.v)
table(Group$group)
Case <- names(table(Group$group))[!names(table(Group$group))%in%"Control"]
Control_num<-sum(Group$group=="Control")
Case_num<-sum(Group$group!="Control")
group.v <- c(rep("control",Control_num),rep('case',Case_num)) %>% factor(.,levels = c("control","case"),ordered = F)
design.v <- model.matrix(~factor(group.v))
lasso.v2<-cbind(design.v[,2],lasso.v)
colnames(lasso.v2)[1]<- 'group'
lasso.v2 <- as.matrix(lasso.v2)
rownames(lasso.v2) <- rownames(lasso.v)
# set.seed(62162)
set.seed(5451)
fit_stage.v <-cv.glmnet(lasso.v2[,-1],lasso.v2[,'group'],family="binomial",
                        type.measure="default",nfolds =10, gamma = 1)
fit.v <- fit_stage.v$glmnet.fit
lam = fit_stage.v$lambda.min
coefficients<-coef(fit_stage.v,s=lam)
Active.Index<-coefficients@i
Active.voefficients<-coefficients@x
Active.name.train <- colnames(lasso.v2[,-1])[Active.Index[-1]]
Active.name.train 
pdf(file = "lasso.Binomial.Deviance.pdf",height = 5,width = 7)
par(mgp = c(2.5,1,0),mar=c(4,5,3,3))
plot(fit_stage.v,xlab='Log Lambda',cex.lab = 1)+
  text(x = log(fit_stage.v$lambda.min)-1 ,y = 1.4,
       paste('Lambda.min\n',round(fit_stage.v$lambda.min,3)),cex=1,adj=0.5)+
  text(x = log(fit_stage.v$lambda.1se),y = 1.4,
       paste('Lambda.lse\n',round(fit_stage.v$lambda.1se,3)),cex=1)
dev.off()

pdf(file = "lasso.voefficients.venalty.pdf",height = 5,width = 7)
#par(mgp = c(4,1,0),mai=c(2,2,1,1))
plot(fit.v, xvar="lambda",cex.lab = 1)+
  abline(v = c(log(fit_stage.v$lambda.min), log(fit_stage.v$lambda.1se)),lty=2)+
  text(x = log(fit_stage.v$lambda.min)-0.2 ,y = 0.5,
       paste('Lambda.min\n',round(fit_stage.v$lambda.min,3)),cex=1,adj=0.9)+
  text(x = log(fit_stage.v$lambda.1se) ,y = 0.5 ,
       paste('Lambda.lse\n',round(fit_stage.v$lambda.1se,3)),cex=1,adj=0.9)
dev.off()
write.csv(Active.voefficients, 'lasso_voefficients.csv', row.names = F, quote = FALSE)
write.csv(Active.name.train, 'lasso_gene.csv',row.names = F,quote = FALSE)

# 4-3 Boruta####
library(Boruta)
bor.v <- last2_data[gs,]
bor.v <- data.frame(t(bor.v),check.names = F)
table(Group$group)
Case <- names(table(Group$group))[!names(table(Group$group))%in%"Control"]
Control_num<-sum(Group$group=="Control")
Case_num<-sum(Group$group!="Control")
group.v <- c(rep("control",Control_num),rep('case',Case_num)) %>% factor(.,levels = c("control","case"),ordered = F)
set.seed(866)
bor <- Boruta(bor.v,group.v,doTrace = 3,maxRuns = 200)
print(bor)
par(mar = c(5.1, 4.1, 2.1, 2.1))
pdf(file = "Boruta.pdf",height = 6,width = 12)
plot(bor, las = 2, cex.axis = 0.5,cex.lab=1) 
dev.off()
# plotImpHistory(bor)
sel <- getSelectedAttributes(bor)
print(sel) 
write.csv(sel,"Boruta.csv",row.names = F,quote = F)
# 4-3 SVM ####
library(e1071)
library(caret)
source("E:/DATA/public_data/msvmRFE.R")
data.c <-  as.data.frame(lasso.v2)
set.seed(3669)
svmRFE(data.c, k=10, halve.above=100)
nfold = 10
nrows = nrow(data.c)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))
results = lapply(folds, svmRFE.wrap, data.c, k=10, halve.above=100)
#save(results,file = "result.c.rda")
top.features = WriteFeatures(results, data.c, save=F)
write.csv(top.features,"SVM_Features.csv",row.names = F)

library(doParallel)
library(parallel)

cl<- makeCluster(10)
registerDoParallel(cl)       

set.seed(626)#2222
mydata1c <- foreach(
  i=1:19,         
  .combine=rbind,  
  .packages = c("e1071")
  
) %dopar%  FeatSweep.wrap(i, results, data.c)
stopCluster(cl)
#save(mydata1c,file ='svm-rfe.rdata')
no.info = min(prop.table(table(data.c[,1])))
errors = as.data.frame(mydata1c)
errors = errors$error

pdf(file = "svm_error.pdf",height = 5,width = 5)
PlotErrors(unlist(errors))
dev.off()

fea_gene <- top.features[1:which(unlist(errors)==min(unlist(errors))),1]
write.csv(fea_gene,file="SVM_gene.csv",row.names = F,quote = F)

# 4-4 venn ####
library(ggvenn)
SVM <- read.csv(file = "./SVM_gene.csv")$x
lasso <- read.csv(file = "./lasso_gene.csv")$x
boruta <- read.csv(file = "./Boruta.csv")$x
genes <- intersect(intersect(boruta,lasso),SVM)
# genes <- intersect(boruta,SVM)
# venn_dat <- list(`SVM-RFE`=SVM,Lasso=lasso)
# genes <- intersect(SVM,boruta)
venn_dat <- list(Lasso=lasso,`SVM-RFE`=SVM,Boruta=boruta)
pdf(file="machine_venn_gene.pdf",width=6,height=5.5,onefile=FALSE)
ggvenn(venn_dat,show_percentage = F,show_elements = F,label_sep = ",",text_size = 5,text_color = "black",
       digits = 0,stroke_color = "white",
       fill_color = c("#8ECFC9","#82B0D2","#fd9f6b"), #"#fd9f6b",
       set_name_color = c("#8ECFC9","#82B0D2","#fd9f6b"),
       set_name_size = 8,stroke_size = 0.5)
dev.off()
write.csv(data.frame(Symbol=genes),file = "./machine_venn_gene.csv",row.names = F,quote = F)
# 05 biomarker ####
dir.create("../05_biomarker")
setwd("../05_biomarker")
# 5-1 box ####
genes <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE30999_matrix.RData")
last2_XL <- last2_data
Group_XL <- Group
xl_dat <- last2_XL[genes,Group_XL$sample]
xl_dat <- na.omit(xl_dat)
xl_dat <- xl_dat %>% rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "sample",values_to = "Expr") %>% 
  mutate(id = "GSE30999")
xl_dat <- left_join(xl_dat,Group_XL,by = "sample")
xl_dat <- xl_dat[,-2]
colnames(xl_dat)[3] <- "sample"
xl_dat$group <- factor(xl_dat$group,levels = c('Control','Psoriasis'))
xl_dat$gene <- factor(xl_dat$gene,levels = sort(unique(xl_dat$gene)))
ggplot(xl_dat, aes(x = gene, y = Expr, fill = group)) +
  geom_boxplot(outlier.shape = NA,width = 0.5) +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(color = "black", face = "bold",size = 10),
        axis.ticks.x = element_blank(),legend.position = 'top') +
  xlab('') + ylab('Gene Expression')+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00"),name = ' ') +
  stat_compare_means(aes(group = group),method = "wilcox.test",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y =6,size=7)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE13355_matrix.RData")
YZ_id <- "GSE13355"
yanz_dat <- last2_data[genes,] # 
yanz_dat <- na.omit(yanz_dat) %>% as.data.frame()
yanz_dat <- yanz_dat %>% rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "sample",values_to = "Expr") %>% 
  mutate(id = YZ_id)
yanz_dat <- left_join(yanz_dat,Group,by = "sample")
yanz_dat <- yanz_dat[,-2]
colnames(yanz_dat)[3] <- "sample"
yanz_dat$group <- factor(yanz_dat$group,levels = c('Control','Psoriasis'))
yanz_dat$gene <- factor(yanz_dat$gene,levels = sort(unique(yanz_dat$gene)))
ggplot(yanz_dat, aes(x = gene, y = Expr, fill = group)) +
  geom_boxplot(outlier.shape = NA,width = 0.5) +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(color = "black", face = "bold",size = 10),
        axis.ticks.x = element_blank(),legend.position = 'top') +
  xlab('') + ylab('Gene Expression')+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00"),name = ' ') +
  stat_compare_means(aes(group = group),method = "wilcox.test", # wilcox.test
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y =13,size=5)

load("Z:/202606/PD_HGTCSY-X006012-26-04/cleandata/GSE49036_matrix.RData")
YZ_id2 <- "GSE49036"
yanz_dat2 <- last2_data[genes,] # 
yanz_dat2 <- na.omit(yanz_dat2) %>% as.data.frame()
yanz_dat2 <- yanz_dat2 %>% rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "sample",values_to = "Expr") %>% 
  mutate(id = YZ_id2)
yanz_dat2 <- left_join(yanz_dat2,Group,by = "sample")
yanz_dat2 <- yanz_dat2[,-2]
colnames(yanz_dat2)[3] <- "sample"
yanz_dat2$group <- factor(yanz_dat2$group,levels = c('Control','PD'))
yanz_dat2$gene <- factor(yanz_dat2$gene,levels = sort(unique(yanz_dat2$gene)))
ggplot(yanz_dat2, aes(x = gene, y = Expr, fill = group)) +
  geom_boxplot(outlier.shape = NA,width = 0.5) +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(color = "black", face = "bold",size = 10),
        axis.ticks.x = element_blank(),legend.position = 'top') +
  xlab('') + ylab('Gene Expression')+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00"),name = ' ') +
  stat_compare_means(aes(group = group),method = "t.test", # wilcox.test
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y =13,size=5)


library(ggh4x)
library(ggplot2)
library(reshape2)
library(tidyverse)
library(ggpubr)
library(ggunchained)
# library(devtools)
# install_github("JanCoUnchained/ggunchained")
library(ggunchained)
XUNYAN_day <- rbind(xl_dat,yanz_dat)
# XUNYAN_day <- XUNYAN_day %>% filter(gene %in% c("ATG4D","COMT","HAUS2","MYO1F","PINK1"))
XUNYAN_day$sample <- factor(XUNYAN_day$sample,levels = c("GSE30999",YZ_id))
XUNYAN_day$gene <- factor(XUNYAN_day$gene,levels = sort(unique(XUNYAN_day$gene)))
XUNYAN_day$group <- factor(XUNYAN_day$group,levels = c("Control","Psoriasis"))

pdf(file = "expr_boxplot.pdf",width = 10.5,height = 6.5)
ggplot(XUNYAN_day,aes( x = gene,y = Expr, fill = group)) + 
  geom_split_violin(scale = "width",trim = F)+labs(fill = "Group")+
  geom_boxplot(position = position_dodge(0.25),width=0.2,alpha=0.1,
               color="black",outlier.shape = NA,show.legend = F) + 
  scale_fill_manual(values=alpha(c("#82ABA3","#EC8F3F"),alpha = 0.8))+ 
  facet_grid(. ~ sample,scales = 'free_y',axes = 'all')+
  labs(x="",y="Expression level")+
  theme_bw() +
  theme(#plot.margin=unit(rep(3,4),'lines'), 
    legend.position = 'top',
    text = element_text(size = 16),
    axis.line = element_line(color = "black"),
    axis.title = element_text(size = 20), 
    axis.text.x=element_text(size = 12,angle=45,vjust = 0.5,color = "black",face = "bold"),
    axis.text.y=element_text(size = 12,color = "black"),
    legend.text = element_text(size = 18),
    plot.title=element_text(hjust=0.5),
    legend.title = element_text(size = 18),
    panel.grid = element_blank(),
    strip.text = element_text(color = "black",face = "bold",size = 12)) + 
  stat_compare_means(aes(group = group),method = "t.test", # wilcox.test
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y=max(XUNYAN_day$Expr)+0.7,size=6)
dev.off()

# 5-2 ROC ####
gs <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
library(pROC)
library(ggplot2)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE30999_matrix.RData")
roc_train <- t(last2_data[gs,]) %>% as.data.frame() %>% mutate(group = Group$group)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE13355_matrix.RData")
roc_test <- t(last2_data[gs,]) %>% as.data.frame() %>% mutate(group = Group$group)
roclist <- list("GSE30999"=roc_train,"GSE13355"=roc_test)
roc_result <- list()
auc_txt <- list()
color_sample<- c("#E1822B", "#3575A2", "#FF6347", "#A89BB2", "#82B0D2")
for (i in names(roclist)){
  data <- roclist[[i]]
  roc_result1 <- list()
  auc_txt1 <- c()
  for (h in gs) {
    print(paste0(i,"-",h))
    res <- roc(data$group,as.numeric(data[,h]),aur=TRUE,
               ci=TRUE, 
               smooth=F,#
               levels=c('Control','Psoriasis'))
    TT <- paste("AUC =", round(auc(res), 3),"95%CI:",round(ci(res)[1], 3), "-", round(ci(res)[3], 3))
    roc_result1[[h]] <- res
    auc_txt1 <- c(auc_txt1,TT)
  }
  auc_txt[[i]] <- auc_txt1
  roc_result[[i]] <- roc_result1
}
for (i in names(roc_result)){
  p <- ggroc(roc_result[[i]], legacy.axes = TRUE,size=1) +
    geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color = "#D6DCDB", linetype = 2,size=0.8) +
    theme_minimal() + 
    ggtitle(" ROC Curve") +
    scale_colour_manual(values=c(color_sample[1:5]))+
    theme(#
      plot.title = element_text(hjust = 0.5, size = 18),
      axis.text = element_text(size = 12, colour = "black"),
      axis.title.x = element_text(size = 15),
      axis.title.y = element_text(size = 15),
      plot.background = element_rect(fill = "white"), #
      panel.background = element_rect(fill = "white"), #
      panel.grid = element_blank(),legend.title=element_blank(),
      legend.text = element_text(size = 15),
      legend.position="top") + 
    annotate("text", x = 0.75, y = 0.40, label = auc_txt[[i]][1],color=color_sample[1])+
    annotate("text", x = 0.75, y = 0.35, label = auc_txt[[i]][2],color=color_sample[2])+
    annotate("text", x = 0.75, y = 0.30, label = auc_txt[[i]][3],color=color_sample[3])+
    annotate("text", x = 0.75, y = 0.25, label = auc_txt[[i]][4],color=color_sample[4])+
    annotate("text", x = 0.75, y = 0.20, label = auc_txt[[i]][5],color=color_sample[5])+
    # annotate("text", x = 0.75, y = 0.30, label = auc_txt[[i]][6],color=color_sample[6])+
    # annotate("text", x = 0.75, y = 0.25, label = auc_txt[[i]][7],color=color_sample[7])+
    # annotate("text", x = 0.75, y = 0.20, label = auc_txt[[i]][8],color=color_sample[8])+
    # annotate("text", x = 0.75, y = 0.15, label = auc_txt[[i]][9],color=color_sample[9])+
    # annotate("text", x = 0.75, y = 0.10, label = auc_txt[[i]][10],color=color_sample[10])+
    # annotate("text", x = 0.75, y = 0.05, label = auc_txt[[i]][11],color=color_sample[11])+
    theme(panel.grid = element_blank())
  pdf(file=paste0(i,"_ROC.pdf"),width=7.5,height=7.5)
  print(p)
  dev.off()
}

# 5-3 GSEA ####
dir.create("./GSEA")
setwd("./GSEA")
library(enrichplot)
library(ggplot2)
library(msigdbr)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE30999_matrix.RData")
gs <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
m_t2g <- msigdbr(species = "Homo sapiens", category = "C2") %>%
  dplyr::select(gs_name, entrez_gene)
# head(m_t2g)
m_t2g <- m_t2g %>% dplyr::filter(str_detect(gs_name,"REACTOME"))
length(table(m_t2g$gs_name))
table_c <- last2_data
table_c <- t(table_c)
site <- gs
spearman_s <- cor(table_c,table_c[,site],method = "spe")
spearman_s <- as.data.frame(spearman_s)
spearman_s$SYMBOL <- rownames(spearman_s)
gene = bitr(rownames(spearman_s), fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
spearman_s <- spearman_s %>% left_join(gene,by = "SYMBOL")
spearman_list <- list()
# FABP3-33,FAP-27,ATOX1-43,ADH1B-21
h=612
for (i in colnames(spearman_s)[1:length(gs)]){
  h=h+1
  gene_GSEA <- spearman_s[,c(i,"ENTREZID")]
  gene_GSEA <- gene_GSEA[order(gene_GSEA[,i],decreasing = T),]
  gene_GSEA <- na.omit(gene_GSEA)
  genelist = gene_GSEA[,i]
  names(genelist) = gene_GSEA$ENTREZID
  gsea_res <- GSEA(genelist,
                   TERM2GENE = m_t2g,
                   minGSSize = 10,
                   maxGSSize = 100,
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "none",seed = 1998+h)
  gsea_res2 <- setReadable(gsea_res, 'org.Hs.eg.db', 'ENTREZID')
  write.csv(gsea_res2,file =paste0(i,"_GSEA_results.csv"))
  print(paste0(i,"---",nrow(gsea_res2@result)))
  if (nrow(gsea_res2@result)>6){
    p <- gseaplot2(gsea_res2, geneSetID = 1:6)
  }
  else{p <- gseaplot2(gsea_res2, geneSetID = 1:nrow(gsea_res2@result))}
  p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
    geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
    theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
    guides(color = guide_legend(nrow = 3))
  p[[2]] <- p[[2]] + scale_color_viridis_d()
  p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
  spearman_list[[i]] <- gsea_res2
  pdf(file = paste0(i,"_GSEA.pdf"),width = 8.5,height = 7)
  print(p)
  dev.off()
}
save(spearman_list,file = "./KEGG.RData")

setwd("../REACTOME")
h=324
for (i in colnames(spearman_s)[1:length(gs)]){
  h=h+1
  gene_GSEA <- spearman_s[,c(i,"ENTREZID")]
  gene_GSEA <- gene_GSEA[order(gene_GSEA[,i],decreasing = T),]
  gene_GSEA <- na.omit(gene_GSEA)
  genelist = gene_GSEA[,i]
  names(genelist) = gene_GSEA$ENTREZID
  gsea_res <- GSEA(genelist,
                   TERM2GENE = m_t2g,
                   minGSSize = 10,
                   maxGSSize = 100,
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "none",seed = 1998+h)
  gsea_res2 <- setReadable(gsea_res, 'org.Hs.eg.db', 'ENTREZID')
  write.csv(gsea_res2,file =paste0(i,"_GSEA_results.csv"))
  print(paste0(i,"---",nrow(gsea_res2@result)))
  if (nrow(gsea_res2@result)>6){
    p <- gseaplot2(gsea_res2, geneSetID = 1:6)
  }
  else{p <- gseaplot2(gsea_res2, geneSetID = 1:nrow(gsea_res2@result))}
  p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
    geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
    theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
    guides(color = guide_legend(nrow = 6))
  p[[2]] <- p[[2]] + scale_color_viridis_d()
  p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
  spearman_list[[i]] <- gsea_res2
  pdf(file = paste0(i,"_GSEA.pdf"),width = 12.5,height = 8.5)
  print(p)
  dev.off()
}
save(spearman_list,file = "./REACTOME.RData")

gsea_res2 <- spearman_list[["IFI44"]]
reactome_pathways <- c(
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
  "REACTOME_ANTIVIRAL_MECHANISM_BY_IFN_STIMULATED_GENES",
  "REACTOME_CHEMOKINE_RECEPTORS_BIND_CHEMOKINES",
  "REACTOME_ANTIMICROBIAL_PEPTIDES",
  "REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE",
  "REACTOME_INTERLEUKIN_17_SIGNALING"
)
p <- gseaplot2(gsea_res2, geneSetID = c(which(gsea_res2@result$Description %in% reactome_pathways)))
p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
  geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
  theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
  guides(color = guide_legend(nrow = 3))
p[[2]] <- p[[2]] + scale_color_viridis_d()
p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
pdf(file = paste0("IFI44","_GSEA.pdf"),width = 10.5,height = 7.5)
print(p)
dev.off()

reactome_pathways <- c(
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
  "REACTOME_CELL_JUNCTION_ORGANIZATION",
  "REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE",
  "REACTOME_INTERLEUKIN_17_SIGNALING",
  "REACTOME_ANTIMICROBIAL_PEPTIDES",
  "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT"
)
gsea_res2 <-spearman_list[["GJB6"]]
p <- gseaplot2(gsea_res2, geneSetID = c(which(gsea_res2@result$Description %in% reactome_pathways)))
p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
  geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
  theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
  guides(color = guide_legend(nrow = 3))
p[[2]] <- p[[2]] + scale_color_viridis_d()
p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
pdf(file = paste0("GJB6","_GSEA.pdf"),width = 10.5,height = 7.5)
print(p)
dev.off()


reactome_pathways <- c(
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
  "REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE",
  "REACTOME_INTERLEUKIN_17_SIGNALING",
  "REACTOME_GAP_JUNCTION_TRAFFICKING_AND_REGULATION"
)
gsea_res2 <-spearman_list[["GJB2"]]
p <- gseaplot2(gsea_res2, geneSetID = c(which(gsea_res2@result$Description %in% reactome_pathways)))
p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
  geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
  theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
  guides(color = guide_legend(nrow = 2))
p[[2]] <- p[[2]] + scale_color_viridis_d()
p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
pdf(file = paste0("GJB2","_GSEA.pdf"),width = 10.5,height = 7.5)
print(p)
dev.off()

reactome_pathways <- c(
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
  "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT",
  "REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE",
  "REACTOME_INTERLEUKIN_17_SIGNALING"
)
gsea_res2 <-spearman_list[["CRABP2"]]
p <- gseaplot2(gsea_res2, geneSetID = c(which(gsea_res2@result$Description %in% reactome_pathways)))
p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
  geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
  theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
  guides(color = guide_legend(nrow = 2))
p[[2]] <- p[[2]] + scale_color_viridis_d()
p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
pdf(file = paste0("CRABP2","_GSEA.pdf"),width = 10.5,height = 7.5)
print(p)
dev.off()

reactome_pathways <- c(
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
  "REACTOME_CLEC7A_DECTIN_1_SIGNALING",
  "REACTOME_CHEMOKINE_RECEPTORS_BIND_CHEMOKINES",
  "REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE",
  "REACTOME_ANTIMICROBIAL_PEPTIDES",
  "REACTOME_INTERLEUKIN_17_SIGNALING"
)
gsea_res2 <-spearman_list[["CLEC7A"]]
p <- gseaplot2(gsea_res2, geneSetID = c(which(gsea_res2@result$Description %in% reactome_pathways)))
p[[1]] <- p[[1]] + scale_color_viridis_d(labels = sort(c(unique(p[[1]][["data"]][["Description"]]))))+
  geom_hline(yintercept = 0,color = "grey75", linewidth = 0.8, linetype = 2)+
  theme(legend.position = "top", legend.direction = "horizontal",legend.box = "vertical")+
  guides(color = guide_legend(nrow = 3))
p[[2]] <- p[[2]] + scale_color_viridis_d()
p[[3]] <- p[[3]] + geom_hline(yintercept = 0, color = "steelblue", linewidth = 0.5, linetype = 2)
pdf(file = paste0("CLEC7A","_GSEA.pdf"),width = 10.5,height = 7.5)
print(p)
dev.off()

# 5-4 xCell ####
library(xCell)
load("/data/data1/hanjw/project/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE30999_matrix.RData")
xCell_re <- xCellAnalysis(as.matrix(last2_data))
xCell_re2 <- t(xCell_re)
xCell_re2 <- xCell_re2[Group$sample,]
xCell_re2 <- xCell_re2[,-c(65:67)] %>% as.data.frame()
xCell_re2$group <- Group$group
xCell_re2$sample <- rownames(xCell_re2)
library(reshape)
tmp1 <- melt(xCell_re2)
colnames(tmp1) <- c("Group","Sample","Celltype","Score")
tmp1$Group <- factor(tmp1$Group,levels = c("Control","Psoriasis"))
library(tidyr)
library(RColorBrewer)
library(ggpubr)

mypalette <- colorRampPalette(brewer.pal(8,"Set1"))
library(ggh4x)
pdf('Immune_Cellrate.pdf',height = 8,width = 15)
ggplot(tmp1, aes(Sample, Score, fill = Celltype)) +
  geom_bar(stat = "identity") +
  labs(fill = "Cell Type",x = "",y = "Estimated Proportion") +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.key.size = unit(12, "pt"), 
        legend.position = "right") +
  guides(fill = guide_legend( ncol = 2, byrow = TRUE))+ 
  scale_y_continuous(expand = c(0.01,0)) +
  scale_fill_manual(values = mypalette(64))+
  facet_nested(.~Group,drop=T,scale="free",space="free",switch="x",
               strip =strip_nested(background_x = elem_list_rect(fill =c("#82ABA3","#EC8F3F")),by_layer_x = F))
dev.off()


# df_wide <- dcast(tmp2, Sample ~ Celltype, value.var = "Score")
library(Rmisc)
for (r in c("Psoriasis")){
  tmp2 <- tmp1 %>% filter(Group %in% c("Control",r))
  Group2 <- Group %>% filter(group %in% c("Control",r))
  df_wide <- spread(tmp2, key = "Celltype",value = "Score")
  type=levels(factor(df_wide[,"Group"]))
  comp=combn(type,2)
  my_comparisons=list()
  for(i in 1:ncol(comp)){my_comparisons[[i]]<-comp[,i]}
  ICGGene <- c()
  d <- c()
  for(i in colnames(df_wide)[3:(ncol(df_wide))]){
    # if(sd(ICG2[,i])<0.05){next}
    wilcoxTest <- wilcox.test(df_wide[,i]~ df_wide[,"Group"])
    pvalue <- wilcoxTest$p.value
    c = if_else(pvalue>0.05,"black","#DC0000FF")
    d <- c(d,c)
    if(wilcoxTest$p.value<0.05){
      ICGGene=c(ICGGene,i)
    }
  }
  Data_summary <- summarySE(tmp2, measurevar="Score", groupvars=c("Group","Celltype"))
  p <- ggplot(tmp2, aes(x = Celltype, y = Score,fill = Group))+ 
    labs(y="Score", x =  NULL, title = "Immue Cell Proportion")+ 
    labs(fill = "Group")+
    geom_violin(aes(fill = Group),scale = "width",cex=0.8,trim = F)+
    # geom_boxplot(position = position_dodge(0.8), color="black",width = 0.4, 
    #              outlier.shape = NA,show.legend = F)+
    geom_point(data = Data_summary,aes(x= Celltype, y= Score),pch=19,
               position=position_dodge(0.9),size= 1,show.legend = F)+
    geom_errorbar(data = Data_summary,aes(ymin = Score-ci, ymax= Score+ci), 
                  width= 0.4,position= position_dodge(0.9),color="black",
                  alpha = 0.8,size= 0.5) +
    scale_fill_manual(values = c("#82ABA3","#EC8F3F")) +
    theme_bw() + 
    theme(plot.title = element_text(size = 16,color="black",hjust = 0.5), 
          axis.title.y = element_text(color="black",size=16),
          axis.text.x = element_text(angle = 60, hjust = 1,color=d,size=11),
          axis.text.y = element_text(color="black",size=12),
          panel.grid = element_blank(),
          legend.position = "top",
          legend.text = element_text(size= 12),
          legend.title= element_text(size= 14)) + 
    stat_compare_means(aes(group =  Group),
                       label = "p.signif",
                       method = "wilcox.test",
                       symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                          symbols = c("***", "**", "*", "ns")),
                       hide.ns = F,size=4)
  pdf(file = paste0(r,'_Immune.pdf'),width=16,height = 5)
  print(p)
  dev.off()
}
# 38
res_immue <- t(as.data.frame(xCell_re2[, 1:64])) %>% as.data.frame()
library(Hmisc)
res_immue <- res_immue[,colnames(last2_data)]
identical(colnames(res_immue),colnames(last2_data))
gs <-c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
nc = t(rbind(res_immue,last2_data[gs,]))
nc[1:4,1:4]
# nc <- nc[,-2]
library(psych)
library(ggcor)
library(ggpubr)
cor_hub_imm <- corr.test(nc[,(ncol(nc)-length(gs)+1):ncol(nc)],nc[,1:64],method = "spearman",adjust="BH")
cmt_imm <- cor_hub_imm$r
pmt_imm <- cor_hub_imm$p
write.csv(cmt_imm, file = "hub_DEImmuneCell_cor.csv")
write.csv(pmt_imm, file = "hub_DEImmuneCell_pvalue.csv")
for (n in c(max(cmt_imm),min(cmt_imm))) {
  index <- which(cmt_imm==n)
  row_num <- dim(cmt_imm)[1]
  row_name <- rownames(cmt_imm)
  col_name <- colnames(cmt_imm)
  hit_row_names <- row_name[ifelse(index%%row_num,index%%row_num,row_num)]
  hit_col_names <- amp_samples <- col_name[ceiling(index/row_num)]
  for (i in 1:length(hit_row_names)){
    print(hit_row_names[i])
    print(hit_col_names[i])
    print(paste0("Cor = ",cmt_imm[hit_row_names[i],hit_col_names[i]]))
    print(paste0("Pvalue = ",pmt_imm[hit_row_names[i],hit_col_names[i]]))
    print("=======")
  }
}
# [1] "CRABP2"
# [1] "Neutrophils"
# [1] "Cor = 0.820844578620077"
# [1] "Pvalue = 1.01715664733257e-42"
# [1] "======="
# [1] "CRABP2"
# [1] "Neurons"
# [1] "Cor = -0.775088841886234"
# [1] "Pvalue = 2.5177817060189e-35"
# [1] "======="
pdf(file = "hub_DEImmuneCell_cor.pdf",height=6,width=20)
quickcor(nc[,(ncol(nc)-length(gs)+1):ncol(nc)],nc[,1:64],method="spearman",cor.test = T)+
  #geom_circle2()+
  geom_star(n = 5)+
  theme(text = element_text(size = 13),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 12),
        #legend.position=c(0.9,0.9),
        legend.position="right",
        legend.text=element_text(size = 13))+
  scale_fill_gradient2(low = "#82ABA3", high = "#F77E66")+
  geom_mark(r = NA,size = 2.8) + 
  #geom_cross()+
  scale_size_manual(values = c(2, 0.5, 2)) +
  scale_colour_manual(values = c("#82ABA3", "#F77E66", "#999999"))
dev.off()

# 5-5 Nom####
dir.create("../Nomogram")
setwd("../Nomogram")
Nomogra_data <- roc_train
library(VIM)
library(rms)
library(nomogramFormula)
library(pROC)
library(rmda)
table(Nomogra_data$group)
Control_num <- 58
Case_num <- 58
Nomogra_data$gg <- c(rep(0,Control_num),rep(1,Case_num)) 
# Nom_fit <- glm(formula = formula, data = Nomogra_data,x=T, y=T)
Nomogra_data$gg <- factor(Nomogra_data$gg,levels = c(0,1))
t.data <- datadist(Nomogra_data)
option <- options(datadist = 't.data')
colnames(Nomogra_data)
paste(gs,collapse = "+")
formula <- as.formula(gg ~ CLEC7A+GJB2+CRABP2+GJB6+IFI44)
Nom_fit <- lrm(formula = formula, data = Nomogra_data,x=T, y=T)
Nom_fit
OR <- exp(Nom_fit$coefficients)
OR
Nomogram1 <- nomogram(Nom_fit,
                      fun = function(x)1/(1+exp(-x)),
                      lp=F,
                      fun.at =c(0.01,0.1))
library(regplot)
p <- regplot(Nom_fit, plots=c("violin","boxes"),observation = Nomogra_data[10,],
             center=T,subticks=F,
             points=TRUE,dencol="#2878b5",boxcol="#E6E6E6FF",droplines=T,
             showP=F,interval=NULL,rank = NULL,)
# pdf(file="Nomogram.pdf",width=10,height=6,onefile=FALSE)
plot(Nomogram1,
     xfrac = .25,
     cex.var = 1.4,
     cex.axis = 1,
     tcl = -0.5,
     lmgp = 0.4,
     label.every =3)
# dev.off()

options(option) 
Nom_results <- formula_rd(nomogram = Nomogram1) 
Nomogra_data$points <- points_cal(formula = Nom_results$formula,rd=Nomogra_data)

# model_Roc <- glm(formula = formula,data = Nomogra_data,family = binomial())

Nomogra_data$predvalue <-  predict(Nom_fit, newdata = Nomogra_data)
head(Nomogra_data)

ROC <- roc(Nomogra_data$gg,Nomogra_data$predvalue)
auc(ROC);ci(auc(ROC))
pdf(file="Nomogram_ROC.pdf",width=6,height=6,onefile=FALSE)
plot(1-ROC$specificities,
     ROC$sensitivities,type ="l",
     col="red",
     lty=1,
     xlab ="1-specificity",
     ylab ="sensitivity",
     lwd=2)
legend(0.1, 0.1, 
       paste0("Auc of Nomogram: ", round(auc(ROC),3), " (95%CI ", round(ci(auc(ROC))[1], 3), "-", round(ci(auc(ROC))[3], 3), ")"), 
       col = "red",
       lty = 1, 
       lwd = 2,
       cex = 1,  
       text.width = 1,  
       x.intersp = 0.5,  
       y.intersp = 1.2,  
       bty = "n") 
dev.off()
pdf(file="Nomogram_ROC2.pdf",width=6,height=6,onefile=FALSE)
ggroc(ROC, color = "red", legacy.axes = TRUE) +
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color = "darkgrey", linetype = 4) +
  theme_minimal() + 
  ggtitle(paste0("Nomogra"," ROC Curve")) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    axis.text = element_text(size = 12, colour = "black"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    plot.background = element_rect(fill = "white"), 
    panel.background = element_rect(fill = "white"), 
    panel.grid = element_blank()) + 
  annotate("text", x = 0.75, y = 0.25, label = paste("AUC =", round(auc(ROC), 3))) +
  annotate("text", x = 0.75, y = 0.17, label = paste("95%CI:", round(ci(auc(ROC))[1], 3), "-", round(ci(auc(ROC))[3], 3)))+
  theme(panel.grid = element_blank())
dev.off()

cal <- calibrate(Nom_fit,data=Nomogra_data,method = "boot",B=1000)
pdf(file="Nomogramcal_cal.pdf",width=6,height=6,onefile=FALSE)
plot(cal,xlim=c(0,1.0),ylim=c(0,1.0),
     xlab = "Predicted Probability",
     ylab = "Observed Probability",subtitles=F)
dev.off()
Nomogra_data$gg <- c(rep(0,Control_num),rep(1,Case_num)) 
simple<- decision_curve(formula, data = Nomogra_data,
                        family = binomial(link ='logit'),  
                        thresholds= seq(0,1, by = 0.01), 
                        confidence.intervals = 0.95,  
                        study.design = 'case-control', 
                        population.prevalence = 0.3)  
Nomogra_data$gg <- factor(Nomogra_data$gg,levels = c(0,1),labels = c("Control","T2D"))
pdf(file="Nomogram_DCA.pdf",width=7,height=6,onefile=FALSE)
plot_decision_curve(simple,
                    curve.names=c('Nomogram'), 
                    xlim = c(0,1),
                    cost.benefit.axis = FALSE,
                    col= c('red'),      
                    confidence.intervals=FALSE, 
                    standardize = FALSE,cex=0.3)
dev.off()
pdf(file="Nomogram_CIC.pdf",width=7,height=6,onefile=FALSE)
plot_clinical_impact(simple, 
                     population.size = 1000,
                     cost.benefit.axis =T,#
                     n.cost.benefits =8,
                     col = c('red','blue'),
                     confidence.intervals=F,legend.position = )
dev.off()

# 5-6 GTEX ####

b <- c("hsa00562")
library(KEGGREST)
gs<-keggGet(b)
genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
genelist <- genes[1:length(genes)%%3 ==2] 
gset <- c("hsa00562","NA",genelist)
gset <- gset%>% as.data.frame() %>% t()
write.table(gset,file = "hsa00562.gmt",sep = "\t",row.names = F,col.names = F,quote = F)

GTExsample <- fread(
  file = "Z:/Rscript/GTEX/GTEx Portal.csv",
  sep = ",",
  header = TRUE,
  check.names = FALSE,
  data.table = FALSE  
)

GTExsample$Tissue <- sapply(strsplit(GTExsample$Tissue, "\\ - "), "[", 1)
tissues <- levels(factor(GTExsample$Tissue))
tissues <- c(tissues,"Blood")
gs <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
all <- data.frame()
for(tissue in tissues){
  GTEx_TPM <- fread(
    file = paste0("Z:/Rscript/GTEX/",tissue,"_GTEx_TPM.txt"),
    sep = "\t",
    header = TRUE,
    check.names = FALSE, 
    data.table = TRUE) %>% column_to_rownames(var = "V1")
  GTEx_TPM <- log2(GTEx_TPM+1)
  
  data <- GTEx_TPM[gs,] %>% t() %>% as.data.frame() %>% dplyr::mutate(Tissue=tissue)
  
  library(GSVA)
  gmtFile="./hsa00562.gmt"
  geneSet=getGmt(gmtFile,geneIdType=SymbolIdentifier())
  gsvaPar <- ssgseaParam(as.matrix(GTEx_TPM), geneSet)
  PM_Score <- gsva(gsvaPar, verbose=FALSE)
  PM_Score <- as.data.frame(t(PM_Score))
  colnames(PM_Score) <- "Score"
  
  data$hsa00270 <- PM_Score$Score
  all <- rbind(all,data)
  
}
color_sample <- c("#E1822B", "#3575A2", "#8ECFC9","#FFBE7A","#FA7F6F","#82B0D2","#BEB8DC","#0083bf",
                  "#2878b5","#dcd3ff","#FF4500","#FF6347","#ccb258",
                  "#32B897","#05B9E2","#8983BF","#C76DA2","#c82423","#70bd9a",
                  "#fd9f6b","#6ca267","#1b9e77","#d95f02",
                  "#756fb3","#4cd6fd","#74c97d","#0095ad","#FFA07A","#E7DAD2","#a1d99b")
mytheme <- theme_classic()+
  theme(
    axis.text.x.bottom = element_text(angle = 45,hjust = 1,size = 12,color = "black"),
    axis.text.y.left = element_text(size = 16,color = "black"),
    axis.title.y.left = element_blank(),
    axis.title.x.bottom = element_blank(),
    axis.ticks.length=unit(.2, "cm"),
    plot.title = element_text(size = 18,hjust = 0.5),
    legend.position = "none")
names(color_sample) <- tissues

for(i in gs){
  data <- all[,c(i,"Tissue")]
  colnames(data)[1] <- "Gene"
  p <- ggplot(data,aes(Tissue,Gene))+
    ggdist::stat_halfeye(mapping = aes(fill=Tissue),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=Tissue),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  ggsave(paste0(i,"_GTEX_box.pdf"), plot = p, width = 12.5, height =6.5)
  
  data1 <- all[,c(i,"hsa00270","Tissue")]
  colnames(data1)[1] <- "expression"
  cor_results <- data1 %>%
    group_by(Tissue) %>%
    summarise(
      n = n(),
      r = ifelse(n >= 3, cor(hsa00270, as.numeric(expression), method = "spearman"), NA),
      p = ifelse(n >= 3, cor.test(hsa00270, as.numeric(expression), method = "spearman")$p.value, NA)
    ) %>%
    filter(!is.na(r)) %>%   
    mutate(
      neg_log10_p = -log10(p),
      neg_log10_p = ifelse(is.infinite(neg_log10_p), 100, neg_log10_p),
      group = ifelse(r > 0, "Positive", "Negative")
    )
  
  p <- ggplot(cor_results, aes(x = neg_log10_p, y = r, color = group, label = Tissue)) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 0.5) +
    geom_hline(yintercept = 0.3, linetype = "solid", color = "black", size = 0.5) +
    geom_hline(yintercept = -0.3, linetype = "solid", color = "black", size = 0.5) +
    geom_vline(xintercept = -log10(0.05), linetype = "solid", color = "black", size = 0.5) +
    geom_point(size = 3.5, alpha = 0.8) +
    geom_text_repel(size = 2.5, colour = "black",box.padding = 0.2, point.padding = 0.2,
                    force = 2, max.overlaps = 10, show.legend = FALSE) +
    scale_color_manual(values = c("Positive" = "red", "Negative" = "blue")) +
    labs(
      x = expression(-log[10](P)),
      y = "Correlation (r)",
      title = paste(i, "expression correlation with score across tissues"),
      color = "Correlation"
    ) +
    xlim(0, max(cor_results$neg_log10_p, na.rm = TRUE) * 1.05) +
    ylim(min(cor_results$r, -0.75, na.rm = TRUE), max(cor_results$r, 0.5, na.rm = TRUE)) +
    theme_bw() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 1),  
      legend.position = "top",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(face = "bold")
    )
  ggsave(paste0(i,"_GTEX_Cor.pdf"), plot = p, width = 6.5, height =6.5)
}

write.csv(all,file = "data.csv",quote = F,row.names = T)

# 6 supp1 #####
# 6-1 box ####
genes <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE53552_matrix.RData")
last2_XL <- last2_data
Group_XL <- Group
xl_dat <- last2_XL[genes,Group_XL$sample]
xl_dat <- na.omit(xl_dat)
xl_dat <- xl_dat %>% rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "sample",values_to = "Expr") %>% 
  mutate(id = "GSE53552")
xl_dat <- left_join(xl_dat,Group_XL,by = "sample")
xl_dat <- xl_dat[,-2]
colnames(xl_dat)[3] <- "sample"
xl_dat$group <- factor(xl_dat$group,levels = c('Control','Psoriasis'))
xl_dat$gene <- factor(xl_dat$gene,levels = sort(unique(xl_dat$gene)))
ggplot(xl_dat, aes(x = gene, y = Expr, fill = group)) +
  geom_boxplot(outlier.shape = NA,width = 0.5) +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(color = "black", face = "bold",size = 10),
        axis.ticks.x = element_blank(),legend.position = 'top') +
  xlab('') + ylab('Gene Expression')+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00"),name = ' ') +
  stat_compare_means(aes(group = group),method = "wilcox.test",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y =6,size=7)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE14905_matrix.RData")
YZ_id <- "GSE14905"
yanz_dat <- last2_data[genes,] # 
yanz_dat <- na.omit(yanz_dat) %>% as.data.frame()
yanz_dat <- yanz_dat %>% rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "sample",values_to = "Expr") %>% 
  mutate(id = YZ_id)
yanz_dat <- left_join(yanz_dat,Group,by = "sample")
yanz_dat <- yanz_dat[,-2]
colnames(yanz_dat)[3] <- "sample"
yanz_dat$group <- factor(yanz_dat$group,levels = c('Control','Psoriasis'))
yanz_dat$gene <- factor(yanz_dat$gene,levels = sort(unique(yanz_dat$gene)))
ggplot(yanz_dat, aes(x = gene, y = Expr, fill = group)) +
  geom_boxplot(outlier.shape = NA,width = 0.5) +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(color = "black", face = "bold",size = 10),
        axis.ticks.x = element_blank(),legend.position = 'top') +
  xlab('') + ylab('Gene Expression')+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00"),name = ' ') +
  stat_compare_means(aes(group = group),method = "wilcox.test", # wilcox.test
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y =13,size=5)


library(ggh4x)
library(ggplot2)
library(reshape2)
library(tidyverse)
library(ggpubr)
library(ggunchained)
# library(devtools)
# install_github("JanCoUnchained/ggunchained")
library(ggunchained)
XUNYAN_day <- rbind(xl_dat,yanz_dat)
# XUNYAN_day <- XUNYAN_day %>% filter(gene %in% c("ATG4D","COMT","HAUS2","MYO1F","PINK1"))
XUNYAN_day$sample <- factor(XUNYAN_day$sample,levels = c("GSE53552",YZ_id))
XUNYAN_day$gene <- factor(XUNYAN_day$gene,levels = sort(unique(XUNYAN_day$gene)))
XUNYAN_day$group <- factor(XUNYAN_day$group,levels = c("Control","Psoriasis"))

pdf(file = "expr_boxplot.pdf",width = 10.5,height = 6.5)
ggplot(XUNYAN_day,aes( x = gene,y = Expr, fill = group)) + 
  geom_split_violin(scale = "width",trim = F)+labs(fill = "Group")+
  geom_boxplot(position = position_dodge(0.25),width=0.2,alpha=0.1,
               color="black",outlier.shape = NA,show.legend = F) + 
  scale_fill_manual(values=alpha(c("#82ABA3","#EC8F3F"),alpha = 0.8))+ 
  facet_grid(. ~ sample,scales = 'free_y',axes = 'all')+
  labs(x="",y="Expression level")+
  theme_bw() +
  theme(#plot.margin=unit(rep(3,4),'lines'), 
    legend.position = 'top',
    text = element_text(size = 16),
    axis.line = element_line(color = "black"),
    axis.title = element_text(size = 20), 
    axis.text.x=element_text(size = 12,angle=45,vjust = 0.5,color = "black",face = "bold"),
    axis.text.y=element_text(size = 12,color = "black"),
    legend.text = element_text(size = 18),
    plot.title=element_text(hjust=0.5),
    legend.title = element_text(size = 18),
    panel.grid = element_blank(),
    strip.text = element_text(color = "black",face = "bold",size = 12)) + 
  stat_compare_means(aes(group = group),method = "t.test", # wilcox.test
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c( "***", "**", "*", "ns")),
                     label = "p.signif",label.y=max(XUNYAN_day$Expr)+0.7,size=6)
dev.off()

# 6-2 ROC ####
gs <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
library(pROC)
library(ggplot2)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE53552_matrix.RData")
roc_train <- t(last2_data[gs,]) %>% as.data.frame() %>% mutate(group = Group$group)
load("Z:/202606/Psoriasis_HGS-X006019-26-04/cleandata/GSE14905_matrix.RData")
roc_test <- t(last2_data[gs,]) %>% as.data.frame() %>% mutate(group = Group$group)
roclist <- list("GSE53552"=roc_train,"GSE14905"=roc_test)
roc_result <- list()
auc_txt <- list()
color_sample<- c("#E1822B", "#3575A2", "#FF6347", "#A89BB2", "#82B0D2")
for (i in names(roclist)){
  data <- roclist[[i]]
  roc_result1 <- list()
  auc_txt1 <- c()
  for (h in gs) {
    print(paste0(i,"-",h))
    res <- roc(data$group,as.numeric(data[,h]),aur=TRUE,
               ci=TRUE, 
               smooth=F,#
               levels=c('Control','Psoriasis'))
    TT <- paste("AUC =", round(auc(res), 3),"95%CI:",round(ci(res)[1], 3), "-", round(ci(res)[3], 3))
    roc_result1[[h]] <- res
    auc_txt1 <- c(auc_txt1,TT)
  }
  auc_txt[[i]] <- auc_txt1
  roc_result[[i]] <- roc_result1
}
for (i in names(roc_result)){
  p <- ggroc(roc_result[[i]], legacy.axes = TRUE,size=1) +
    geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color = "#D6DCDB", linetype = 2,size=0.8) +
    theme_minimal() + 
    ggtitle(" ROC Curve") +
    scale_colour_manual(values=c(color_sample[1:5]))+
    theme(#
      plot.title = element_text(hjust = 0.5, size = 18),
      axis.text = element_text(size = 12, colour = "black"),
      axis.title.x = element_text(size = 15),
      axis.title.y = element_text(size = 15),
      plot.background = element_rect(fill = "white"), #
      panel.background = element_rect(fill = "white"), #
      panel.grid = element_blank(),legend.title=element_blank(),
      legend.text = element_text(size = 15),
      legend.position="top") + 
    annotate("text", x = 0.75, y = 0.40, label = auc_txt[[i]][1],color=color_sample[1])+
    annotate("text", x = 0.75, y = 0.35, label = auc_txt[[i]][2],color=color_sample[2])+
    annotate("text", x = 0.75, y = 0.30, label = auc_txt[[i]][3],color=color_sample[3])+
    annotate("text", x = 0.75, y = 0.25, label = auc_txt[[i]][4],color=color_sample[4])+
    annotate("text", x = 0.75, y = 0.20, label = auc_txt[[i]][5],color=color_sample[5])+
    # annotate("text", x = 0.75, y = 0.30, label = auc_txt[[i]][6],color=color_sample[6])+
    # annotate("text", x = 0.75, y = 0.25, label = auc_txt[[i]][7],color=color_sample[7])+
    # annotate("text", x = 0.75, y = 0.20, label = auc_txt[[i]][8],color=color_sample[8])+
    # annotate("text", x = 0.75, y = 0.15, label = auc_txt[[i]][9],color=color_sample[9])+
    # annotate("text", x = 0.75, y = 0.10, label = auc_txt[[i]][10],color=color_sample[10])+
    # annotate("text", x = 0.75, y = 0.05, label = auc_txt[[i]][11],color=color_sample[11])+
    theme(panel.grid = element_blank())
  pdf(file=paste0(i,"_ROC.pdf"),width=7.5,height=7.5)
  print(p)
  dev.off()
}

# GSE228421 ####
# PMC10818132\PMC10933286
mytheme <- theme_classic()+
  theme(
    axis.text.x.bottom = element_text(angle = 45,hjust = 1,size = 14,color = "black"),
    axis.text.y.left = element_text(size = 16,color = "black"),
    axis.title.y.left = element_blank(),
    axis.title.x.bottom = element_blank(),
    axis.ticks.length=unit(.2, "cm"),
    plot.title = element_text(size = 18,hjust = 0.5),
    legend.position = "none")
color_sample<- c("#E1822B", "#3575A2", "#8A9B8C", "#A89BB2", "#BFB59D", "#6F8B5D", "#7E6A9B", "#B87C4C", "#D4D4D4",
                 "#8ECFC9","#fd9f6b","#FF4500","#FF6347","#a1d99b","#82B0D2","#FFC0CB","#FFA07A","#C76DA2","#756fb3","#e5f5e0","#FF8C00")
# color_sample <- c("#1b9e77","#d95f02","#756fb3","#FFBE7A","#FA7F6F","#82B0D2","#BEB8DC","#E7DAD2","#FF8C00","#32B897",
#                   "#2878b5","#8ECFC9","#fd9f6b","#FF4500","#FF6347","#8983BF",
#                   "#C76DA2","#c82423","#9932CC"dd,"#8B008B","#A020F0","#FF00FF","#FFC0CB","#FFA07A","#FFB6C1",
#                   "#E7DAD2","#a1d99b","#e5f5e0","#fd9f6b")

library(Seurat)
library(dplyr)
library(tidyverse)
library(patchwork)
library(data.table)
fs <- list.files('./rawdata/GSE228421_RAW/','^GSM')
samples <- str_split(fs,'_',simplify = T)[,1]
samples
dir.create("./scRNA_data")
lapply(unique(samples),function(x){
  y=fs[grepl(x,fs)]
  folder=paste0("./scRNA_data/", str_split(y[1],'_',simplify = T)[,1])
  dir.create(folder,recursive = T)
  file.copy(paste0("./rawdata/GSE228421_RAW/",y[1]),file.path(folder,"barcodes.tsv.gz"))
  file.copy(paste0("./rawdata/GSE228421_RAW/",y[2]),file.path(folder,"features.tsv.gz"))
  file.copy(paste0("./rawdata/GSE228421_RAW/",y[3]),file.path(folder,"matrix.mtx.gz"))
})

wd <- "./scRNA_data/"
project_name <- list.files(wd)
raw_data_dir <- paste0(wd, project_name)
names(raw_data_dir) <- project_name
singleCell.data <- Read10X(data.dir =raw_data_dir)
singleCell.data <- CreateSeuratObject(counts = singleCell.data$`Gene Expression`,min.cells = 3,min.features = 200)
table(singleCell.data@meta.data$orig.ident)
setwd("./scRNA/")
qsave(singleCell.data, file = "result1.qs")

# ff <- list.files('./rawdata/','matrix.tsv.gz')
# scRNAlist <- list()
# scRNAlist <- lapply(ff,function(x) {
#   counts <- fread(paste0("./rawdata/",x),sep = "\t",nThread = 40) %>% column_to_rownames(var = "V1")
#   sample_name <- unlist(strsplit(x, "[/_]"))[1]
#   colnames(counts) <- gsub("P4-.*_",paste0(sample_name,"_"),colnames(counts))
#   seurat_obj <- CreateSeuratObject(counts = counts,names.delim = "_", min.cells = 3, min.features = 200)
#   return(seurat_obj)
# }) 
# 
# scRNA <- merge(x=scRNAlist[[1]], y=scRNAlist[-1])
# seurat.obj <- JoinLayers(scRNA,assay = "RNA")
# singleCell.data <- seurat.obj
# table(singleCell.data@meta.data$orig.ident)
# qsave(singleCell.data, file = "result2.qs")
# 
# 
# dd <- qread("/data/data1/hanjw/project/202603/NSCLC_HGTCSY-T003008-26-01/scRNA/result1.qs")
# aa <- qread("/data/data1/hanjw/project/202603/NSCLC_HGTCSY-T003008-26-01/scRNA/result2.qs")
# scRNA <- merge(x=aa, y=dd)
# seurat.obj <- JoinLayers(scRNA,assay = "RNA")
# singleCell.data <- seurat.obj
# table(singleCell.data@meta.data$orig.ident)
# qsave(singleCell.data, file = "a_result.qs")

# 1 ZK####
dir.create("1_zhikong")
setwd("./1_zhikong/")
singleCell.data <- qread("../result1.qs")
scRNAlist_before <- list()
singleCell.data[["mt_percent"]] <- PercentageFeatureSet(singleCell.data, pattern = "^MT-")
singleCell.data[["hb_percent"]] <- PercentageFeatureSet(singleCell.data,pattern = "^HB[^(P)]")
plotvln_before <- singleCell.data@meta.data
colnames(plotvln_before)[1] = c("sample") 
# plotvln_before$sample <- sapply(strsplit(rownames(plotvln_before), "_"), `[`, 1)
table(plotvln_before$sample)
names(color_sample) <- unique(plotvln_before$sample)
for (i in c("nCount_RNA","nFeature_RNA","mt_percent","hb_percent")){
  plotvln <- plotvln_before[,c("sample",i)]
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  scRNAlist_before[[i]] <- p
}
violin_before <- CombinePlots(plots = scRNAlist_before,nrow=1,legend='none')
scRNAlist_after <- list()
scRNA1 <- subset(singleCell.data, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & nCount_RNA > 200 &
                   nCount_RNA <30000 & mt_percent < 20 & hb_percent < 1 )
plotvln_after <- scRNA1@meta.data
colnames(plotvln_after)[1] = c("sample") 
# plotvln_after$sample <- sapply(strsplit(rownames(plotvln_after), "_"), `[`, 1)
table(plotvln_after$sample)
names(color_sample) <- unique(plotvln_after$sample)
for (i in c("nCount_RNA","nFeature_RNA","mt_percent","hb_percent")){
  plotvln <- plotvln_after[,c("sample",i)]
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  scRNAlist_after[[i]] <- p
}
violin_after <- CombinePlots(plots = scRNAlist_after,nrow=1,legend='none')
violin_merge <- violin_before/violin_after
ggsave("vlnplot_merge.pdf", plot = violin_merge, width = 17.5, height =10)
qsave(scRNA1,file = "scRNA1.qs")
rm(list = ls())


# 2 Harmony ####
dir.create("../2_gaobian")
setwd("../2_gaobian/")
singleCell.data <- qread("../1_zhikong/scRNA1.qs")
dim(singleCell.data) #29401 116184

gse_number <- "GSE228421"
eSet <- getGEO(gse_number, destdir = '../../rawdata/', getGPL = F)
pd <- pData(eSet[[1]])
# pd2 <- pd[,c(2,45)]
singleCell.data@meta.data$sample <- singleCell.data@meta.data$orig.ident
table(singleCell.data@meta.data$sample)
singleCell.data@meta.data$orig.ident <- "GSE228421"  
table(singleCell.data@meta.data$orig.ident) #116184  
singleCell.data@meta.data <- singleCell.data@meta.data %>% 
  mutate(group= if_else(sample %in% c("GSM7120450","GSM7120454","GSM7120458","GSM7120462","GSM7120466"),"Control","Psoriasis"))
table(singleCell.data@meta.data[["group"]]) # Psoriasis-63757      Control-52427               
library(harmony)
singleCell.data1 <-  singleCell.data%>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData()
pdf(file="Top10_Variable_Genes.pdf",width=10,height=8)
top10 <- head(x=VariableFeatures(object = singleCell.data1),10)
plot1 <- VariableFeaturePlot(object = singleCell.data1)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
# CombinePlots(plots = list(plot1, plot2))
plot2
dev.off()
singleCell.data1 <- RunPCA(singleCell.data1, npcs = 50, verbose = FALSE)
pdf(file="fig1-1.Elbowplot.pdf",width=10,height=8)
ElbowPlot(singleCell.data1,ndims=30)
dev.off()

scRNA1 <- singleCell.data1
table(scRNA1@meta.data$sample)
table(scRNA1@meta.data$orig.ident) #116184         
table(scRNA1@meta.data$group) #Psoriasis-63757     Control-52427              
scRNA1@meta.data$group <- factor(scRNA1@meta.data$group,levels = c("Control","Psoriasis"))

scRNA1 <- scRNA1 %>% RunHarmony("sample", plot_convergence = TRUE)
PC = 30
scRNA1 <- JackStraw(object = scRNA1, num.replicate = 100, dims = PC)
scRNA1 <- ScoreJackStraw(object = scRNA1, dims = 1:PC)
pdf(file="fig1-2.Linear_P.pdf",width=10,height=8)
JackStrawPlot(object =scRNA1, dims = 1:PC)
dev.off()
scRNA2 <- scRNA1
qsave(scRNA2,"Cell_Doublet.qs")
scRNA2 <- qread("./Cell_Doublet.qs")

library(DoubletFinder)
library(dplyr)
makecore <- function(workcore){
  # if(!require(Seurat))install.packages('Seurat')
  # if(!require(future))install.packages('future')
  plan("multisession", workers = workcore)
  # options(future.globals.maxSize= memory*1024*1024**2)
}
makecore(4)
DefaultAssay(scRNA2) <- 'RNA'
sweep.res.list_kidney <- paramSweep(scRNA2, PCs = 1:30,
                                    sct = FALSE)
sweep.stats_kidney <- summarizeSweep(sweep.res.list_kidney, GT = FALSE)
bcmvn_kidney <- find.pK(sweep.stats_kidney)
head(sweep.stats_kidney)
head(bcmvn_kidney)
pK_bcmvn <- bcmvn_kidney$pK[which.max(bcmvn_kidney$BCmetric)] %>% as.character() %>% as.numeric() 
pK_bcmvn  # 0.16
annotations <- scRNA2@meta.data$celltype
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.075*nrow(scRNA2@meta.data))  
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
options(future.globals.maxSize = 10000 * 1024^3)
scRNA2 <- doubletFinder(scRNA2, PCs = 1:30, pN = 0.25, 
                        pK = pK_bcmvn, nExp = nExp_poi, reuse.pANN = F,
                        sct = FALSE)
names(scRNA2@meta.data)
table(scRNA2$DF.classifications_0.25_0.1_8714)  
scRNA2 = RunTSNE(scRNA2,  reduction = "harmony",dims = 1:30)
scRNA2 <- RunUMAP(scRNA2, reduction = "harmony", dims = 1:30)
qsave(scRNA2,"Cell_Doublet.qs")

scRNA2 <- qread("Cell_Doublet.qs")
library(SCP)
# colnames(scRNA2@meta.data)[8]
plot3 <- CellDimPlot(scRNA2,group.by="DF.classifications_0.25_0.1_8714",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = F) +theme(legend.title = element_blank())
plot4 <- CellDimPlot(scRNA2,group.by="DF.classifications_0.25_0.1_8714",reduction="umap",theme_use="theme_blank",
                     palcolor =color_sample,label = F) +theme(legend.title = element_blank())
tSNE_UMAP <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file="figS1.doublets_cell.pdf", height =6.5, width = 15)
print(tSNE_UMAP)
dev.off()
library(ggplot2)
cell.prop <-as.data.frame(prop.table(table(scRNA2$group, scRNA2$DF.classifications_0.25_0.1_8714)))
head(cell.prop)
colnames(cell.prop)<-c("Group","Identification","proportion")  
pdf(file="figS2.doublets_group_proportion.pdf", height =5.5, width = 4.5)
ggplot(cell.prop,aes(Group,proportion,fill=Identification))+
  geom_bar(stat="identity",position="fill")+
  ggtitle("")+
  theme_bw()+scale_fill_manual(values = color_sample)+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))+
  theme( axis.text.x.bottom = element_text(angle = 0,hjust = 0.5,vjust = 1))
dev.off()
scRNA2 <- scRNA2[,scRNA2$DF.classifications_0.25_0.1_8714=='Singlet']
qsave(scRNA2,"Cell_ann_result_afterDoublet.qs")
table(scRNA2@meta.data$orig.ident) #107470          
table(scRNA2@meta.data$group) # Psoriasis-57371 Control-50099         

# 3 Cluster####
dir.create("../3_cluster")
setwd("../3_cluster/")
scRNA1 <- qread("../2_gaobian/Cell_ann_result_afterDoublet.qs")
scRNA2 <- FindNeighbors(scRNA1, reduction = "harmony", dims = 1:30)
seq <- seq(0.1, 0.5, by = 0.1)
for(i in seq){
  scRNA2 <- FindClusters(object = scRNA2, verbose = T, resolution = seq)
}
library(clustree)
pdf('figS1.resolution_SANs.pdf',height = 15, width = 15)
clustree(scRNA2) +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette = "Set1") +
  scale_edge_color_continuous(low = "grey80", high = "red")
dev.off()
table(scRNA2@meta.data$RNA_snn_res.0.1)
scRNA2 <- FindClusters(scRNA2, resolution = 0.1)
scRNA2$seurat_clusters <- scRNA2$RNA_snn_res.0.1
scRNA2$seurat_clusters <- factor(scRNA2$seurat_clusters,levels = 0:13)

scRNA2 = RunTSNE(scRNA2,  reduction = "harmony",dims = 1:30)
plot1 = DimPlot(scRNA2, reduction = "tsne",group.by = "seurat_clusters",cols = color_sample,label = T)
scRNA2 <- RunUMAP(scRNA2, reduction = "harmony", dims = 1:30)
plot2 = DimPlot(scRNA2, reduction = "umap",group.by = "seurat_clusters",cols = color_sample,label = T)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
ggsave(filename = "./tSNE_UMAP_plot.pdf",tSNE_UMAP,wi = 16.5,he = 7)
qsave(scRNA2,"Cell_tsne_cluster_result.qs")

# 4 CellMarker####
dir.create("../4_CellMarker")
setwd("../4_CellMarker/")
scRNA2 <- qread(file = "../3_cluster/Cell_tsne_cluster_result.qs")
table(scRNA2@meta.data$group)
marker <- read_delim("./marker.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE) %>% as.data.frame()
# marker$gene <- str_to_title(marker$gene)
# marker[3,2] <- "Hba-a1"
gene <- marker$gene
scRNA2[["RNA3"]] <- as(object = scRNA2[["RNA"]], Class = "Assay")
pdf(file = "Marker_cluster.pdf", width = 15, height = 9)
DotPlot(scRNA2,features = gene,assay='RNA3')+coord_flip()
dev.off()
# ddd <-subset(scRNA2,seurat_clusters %in% c("2","10","12"))
# singleCell.markersddd <- FindAllMarkers(ddd, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) 


scRNA2 = RenameIdents(scRNA2,"1"="Keratinocytes","2"="Keratinocytes","3"="Keratinocytes","12"="Keratinocytes","13"="Keratinocytes",
                      "8"="Melanocytes","0"="Fibroblasts","5"="Pericyte","4"="Endothelial","10"="Endothelial","11"="AppendageEpi",
                      "7"="T","9"="Mast","6"="Macrophages")
scRNA2$celltype <- scRNA2@active.ident
scRNA2@meta.data$CB <- rownames(scRNA2@meta.data)
# scRNA2@meta.data$CB <- gsub("*_","-",scRNA2@meta.data$CB)
# rownames(scRNA2@meta.data) <- gsub("*_","-",rownames(scRNA2@meta.data))
# names(scRNA2@active.ident) <- gsub("*_","-",names(scRNA2@active.ident))
# colnames(scRNA2@assays$RNA3) <- gsub("*_","-",colnames(scRNA2@assays$RNA3))
table(scRNA2@meta.data$group)
table(scRNA2@meta.data$celltype)
pdf(file = "Marker_cell.pdf", width = 15, height = 9)
DotPlot(scRNA2,features = gene,assay='RNA3')+coord_flip()
dev.off()
qsave(scRNA2, file = "Cell_ann.qs")

source("~/data/public/bubble_split.R")
DefaultAssay(scRNA2) <- "RNA3"
bubble_split(seu.obj = scRNA2,celltype.column = "celltype",
             celltype.order = levels(Idents(scRNA2)),
             group.column = "group",deg = marker,
             rect_color = "red",rect_size = 0.8)
ggsave("Marker_group.pdf",width = 52.5,height = 10.5,units = "cm")

library(Seurat)
library(dplyr)
library(pheatmap)
library(cols4all)
library(ComplexHeatmap)
library(circlize)
aver_dt <- AverageExpression(scRNA2,assays = 'RNA3',
                             features = gene,
                             group.by = 'celltype',
                             slot = 'data') 
aver_dt <- as.data.frame(aver_dt$RNA3)
#ComplexHeatmap
mycol2 <- colorRamp2(c(-2, 0, 2), c("#0da9ce", "white", "#e74a32"))

aver_dtt <- t(scale(t(aver_dt)))
# c4a_gui()
# cols <- c4a('classic10light', 13)
cols <- color_sample[1:9]
cell_anno <- data.frame(cell_anno = colnames(aver_dt),row.names = colnames(aver_dt))
names(cols) <- cell_anno$cell_anno
cell <- data.frame(colnames(aver_dtt))
colnames(cell) <- 'cell'

col_anno <- HeatmapAnnotation(df = cell,
                              show_annotation_name = F,
                              gp = gpar(col = 'white', lwd = 2),
                              col = list(cell = cols))
row_cols <- setNames(rep(cols,times = c(6,4,6,4,6,7,5,4,7)), rownames(aver_dtt))
row_anno <- rowAnnotation(foo = anno_text(rownames(aver_dtt),
                                          location = 0,
                                          just = "left",
                                          gp = gpar(fill = row_cols,
                                                    col = "black",
                                                    fontface = 'italic'),
                                          width = max_text_width(rownames(aver_dtt))*1.25))
pdf("Marker.pdf",width = 10,height = 12)
Heatmap(aver_dtt,
        name = 'expression',
        col = mycol2,
        cluster_columns = F,
        cluster_rows = F,
        column_names_side = c('top'), 
        column_names_rot = 60, 
        row_names_gp = gpar(fontsize = 12, fontface = 'italic'), 
        rect_gp = gpar(col = "white", lwd = 1.5),
        column_names_gp = gpar(fontsize = 18, fontface = "bold"),
        top_annotation = col_anno) + row_anno
dev.off()

plot1 <- DimPlot(scRNA2, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(scRNA2, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
pdf(file = "umapCellMarker.pdf", width = 16, height = 7)
print(tSNE_UMAP)
dev.off()

library(SCP)
plot3 <- CellDimPlot(scRNA2,group.by="celltype",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = T) 
plot4 <- CellDimPlot(scRNA2,group.by="celltype",reduction="umap",palcolor =color_sample,label = T) 
tSNE_UMAP2 <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file = "umapCellMarker2.pdf", width = 16, height = 7)
print(tSNE_UMAP2)
dev.off()

plot5 <- CellDimPlot(scRNA2,group.by="celltype",split.by = 'group',reduction="umap",palcolor =color_sample,label = T) 
pdf(file = "umapCellMarker_group.pdf", width = 20, height = 7)
print(plot5)
dev.off()

table(scRNA2$sample)
prop.table(table(Idents(scRNA2)))
table(Idents(scRNA2), scRNA2$sample)
Cellratio <- prop.table(table(Idents(scRNA2), scRNA2$sample), margin = 2)
Cellratio
Cellratio <- as.data.frame(Cellratio)
colourCount = length(unique(Cellratio$Var1))
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=14),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio$Var1))])
ggsave("Sample_cellpercent.pdf",height=7, width=10)

Cellratio2 <- prop.table(table(Idents(scRNA2), scRNA2$group), margin = 2)
Cellratio2
Cellratio2 <- as.data.frame(Cellratio2)
colourCount = length(unique(Cellratio2$Var1))
library(ggplot2)
ggplot(Cellratio2) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y ='Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=16),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio2$Var1))])
ggsave("Group_cellpercent.pdf",height=7, width=10)

library(ggpubr)
celltype_ratio <- scRNA2@meta.data %>%
  dplyr::group_by(sample, celltype) %>%
  dplyr::summarise(n=n()) %>%
  dplyr::mutate(relative_freq = n/sum(n))
celltype_ratio <- celltype_ratio %>% mutate(Group= if_else(sample %in% c("GSM7120450","GSM7120454","GSM7120458","GSM7120462","GSM7120466"),"Control","Psoriasis"))
celltype_ratio$Group <- factor(celltype_ratio$Group,levels = c("Control","Psoriasis"))
celltype_ratio$celltype <- factor(celltype_ratio$celltype)
write.csv(celltype_ratio,"Cell_sample_Type.csv",row.names = T,quote = F)
table(Idents(scRNA2), scRNA2$orig.ident)
# Keratinocytes     49958
# Melanocytes        2572
# Fibroblasts       21796
# Pericyte           7811
# Endothelial       11327
# AppendageEpi          707
# T                  3178
# Mast               2345
# Macrophages        7776
library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
# remotes::install_github("Japrin/sscVis")
# devtools::install_github("Japrin/STARTRAC")

in.dat <- scRNA2@meta.data
R_oe <- calTissueDist(in.dat,
                      byPatient = F,
                      colname.cluster = "celltype",
                      colname.patient = "stim",
                      colname.tissue = "group",
                      method = "chisq", 
                      min.rowSum = 0) 
R_oe
col_fun <-colorRamp2(c(min(R_oe,na.rm  =  TRUE),1,max(R_oe,na.rm  =TRUE)), 
                     c("#f6f8e6",  "#f9a33e",  "red"))
# col_fun = colorRamp2(c(0,2),c("#f6f8e6","#e65100"))
# R_oe <- R_oe[,c(3,1,2)]
p1 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = T, 
              cluster_rows = T, 
              cluster_columns = F,
              row_names_side = 'right', 
              show_column_names = T,
              show_row_names = T,
              col = col_fun,
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "Ro/e",
                at =  seq(0,max(R_oe),by=0.5),
                labels =  seq(0, max(R_oe),by=0.5)
                # legend_gp = gpar(fill = col_fun(at))
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.2f", R_oe[i, j]), x, y, gp = gpar(fontsize = 8))
              }
)

p2 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = TRUE,
              cluster_rows = T,
              cluster_columns = F,
              row_names_side = 'right',
              # column_names_side = "top", 
              show_column_names = TRUE,
              show_row_names = TRUE,#row_split = 3,
              col = col_fun,
              row_names_gp = gpar(fontsize = 12),
              column_names_gp = gpar(fontsize = 12),
              heatmap_legend_param = list(title = "Ro/e",
                                          at = c(0, max(R_oe)),
                                          labels = c("0", "Max.")  
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {value <- R_oe[i, j]
              symbol <- if(value == 0) {"−"}
              else if(value > 0 & value < 0.2) {"+/−"} 
              else if(value >= 0.2 & value <= 0.8) {"+"} 
              else if(value > 0.8 & value <= 1) {"++"} 
              else if(value > 1) {"+++"}
              grid.text(symbol, x, y, 
                        gp = gpar(fontsize = 10,col = "black"))})
pdf("STARTRAC_Roe.pdf",width = 10,height = 6)
p1+p2
dev.off()

# 5 Scissor####
dir.create("../5_Scissor")
setwd("../5_Scissor/")
library(Scissor)
library(Seurat)
scRNA2 <- qread("../4_CellMarker/Cell_ann.qs")
sel.clust="celltype"
scRNA2 <- SetIdent(scRNA2,value=sel.clust)
table(scRNA2@active.ident)
RUNScissor<-function(bulk_dataset,sc_dataset,phenotype,tag=NULL,alpha=NULL,
                     cutoff=0.2,family=c("gaussian","binomial","cox"),
                     Save_file="Scissor_inputs.RData",Load_file=NULL){
  library(Seurat)
  library(Matrix)
  library(preprocessCore)
  
  if(is.null(Load_file)){
    common<-intersect(rownames(bulk_dataset),rownames(sc_dataset))
    if(length(common)==0){
      stop("Thereisnocommongenesbetweenthegivensingle-cellandbulksamples.")
    }
    
    if(class(sc_dataset)=="Seurat"){
      sc_exprs<-as.matrix(sc_dataset@assays$RNA@layers$data)
      rownames(sc_exprs)<-rownames(sc_dataset)
      colnames(sc_exprs)<-colnames(sc_dataset)
      network<-as.matrix(sc_dataset@graphs$RNA_snn)
    }else{
      sc_exprs<-as.matrix(sc_dataset)
      Seurat_tmp<-CreateSeuratObject(sc_dataset)
      Seurat_tmp<-FindVariableFeatures(Seurat_tmp,selection.method="vst",verbose=FALSE)
      Seurat_tmp<-ScaleData(Seurat_tmp,verbose=FALSE)
      Seurat_tmp<-RunPCA(Seurat_tmp,features=VariableFeatures(Seurat_tmp),verbose=FALSE)
      Seurat_tmp<-FindNeighbors(Seurat_tmp,dims=1:10,verbose=FALSE)
      network<-as.matrix(Seurat_tmp@graphs$RNA_snn)
    }
    
    diag(network)<-0
    network[which(network!=0)]<-1
    dataset0<-cbind(bulk_dataset[common,],sc_exprs[common,])
    dataset0<-as.matrix(dataset0)
    dataset1<-normalize.quantiles(dataset0)
    rownames(dataset1)<-rownames(dataset0)
    colnames(dataset1)<-colnames(dataset0)
    Expression_bulk<-dataset1[,1:ncol(bulk_dataset)]
    Expression_cell<-dataset1[,(ncol(bulk_dataset)+1):ncol(dataset1)]
    X<-cor(Expression_bulk,Expression_cell)
    
    quality_check<-quantile(X)
    print("|**************************************************|")
    print("Performingquality-checkforthecorrelations")
    print("Thefive-numbersummaryofcorrelations:")
    print(quality_check)
    print("|**************************************************|")
    
    if(quality_check[3]<0.01){
      warning("Themediancorrelationbetweenthesingle-cellandbulksamplesisrelativelylow.")
    }
    
    if(family=="binomial"){
      Y<-as.numeric(phenotype)
      z<-table(Y)
      if(length(z)!=length(tag)){
        stop("Thelengthdiffersbetweentagsandphenotypes.PleasecheckScissorinputsandselectedregressiontype.")
      }else{
        print(sprintf("Currentphenotypecontains%d%sand%d%ssamples.",z[1],tag[1],z[2],tag[2]))
        print("Performlogisticregressiononthegivenphenotypes:")
      }
    }
    
    if(family=="gaussian"){
      Y<-as.numeric(phenotype)
      z<-table(Y)
      if(length(z)!=length(tag)){
        stop("Thelengthdiffersbetweentagsandphenotypes.PleasecheckScissorinputsandselectedregressiontype.")
      }else{
        tmp<-paste(z,tag)
        print(paste0("Currentphenotypecontains",paste(tmp[1:(length(z)-1)],collapse=","),",and",tmp[length(z)],"samples."))
        print("Performlinearregressiononthegivenphenotypes:")
      }
    }
    
    if(family=="cox"){
      Y<-as.matrix(phenotype)
      if(ncol(Y)!=2){
        stop("Thesizeofsurvivaldataiswrong.PleasecheckScissorinputsandselectedregressiontype.")
      }else{
        print("Performcoxregressiononthegivenclinicaloutcomes:")
      }
    }
    
    save(X,Y,network,Expression_bulk,Expression_cell,file=Save_file)
  }else{
    load(Load_file)
  }
  
  if(is.null(alpha)){
    alpha<-c(0.005,0.01,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9)
  }
  
  for(i in 1:length(alpha)){
    set.seed(123)
    fit0<-APML1(X,Y,family=family,penalty="Net",alpha=alpha[i],Omega=network,nlambda=100,nfolds=min(10,nrow(X)))
    fit1<-APML1(X,Y,family=family,penalty="Net",alpha=alpha[i],Omega=network,lambda=fit0$lambda.min)
    
    if(family=="binomial"){
      Coefs<-as.numeric(fit1$Beta[2:(ncol(X)+1)])
    }else{
      Coefs<-as.numeric(fit1$Beta)
    }
    
    Cell1<-colnames(X)[which(Coefs>0)]
    Cell2<-colnames(X)[which(Coefs<0)]
    percentage<-(length(Cell1)+length(Cell2))/ncol(X)
    print(sprintf("alpha=%s",alpha[i]))
    print(sprintf("Scissoridentified%dScissor+cellsand%dScissor-cells.",length(Cell1),length(Cell2)))
    print(sprintf("Thepercentageofselectedcellis:%s%%",formatC(percentage*100,format="f",digits=3)))
    
    if(percentage<cutoff){
      break
    }
    cat("\n")
  }
  
  print("|**************************************************|")
  return(list(para=list(alpha=alpha[i],lambda=fit0$lambda.min,family=family),Coefs=Coefs,Scissor_pos=Cell1,Scissor_neg=Cell2))
}
set.seed(515)
sc_dataset <- scRNA2
# sc_dataset <- scRNA2[,sample(1:ncol(scRNA2),round(ncol(scRNA2)/10))]
sc_dataset <- FindNeighbors(sc_dataset,dims=1:30)
table(sc_dataset$celltype)
load("/data/data1/hanjw/project/202606/HGS-X006019-26-04/cleandata/GSE30999_matrix.RData")
exprSet <- last2_data
meta <- Group[,c("group","sample")] %>% column_to_rownames(var = "sample")
colnames(meta) <- "group"
meta <- meta %>% arrange(group)
meta$group <- ifelse(meta$group=="Control","0","1")
class(exprSet)
bulk_dataset<-as.matrix(exprSet)
class(bulk_dataset)
identical(rownames(meta),colnames(exprSet))
phenotype<-as.numeric(meta[,"group"])
table(phenotype)
tag<-c("Control","Psoriasis")

infos1 <- RUNScissor(bulk_dataset,
                     sc_dataset,
                     phenotype,
                     tag=tag,
                     alpha=0.001,
                     cutoff=0.2,
                     family="binomial"
                     
)
qsave(infos1,"infos1.qs")
Scissor_select<-rep(0,ncol(sc_dataset))
names(Scissor_select)<-colnames(sc_dataset)
Scissor_select[infos1$Scissor_pos]<-"Scissor+"
Scissor_select[infos1$Scissor_neg]<-"Scissor-"
sc_dataset<-AddMetaData(sc_dataset,
                        metadata=Scissor_select,
                        col.name="scissor")
tsne_scissor<-DimPlot(sc_dataset,reduction='tsne',group.by='scissor',raster=FALSE,
                      cols=c('grey','#0d1b46','tomato'),pt.size=0.001,order=c("Scissor+","Scissor-"))
umap_scissor<-DimPlot(sc_dataset,reduction='umap',group.by='scissor',raster=FALSE,
                      cols=c('grey','#0d1b46','tomato'),pt.size=0.001,order=c("Scissor+","Scissor-"))
plot1 <- DimPlot(sc_dataset, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(sc_dataset, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
scissor_tSNE_UMAP <- CombinePlots(plots = list(tsne_scissor,plot1,umap_scissor,plot2),nrow=2)
pdf(file="fig1.Scissor_Celltypes.pdf", height = 11.5, width = 14.5)
print(scissor_tSNE_UMAP)
dev.off()

pdf(file="fig2.Scissor_Celltypes_number.pdf", height = 6, width = 18.5)
gplots::balloonplot(table(sc_dataset$celltype,sc_dataset$scissor))
dev.off()

# 6 Findermarker ####
dir.create("./6_Findermarker")
setwd("./6_Findermarker")
scRNA2 <- qread("../4_CellMarker/Cell_ann.qs")
table(scRNA2$group,scRNA2$celltype)
table(scRNA2$celltype)
for(i in unique(scRNA2$celltype)[-1]){
  seurat.hub2 <- subset(x=scRNA2,celltype==i)
  diff_gene <- FindMarkers(seurat.hub2,
                           group.by = "group",
                           assay='RNA',
                           logfc.threshold = 0.25,
                           min.pct = 0.1,
                           test.use = "wilcox",
                           ident.1 = "Psoriasis",
                           ident.2 = "Control")
  Score_DEG <- diff_gene %>% dplyr::mutate(direction=if_else(p_val_adj>0.05|abs(avg_log2FC)<1,'stable',
                                                             if_else(avg_log2FC>= 1,'up', 'down')))
  write.csv(Score_DEG,paste0(i,"_DEGs.csv"))
  
  Score_DEG$symbol <- rownames(Score_DEG)
  library(clusterProfiler)
  ID_enrich <- AnnotationDbi::select(org.Hs.eg.db, keys = Score_DEG[Score_DEG$direction!="stable",7], keytype = "SYMBOL",columns = c('ENTREZID'))
  write.csv(as.data.frame(ID_enrich),paste0(i,"_enrich_gene.csv"))
  
  de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'hsa', keyType = 'kegg',pAdjustMethod = 'BH',pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  kegg_ego <- setReadable(de_kegg, 'org.Hs.eg.db', 'ENTREZID')
  kegg_data <- kegg_ego@result %>% filter(p.adjust<0.05)
  write.csv(kegg_data,paste0(i,"_KEGG.csv"))
  # dim(kegg_data) # 46/41/73
  
  de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                     OrgDb = org.Hs.eg.db,     
                     keyType = "ENTREZID",       
                     ont = 'ALL',               
                     qvalueCutoff = 0.05,       # 0.2-1
                     pvalueCutoff = 0.05,
                     pAdjustMethod = "BH",
                     readable=TRUE)
  write.csv(as.data.frame(de_ego),paste0(i,"_GO.csv"))
}

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
kegg_data2$Description[1] <- "DNA replication_KEGG"
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -pvalue) %>% dplyr::arrange(order_by = pvalue) %>% slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-pvalue) %>% slice(1:5) %>% mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, pvalue) %>%
  mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-1
xaxis_max <- max(-log10(use_pathway$pvalue)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =11.5, height =8.5)
use_pathway %>%
  ggplot(aes(-log10(pvalue), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.6, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2.5, size =3, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,2),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()

EC_DEGlist <- list()
cellfordeg <- c("Keratinocytes","Melanocytes","Fibroblasts","Pericyte","Endothelial","Epithelial","T","Mast","Macrophages")
for (i in cellfordeg){
  diff_gene <- read.csv(file = paste0(i,"_DEGs.csv"),row.names = 1)
  diff_gene <- diff_gene %>% dplyr::mutate(direction=if_else(p_val_adj>0.05|abs(avg_log2FC)<1,'stable',
                                                             if_else(avg_log2FC>= 1,'up', 'down')))
  diff_gene <- diff_gene %>% dplyr::mutate(symbol=rownames(diff_gene),cluster=i)
  print(table(diff_gene$direction))
  # diff_gene <- diff_gene %>% dplyr::filter(direction!="stable")
  EC_DEGlist[[i]] <- diff_gene
}

multiVolcanoPlot = function(dat, color.arr=NULL, onlyAnnotateUp=F,
                            log2Foldchang=1, adjp=0.05, top_marker=5, 
                            max_overlaps=10, ann_x=5,width=0.9){
  library(dplyr)
  library(ggrepel)
  # set default color list
  if(is.null(color.arr)){
    len = length(unique(dat$cluster))
    color.arr=scales::hue_pal()(len)
  }
  
  dat.plot <- dat %>% mutate(
    "significance"=case_when(p_val_adj < adjp & avg_log2FC >= log2Foldchang  ~ 'Up',
                             p_val_adj < adjp & avg_log2FC <= -log2Foldchang  ~ 'Down'))
  tbl = table(dat.plot$significance)
  print( tbl )
  background.dat <- data.frame(
    dat.plot %>% group_by(cluster) %>% filter(avg_log2FC>0) %>%
      summarise("y.localup"=max(avg_log2FC)),
    dat.plot %>% group_by(cluster) %>% filter(avg_log2FC<=0) %>%
      summarise("y.localdown"=min(avg_log2FC)),
    x.local=seq(1:length(unique(dat.plot$cluster)))
  ) %>% select(-cluster.1)
  
  x.number <- background.dat %>% select(cluster, x.local)
  dat.plot <- dat.plot%>% left_join(x.number,by = "cluster")
  
  dat.marked.up <- dat.plot %>% dplyr::filter(significance=="Up") %>%
    dplyr::group_by(cluster) %>% dplyr::arrange(-avg_log2FC) %>%
    dplyr::top_n(top_marker,abs(avg_log2FC))
  dat.marked.down <- dat.plot %>% dplyr::filter(significance=="Down") %>%
    dplyr::group_by(cluster) %>% dplyr::arrange(avg_log2FC) %>%
    dplyr::top_n(top_marker,abs(avg_log2FC))
  dat.marked <- dat.marked.up %>% bind_rows(dat.marked.down)
  dat.infor <- background.dat %>%
    mutate("y.infor"=rep(0,length(cluster)))
  
  vol.plot <- ggplot()+
    geom_col(background.dat,mapping=aes(x.local, y.localup),
             fill="grey80", alpha=0.2, width=0.5, just = 0.5)+
    geom_col(background.dat,mapping=aes(x.local,y.localdown),
             fill="grey80", alpha=0.2, width=0.5, just = 0.5)+
    geom_jitter(dat.plot, mapping=aes(x.local, avg_log2FC, #x= should be number, Not string or factor
                                      color=significance),
                size=0.8, width = 0.4, alpha= 1)+
    scale_color_manual(name="significance", 
                       breaks = c('Up', 'Down'),
                       values = c("#d56e5e", "#5390b5")) + #set color for: Down None   Up
    geom_tile(dat.infor, mapping=aes(x.local, y.infor), #x axis color box
              height = log2Foldchang*1.3,
              fill = color.arr[1:length(unique(dat.plot$cluster))],
              alpha = 0.5,
              width=width) +
    labs(x=NULL,y="log2 Fold change")+
    geom_text(dat.infor, mapping=aes(x.local,y.infor,label=cluster))+
    ggrepel::geom_label_repel(data=if(onlyAnnotateUp) dat.marked.up else dat.marked, #gene symbol, of up group default
                              mapping=aes(x=x.local, y=avg_log2FC, label=symbol),
                              box.padding = unit(0.5, "lines"),   #
                              point.padding = unit(0.8, "lines"), #
                              segment.color = "black",            #
                              show.legend = FALSE,                #
                              max.overlaps = 10000)+
    # ggrepel::geom_label_repel(
    #   data = if(onlyAnnotateUp) dat.marked.up else dat.marked,
    #   mapping = aes(x = x.local, y = avg_log2FC, label = symbol),
    #   box.padding = unit(0.5, "lines"),
    #   point.padding = unit(0.8, "lines"),
    #   segment.color = "black",
    #   show.legend = FALSE,
    #   max.overlaps = 10000,
    # )+
    annotate("text", x=ann_x, y=max(background.dat$y.localup)+2,size=6,
             label=paste0("|log2FC|>=", log2Foldchang, " & pvalue<", adjp))+
    theme_classic(base_size = 12)+
    theme(
      axis.title = element_text(size = 13, color = "black"),
      axis.text = element_text(size = 15, color = "black"),
      axis.line.y = element_line(color = "black", size = 0.8),
      #
      axis.line.x = element_blank(), #no x axis line
      axis.ticks.x = element_blank(), #no x axis ticks
      axis.title.x = element_blank(), #
      axis.text.x = element_blank(),
      #
      legend.spacing.x = unit(0.1,'cm'),
      legend.key.width = unit(0.5,'cm'),
      legend.key.height = unit(0.5,'cm'),
      legend.background = element_blank(),
      legend.box = "horizontal",
      legend.position = c(0.6, 0.85),legend.justification = c(1,0)
    )+
    guides(color=guide_legend(override.aes = list(size=6), title="Change",direction = "horizontal"))
  
  vol.plot
}
EC_all <- do.call(rbind, EC_DEGlist)
EC_all$cluster <- factor(EC_all$cluster,levels =c("Keratinocytes","Melanocytes","Fibroblasts","Pericyte","Endothelial","Epithelial","T","Mast","Macrophages"))
color.pals <- color_sample
pdf(file="volcano.pdf",width=10.5,height=7.5,onefile=FALSE)
multiVolcanoPlot(EC_all, color.pals,top_marker=0)
dev.off()

ff <- table(EC_all$cluster,EC_all$direction) %>% as.data.frame()
ff <- ff %>% dplyr::filter(Var2!="stable")
ff$Var1 <- factor(ff$Var1,
                  levels=c("Keratinocytes","Melanocytes","Fibroblasts","Pericyte","Endothelial","Epithelial","T","Mast","Macrophages"),
                  labels = c("Keratinocytes","Melanocytes","Fibroblasts","Pericyte","Endothelial","AppendageEpi","T","Mast","Macrophages"))
p <- ggplot(ff, aes(fill = Var2, y = Var1, x = Freq)) +
  geom_bar(position = 'stack', stat = 'identity')+
  geom_text(aes(label = Freq), 
            position = position_stack(vjust = 0.5), 
            color = "black", size = 2, fontface = "bold") +
  
  scale_fill_manual(
    values = c("up" = "#E74C3C", "down" = "#3498DB"))+
  
  labs(
    x = "Number of Differential Genes",y="",
    fill = NULL
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 13),
    axis.text.y = element_text(color = color_sample),
    legend.position = "top",
    # panel.grid.major.x = element_line(linetype = "dashed", color = "grey80"),
    panel.grid.major.y = element_blank()   
  )
ggsave(filename = "./DEGs_number.pdf",p,wi = 7.5,he = 5.5)

# 7 Keratinocytes####
dir.create("../7_Keratinocytes/")
setwd("../7_Keratinocytes/")
scRNA2 <- qread("../4_CellMarker/Cell_ann.qs")
sig_cell <- "Keratinocytes"
seurat.hub <- subset(x=scRNA2,celltype=="Keratinocytes")
qsave(seurat.hub, file = paste0(sig_cell,".qs"))
seurat.hub <- qread(paste0(sig_cell,".qs"))
seurat.hub <- FindNeighbors(seurat.hub, reduction = "harmony", dims = 1:30)
seq <- seq(0.1, 0.5, by = 0.1)
for(i in seq){
  seurat.hub <- FindClusters(object = seurat.hub, verbose = T, resolution = seq)
}
table(seurat.hub@meta.data$RNA_snn_res.0.1)
seurat.hub <- FindClusters(seurat.hub, resolution = 0.1)
seurat.hub$seurat_clusters <- seurat.hub$RNA_snn_res.0.1

seurat.hub = RunTSNE(seurat.hub,  reduction = "harmony",dims = 1:30)
plot1 = DimPlot(seurat.hub, reduction = "tsne",group.by = "seurat_clusters",cols = color_sample,label = T)
seurat.hub <- RunUMAP(seurat.hub, reduction = "harmony", dims = 1:30)
plot2 = DimPlot(seurat.hub, reduction = "umap",group.by = "seurat_clusters",cols = color_sample,label = T)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
ggsave(filename = "./tSNE_UMAP_plot.pdf",tSNE_UMAP,wi = 12,he = 5.5)
qsave(seurat.hub,"Cell_tsne_cluster_result.qs")

seurat.hub <- qread(file = "./Cell_tsne_cluster_result.qs")
# table(seurat.hub@meta.data$group)
marker <- read_delim("./marker.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE) %>% as.data.frame()
gene <- marker$gene
pdf(file = "Marker_cluster.pdf", width = 10, height = 6.5)
DotPlot(seurat.hub,features = gene,assay='RNA')+coord_flip()
dev.off()
seurat.hub = RenameIdents(seurat.hub,"2"="Basal","0"="Spinosum","1"="Spinosum","4"="Spinosum","5"="Spinosum","7"="Spinosum",
                          "6"="EMT","3"="Mitotic")
seurat.hub$celltype <- seurat.hub@active.ident
seurat.hub@meta.data$CB <- rownames(seurat.hub@meta.data)
# scRNA2@meta.data$CB <- gsub("*_","-",scRNA2@meta.data$CB)
# rownames(scRNA2@meta.data) <- gsub("*_","-",rownames(scRNA2@meta.data))
# names(scRNA2@active.ident) <- gsub("*_","-",names(scRNA2@active.ident))
# colnames(scRNA2@assays$RNA3) <- gsub("*_","-",colnames(scRNA2@assays$RNA3))
table(seurat.hub@meta.data$group)
table(seurat.hub@meta.data$celltype)
pdf(file = "Marker_cell.pdf", width = 7.5, height = 4.5)
DotPlot(seurat.hub,features = gene,assay='RNA')+coord_flip()
dev.off()
qsave(seurat.hub, file = "Cell_ann.qs")

source("~/data/public/bubble_split.R")
seurat.hub[["RNA3"]] <- as(object = seurat.hub[["RNA"]], Class = "Assay")
DefaultAssay(seurat.hub) <- "RNA3"
bubble_split(seu.obj = seurat.hub,celltype.column = "celltype",
             celltype.order = levels(Idents(seurat.hub)),
             group.column = "group",deg = marker,
             rect_color = "red",rect_size = 0.8)
ggsave("Marker_group.pdf",width = 42.5,height =8.5,units = "cm")
table(Idents(seurat.hub), seurat.hub$orig.ident)
# Basal        10876
# Spinosum     33300
# EMT            315
# Mitotic       5467

library(Seurat)
library(dplyr)
library(pheatmap)
library(cols4all)
library(ComplexHeatmap)
library(circlize)
aver_dt <- AverageExpression(seurat.hub,assays = 'RNA3',
                             features = gene,
                             group.by = 'celltype',
                             slot = 'data') 
aver_dt <- as.data.frame(aver_dt$RNA3)
#ComplexHeatmap
mycol2 <- colorRamp2(c(-2, 0, 2), c("#0da9ce", "white", "#e74a32"))

aver_dtt <- t(scale(t(aver_dt)))
# c4a_gui()
# cols <- c4a('classic10light', 13)
cols <- color_sample[1:4]
cell_anno <- data.frame(cell_anno = colnames(aver_dt),row.names = colnames(aver_dt))
names(cols) <- cell_anno$cell_anno
cell <- data.frame(colnames(aver_dtt))
colnames(cell) <- 'cell'

col_anno <- HeatmapAnnotation(df = cell,
                              show_annotation_name = F,
                              gp = gpar(col = 'white', lwd = 2),
                              col = list(cell = cols))
row_cols <- setNames(rep(cols,times = c(6,6,5,6)), rownames(aver_dtt))
row_anno <- rowAnnotation(foo = anno_text(rownames(aver_dtt),
                                          location = 0,
                                          just = "left",
                                          gp = gpar(fill = row_cols,
                                                    col = "black",
                                                    fontface = 'italic'),
                                          width = max_text_width(rownames(aver_dtt))*1.25))
pdf("Marker.pdf",width = 8,height = 6)
Heatmap(aver_dtt,
        name = 'expression',
        col = mycol2,
        cluster_columns = F,
        cluster_rows = F,
        column_names_side = c('top'), 
        column_names_rot = 60, 
        row_names_gp = gpar(fontsize = 12, fontface = 'italic'), 
        rect_gp = gpar(col = "white", lwd = 1.5),
        column_names_gp = gpar(fontsize = 18, fontface = "bold"),
        top_annotation = col_anno) + row_anno
dev.off()


plot1 <- DimPlot(seurat.hub, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(seurat.hub, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
pdf(file = "umapCellMarker.pdf", width = 12, height = 4.5)
print(tSNE_UMAP)
dev.off()

library(SCP)
plot3 <- CellDimPlot(seurat.hub,group.by="celltype",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = T) 
plot4 <- CellDimPlot(seurat.hub,group.by="celltype",reduction="umap",palcolor =color_sample,label = T) 
tSNE_UMAP2 <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file = "umapCellMarker2.pdf", width = 10, height = 4.5)
print(tSNE_UMAP2)
dev.off()

table(seurat.hub$sample)
prop.table(table(Idents(seurat.hub)))
table(Idents(seurat.hub), seurat.hub$sample)
Cellratio <- prop.table(table(Idents(seurat.hub), seurat.hub$sample), margin = 2)
Cellratio
Cellratio <- as.data.frame(Cellratio)
colourCount = length(unique(Cellratio$Var1))
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=14),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio$Var1))])
ggsave("Sample_cellpercent.pdf",height=7, width=10)

Cellratio2 <- prop.table(table(Idents(seurat.hub), seurat.hub$group), margin = 2)
Cellratio2
Cellratio2 <- as.data.frame(Cellratio2)
colourCount = length(unique(Cellratio2$Var1))
library(ggplot2)
ggplot(Cellratio2) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y ='Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=16),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio2$Var1))])
ggsave("Group_cellpercent.pdf",height=7, width=10)


library(ggpubr)
celltype_ratio <- seurat.hub@meta.data %>%
  group_by(sample, celltype) %>%
  summarise(n=n()) %>%
  mutate(relative_freq = n/sum(n))
celltype_ratio <- celltype_ratio %>% 
  mutate(Group= if_else(sample %in%c("GSM7120450","GSM7120454","GSM7120458","GSM7120462","GSM7120466"),"Control","Psoriasis"))
celltype_ratio$Group <- factor(celltype_ratio$Group,levels = c("Control","Psoriasis"))
celltype_ratio$celltype <- factor(celltype_ratio$celltype)
write.csv(celltype_ratio,"Cell_sample_Type.csv",row.names = T,quote = F)
table(Idents(seurat.hub), seurat.hub$orig.ident)


library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
# remotes::install_github("Japrin/sscVis")
# devtools::install_github("Japrin/STARTRAC")

in.dat <- seurat.hub@meta.data
R_oe <- calTissueDist(in.dat,
                      byPatient = F,
                      colname.cluster = "celltype",
                      colname.patient = "stim",
                      colname.tissue = "group",
                      method = "chisq", 
                      min.rowSum = 0) 
R_oe
col_fun <-colorRamp2(c(min(R_oe,na.rm  =  TRUE),1,max(R_oe,na.rm  =TRUE)), 
                     c("#f6f8e6",  "#f9a33e",  "red"))
# col_fun = colorRamp2(c(0,2),c("#f6f8e6","#e65100"))
# R_oe <- R_oe[,c(3,1,2)]
p1 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = T, 
              cluster_rows = T, 
              cluster_columns = F,
              row_names_side = 'right', 
              show_column_names = T,
              show_row_names = T,
              col = col_fun,
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "Ro/e",
                at =  seq(0,max(R_oe),by=0.5),
                labels =  seq(0, max(R_oe),by=0.5)
                # legend_gp = gpar(fill = col_fun(at))
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.2f", R_oe[i, j]), x, y, gp = gpar(fontsize = 8))
              }
)

p2 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = TRUE,
              cluster_rows = T,
              cluster_columns = F,
              row_names_side = 'right',
              # column_names_side = "top", 
              show_column_names = TRUE,
              show_row_names = TRUE,#row_split = 3,
              col = col_fun,
              row_names_gp = gpar(fontsize = 12),
              column_names_gp = gpar(fontsize = 12),
              heatmap_legend_param = list(title = "Ro/e",
                                          at = c(0, max(R_oe)),
                                          labels = c("0", "Max.")  
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {value <- R_oe[i, j]
              symbol <- if(value == 0) {"−"}
              else if(value > 0 & value < 0.2) {"+/−"} 
              else if(value >= 0.2 & value <= 0.8) {"+"} 
              else if(value > 0.8 & value <= 1) {"++"} 
              else if(value > 1) {"+++"}
              grid.text(symbol, x, y, 
                        gp = gpar(fontsize = 10,col = "black"))})
pdf("STARTRAC_Roe.pdf",width = 10,height = 6)
p1+p2
dev.off()
# 8 scMetabolism ####
dir.create('../8_scMetabolism')
setwd('../8_scMetabolism/')
library(scMetabolism)
library(tidyverse)
library(rsvd)
library(Seurat)
library(pheatmap)
library(ComplexHeatmap)
library(ggsci)
library(qs)
scRNA2 <- qread("../7_Keratinocytes/Cell_ann.qs")
Idents(scRNA2) <- 'celltype'
sel.clust="celltype"

sc.metabolism.SeuratV5 <- function (obj, method = "VISION", imputation = F, ncores = 2, 
                                    metabolism.type = "KEGG") 
{
  countexp <- GetAssayData(obj, layer='counts')
  countexp <- data.frame(as.matrix(countexp))
  signatures_KEGG_metab <- system.file("data", "KEGG_metabolism_nc.gmt", 
                                       package = "scMetabolism")
  signatures_REACTOME_metab <- system.file("data", "REACTOME_metabolism.gmt", 
                                           package = "scMetabolism")
  if (metabolism.type == "KEGG") {
    gmtFile <- signatures_KEGG_metab
    cat("Your choice is: KEGG\n")
  }
  if (metabolism.type == "REACTOME") {
    gmtFile <- signatures_REACTOME_metab
    cat("Your choice is: REACTOME\n")
  }
  if (imputation == F) {
    countexp2 <- countexp
  }
  if (imputation == T) {
    cat("Start imputation...\n")
    cat("Citation: George C. Linderman, Jun Zhao, Yuval Kluger. Zero-preserving imputation of scRNA-seq data using low-rank approximation. bioRxiv. doi: https://doi.org/10.1101/397588 \n")
    result.completed <- alra(as.matrix(countexp))
    countexp2 <- result.completed[[3]]
    row.names(countexp2) <- row.names(countexp)
  }
  cat("Start quantify the metabolism activity...\n")
  if (method == "VISION") {
    library(VISION)
    n.umi <- colSums(countexp2)
    scaled_counts <- t(t(countexp2)/n.umi) * median(n.umi)
    vis <- Vision(scaled_counts, signatures = gmtFile)
    options(mc.cores = ncores)
    vis <- analyze(vis)
    signature_exp <- data.frame(t(vis@SigScores))
  }
  if (method == "AUCell") {
    library(AUCell)
    library(GSEABase)
    cells_rankings <- AUCell_buildRankings(as.matrix(countexp2), 
                                           nCores = ncores, plotStats = F)
    geneSets <- getGmt(gmtFile)
    cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)
    signature_exp <- data.frame(getAUC(cells_AUC))
  }
  if (method == "ssGSEA") {
    library(GSVA)
    library(GSEABase)
    geneSets <- getGmt(gmtFile)
    gsva_es <- gsva(as.matrix(countexp2), geneSets, method = c("ssgsea"), 
                    kcdf = c("Poisson"), parallel.sz = ncores)
    signature_exp <- data.frame(gsva_es)
  }
  if (method == "ssGSEA") {
    library(GSVA)
    library(GSEABase)
    geneSets <- getGmt(gmtFile)
    gsva_es <- gsva(as.matrix(countexp2), geneSets, method = c("gsva"), 
                    kcdf = c("Poisson"), parallel.sz = ncores)
    signature_exp <- data.frame(gsva_es)
  }
  cat("\nPlease Cite: \nYingcheng Wu, Qiang Gao, et al. Cancer Discovery. 2021. \nhttps://pubmed.ncbi.nlm.nih.gov/34417225/   \n\n")
  obj@assays$METABOLISM$score <- signature_exp
  obj
}

Idents(scRNA2) <- "celltype"
res <-sc.metabolism.SeuratV5(obj = scRNA2,
                             method = "AUCell", 
                             imputation =F, ncores = 10,
                             metabolism.type = "KEGG") 
DimPlot.metabolismV5 <- function (obj, pathway, dimention.reduction.type = "umap", dimention.reduction.run = T, 
                                  size = 1) 
{
  cat("\nPlease Cite: \nYingcheng Wu, Qiang Gao, et al. Cancer Discovery. 2021. \nhttps://pubmed.ncbi.nlm.nih.gov/34417225/   \n\n")
  if (dimention.reduction.type == "umap") {
    if (dimention.reduction.run == T) 
      obj <- Seurat::RunUMAP(obj, reduction = "pca", dims = 1:40)
    umap.loc <- obj@reductions$umap@cell.embeddings
    row.names(umap.loc) <- colnames(obj)
    signature_exp <- obj@assays$METABOLISM$score
    input.pathway <- pathway
    signature_ggplot <- data.frame(umap.loc, t(signature_exp[input.pathway, 
    ]))
    library(wesanderson)
    pal <- wes_palette("Zissou1", 100, type = "continuous")
    library(ggplot2)
    plot <- ggplot(data = signature_ggplot, aes(x = umap_1, 
                                                y = umap_2, color = signature_ggplot[, 3])) + geom_point(size = size) + 
      scale_fill_gradientn(colours = pal) + scale_color_gradientn(colours = pal) + 
      labs(color = input.pathway) + xlab("UMAP 1") + ylab("UMAP 2") + 
      theme(aspect.ratio = 1) + theme(panel.grid.major = element_blank(), 
                                      panel.grid.minor = element_blank(), panel.background = element_blank(), 
                                      axis.line = element_line(colour = "black"))
  }
  if (dimention.reduction.type == "tsne") {
    if (dimention.reduction.run == T) 
      obj <- Seurat::RunTSNE(obj, reduction = "pca", dims = 1:40)
    tsne.loc <- obj@reductions$tsne@cell.embeddings
    row.names(tsne.loc) <- colnames(obj)
    signature_exp <- obj@assays$METABOLISM$score
    input.pathway <- pathway
    signature_ggplot <- data.frame(tsne.loc, t(signature_exp[input.pathway, 
    ]))
    pal <- wes_palette("Zissou1", 100, type = "continuous")
    library(ggplot2)
    plot <- ggplot(data = signature_ggplot, aes(x = tSNE_1, 
                                                y = tSNE_2, color = signature_ggplot[, 3])) + geom_point(size = size) + 
      scale_fill_gradientn(colours = pal) + scale_color_gradientn(colours = pal) + 
      labs(color = input.pathway) + xlab("tSNE 1") + ylab("tSNE 2") + 
      theme(aspect.ratio = 1) + theme(panel.grid.major = element_blank(), 
                                      panel.grid.minor = element_blank(), panel.background = element_blank(), 
                                      axis.line = element_line(colour = "black"))
  }
  plot
}

pathways <- res@assays$METABOLISM$score
row.names(pathways)
write.csv(pathways,'pathways.csv',quote = F)
head(rownames(pathways))
# DotPlot
input.pathway<-c("Cuproptosis","Cu_metabolism")
DotPlot.metabolism(obj = res,
                   pathway = input.pathway,
                   phenotype = "celltype", 
                   norm = "y")
# BoxPlot
# countexp.Seurat <- countexp.Seurat
BoxPlot.metabolism(obj = res,
                   pathway = input.pathway, 
                   phenotype = "celltype", 
                   ncol = 1)

library(Seurat)
library(dplyr)
library(pheatmap)

pathway_score <- res@assays$METABOLISM$score

celltype <- res$celltype
head(colnames(pathway_score)) 
head(names(celltype))
names(celltype) <- gsub("-", ".", names(celltype))

pathway_score_avg <- sapply(unique(celltype), function(ct) {
  cells <- names(celltype[celltype == ct])
  rowMeans(pathway_score[, cells, drop = FALSE])
})
celltypes_unique <- unique(celltype)
pathway_score_avg <- sapply(celltypes_unique, function(ct) {
  cells <- names(celltype[celltype == ct])
  rowMeans(pathway_score[, cells, drop = FALSE])
})

colnames(pathway_score_avg) <- celltypes_unique
write.csv(pathway_score_avg, "pathway_celltype_avg.csv", quote = F)

library(pheatmap)
col_levels <- c(levels(scRNA2$celltype))
pathway_score_avg <- pathway_score_avg[, col_levels]

pdf("pathway_score_heatmap.pdf", width = 8, height = 10)  
pheatmap(
  pathway_score_avg,
  scale = "row",                     
  cluster_rows = F,
  cluster_cols = F,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  color = colorRampPalette(c("#2878b5", "white","#db6968"))(100),
  border_color = NA,                 
  treeheight_row = 0,                
  treeheight_col = 0                 
)
dev.off()  

res <- qread("./scMetabolism.qs")
pathway_score <- res@assays$METABOLISM$score
group <- res$group

celltype_target <- "Basal"
cells <- names(res$celltype[res$celltype == celltype_target])
group_subset <- res$group[cells]
cells <- gsub("-", ".", cells)
pathway_score_subset <- pathway_score[, cells, drop = FALSE]

res_pathway <- data.frame(
  Pathway = rownames(pathway_score_subset),
  p_value = NA,
  stringsAsFactors = FALSE
)

for(i in 1:nrow(pathway_score_subset)){
  x <- as.numeric(pathway_score_subset[i, group_subset == "Control"])
  y <- as.numeric(pathway_score_subset[i, group_subset == "Psoriasis"])
  test <- wilcox.test(x, y)
  res_pathway$p_value[i] <- test$p.value
}

res_pathway$adj_p <- p.adjust(res_pathway$p_value, method = "BH")
head(res_pathway)
write.csv(res_pathway, "res_pathway_Basal_p.csv", quote = FALSE, row.names = FALSE)


input.pathway <- res_pathway$Pathway[res_pathway$adj_p < 0.05] # 70

p1 <- DotPlot.metabolism(obj = res,
                         pathway = input.pathway,
                         phenotype = "celltype",
                         norm = "y")
pdf("pathway_score_dotplot.pdf", width = 9.5, height = 11.5)  
print(p1)
dev.off() 
qsave(res,file = "./scMetabolism.qs")


# 9 irGSEA####
dir.create("../9_Score")
setwd("../9_Score")
# devtools::install_github("chuiqin/irGSEA", force =T)
scRNA2 <- qread("../7_Keratinocytes/Cell_ann.qs")
Idents(scRNA2) <- 'celltype'
table(Idents(scRNA2))

sel.clust="celltype"
# library(readxl)
# genesets <- msigdbr(species = "Homo sapiens", category = "C2") %>%
#   dplyr::select(gs_name, gene_symbol)
# length(table(genesets$gs_name))
data_list <- list()
# a <- c("Inositol_phosphate_metabolism","Nitrogen_metabolism","Alanine_aspartate_and_glutamate_metabolism","Arginine_biosynthesis")
# for(i in a){
#   data_list[[gsub("KEGG_","",i)]] <- genesets[genesets$gs_name==i,]$gene_symbol
# }
# c("Inositol_phosphate_metabolism","Nitrogen_metabolism","Alanine_aspartate_and_glutamate_metabolism","Arginine_biosynthesis")
b <- c("hsa00562","hsa00910","hsa00250","hsa00220")
library(KEGGREST, lib.loc = "/opt/R/4.2.2/lib/R/library")
for (i in b){
  gs<-keggGet(i)
  genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
  genelist <- genes[1:length(genes)%%3 ==2] 
  data_list[[i]] <- genelist
}
names(data_list) <- b
# file_path <- "./data_gene.xlsx"
# sheet_names <- excel_sheets(file_path)
# data_list <- lapply(sheet_names, function(sheet) {
#   data <- read_excel(file_path, sheet = sheet,col_names = T)
# })
# score <- data_list[[1]] %>% as.data.frame()
# data_list <- list()
# for(i in colnames(score)[-3]){
#   gene <- na.omit(score[,i])
#   last_gene <- homologene(gene, inTax = 9606, outTax = 10090)
#   data_list[[i]] <- last_gene$`10090`
# }
# score <- read_excel("./SRGs.xlsx")
# data_list <- list()
# data_list[["SRGs"]] <- score$Symbol
library(irGSEA)
h <- 322
for (i in names(data_list)){
  GMRGs <- data.frame(Symbol=data_list[[i]])
  GMRGs$term <- i
  geneSets <- lapply(unique(GMRGs$term), function(x){print(x);GMRGs$Symbol[GMRGs$term == x]})
  names(geneSets) <- unique(GMRGs$term)
  Neurons2 <- irGSEA.score(object = scRNA2,assay = "RNA3",
                           slot = "data", seeds = 12+h,ncores = 15,
                           min.cells = 3,min.feature = 0,
                           custom = T, geneset = geneSets,msigdb = F,
                           #species = "Homo sapiens",category = "H",
                           subcategory = NULL, geneid = "symbol",
                           # maxGSSize = 1500,aucell.MaxRank = 1500,ucell.MaxRank = 1500,
                           method = c("AUCell", "UCell","singscore","ssgsea"),
                           kcdf = 'Gaussian')
  Neurons2 <- AddModuleScore(Neurons2,features = geneSets,ctrl = 100,assay = "RNA3",name = "Add")
  AUCell <- t(as.matrix(GetAssayData(object = Neurons2[["AUCell"]], slot = "data"))) %>% as.data.frame()
  colnames(AUCell) <- "AUCell"
  Neurons2@meta.data$AUCell <- AUCell$AUCell
  UCell <- t(as.matrix(GetAssayData(object = Neurons2[["UCell"]], slot = "data"))) %>% as.data.frame()
  colnames(UCell) <- "UCell"
  Neurons2@meta.data$UCell <- UCell$UCell
  singscore <- t(as.matrix(GetAssayData(object = Neurons2[["singscore"]], slot = "data"))) %>% as.data.frame()
  colnames(singscore) <- "singscore"
  Neurons2@meta.data$singscore <- singscore$singscore
  ssgsea <- t(as.matrix(GetAssayData(object = Neurons2[["ssgsea"]], slot = "data"))) %>% as.data.frame()
  colnames(ssgsea) <- "ssgsea"
  Neurons2@meta.data$ssgsea <- ssgsea$ssgsea
  Add <- Neurons2$Add1 %>% as.data.frame()
  colnames(Add) <- "Add"
  colnames(Neurons2@meta.data)[18] <- "Add"
  Neurons2@meta.data$AUCell <- scale(Neurons2@meta.data$AUCell)[,1]
  Neurons2@meta.data$UCell <- scale(Neurons2@meta.data$UCell)[,1]
  Neurons2@meta.data$singscore <- scale(Neurons2@meta.data$singscore)[,1]
  Neurons2@meta.data$Add <- scale(Neurons2@meta.data$Add)[,1]
  Neurons2@meta.data$ssgsea <- scale(Neurons2@meta.data$ssgsea)[,1]
  Neurons2@meta.data$Scoring <- rowSums(Neurons2@meta.data[,18:22])/5
  # colnames(scRNA2@meta.data)[17:21] <- c("Add","AUCell","UCell","singscore","ssgsea")
  write.csv(Neurons2@meta.data,file = paste0(i,"_metadata.csv"),quote = F,row.names = T)
  df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
  irGSEA_score_m <- df[,c(16,18:23)]
  irGSEA_score_m <- aggregate(.~celltype,irGSEA_score_m,mean)
  irGSEA_score_m[,2:7] <- scale(irGSEA_score_m[,2:7])
  rownames(irGSEA_score_m) <- irGSEA_score_m$celltype
  write.csv(irGSEA_score_m,file = paste0(i,"_score.csv"),quote = F,row.names = T)
  library(ComplexHeatmap)
  p <- Heatmap(irGSEA_score_m[,2:7],name = " ",
               show_column_names = T,cluster_columns = F,show_row_dend = T,cluster_rows = T,
               rect_gp = gpar(col = "white", lwd = 1),column_names_rot = 45,
               col = c('#5749a0', '#0f7ab0', '#00bbb1',
                       '#bef0b0', '#fdf4af', '#f9b64b',
                       '#ec840e', '#ca443d', '#a51a49'),
               # column_km = 2,
               # row_km = 2,
               row_names_gp = gpar(fontsize = 12),column_names_gp = gpar(fontsize = 12))
  pdf(file=paste0(i,'_Heatmap.pdf'),height = 7,width = 7)
  print(p)
  dev.off()
  qsave(Neurons2,file=paste0(i,"_irGSEA_result.qs"))
  
  exprs <- df[,c(7,16,18:23)]
  mycol2 <- c("#82ABA3","#EC8F3F")
  library(ggplot2)
  deg_list <- list()
  for (hh in colnames(irGSEA_score_m)[-1]){
    data <- exprs %>% dplyr::select("celltype","group",hh)
    colnames(data) <- c("celltype","Group","Count")
    pp <- ggplot(data, aes(x = celltype, y = Count, color = Group)) +
      geom_violin(scale = "width",adjust =1,trim = TRUE,mapping = aes(fill = Group),color = 'black',
                  linewidth = 0.5) +
      geom_jitter(shape=16,size = 0.5,pch = 20,show.legend = FALSE,
                  position = position_jitterdodge(jitter.height=0.01,jitter.width = 0.2,dodge.width = 0.9))+
      # geom_point(position = 'jitter', aes(color = Group),size = 1, alpha = 0.8)+
      ylab("Expression Level") +
      scale_y_continuous(name = "Expression Level")  +
      scale_fill_manual(values = alpha(mycol2, 0.8))+
      scale_color_manual(values = alpha(mycol2, 0.6))+
      stat_compare_means(label = "p.signif", method = "wilcox.test",color='black',size=5,aes(group = Group))+theme_bw() +
      ggtitle(hh)+
      theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
            legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 15),
            axis.text.x = element_text(color="black",size=15,angle = 45,hjust = 1),
            axis.text.y = element_text(color="black",size=15),
            axis.title.x = element_text(face="bold", color="black",size=15),
            axis.title.y = element_text(face="bold", color="black",size=15),
            panel.border = element_blank(),panel.background = element_blank(),
            panel.grid.major =element_blank(),panel.grid.minor = element_blank(),
            plot.title = element_text(color="black", size=18, face="bold",hjust=0.5))
    deg_list[[hh]] <- pp
  }
  deg_plot <- CombinePlots(plots = deg_list,nrow=3)
  ggsave(paste0(i,"_group_point.pdf"), plot = deg_plot, width = 22.5, height =19.5)
  
  df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
  df1 <- df %>% dplyr::select(16,18:25)
  class_avg <- df1 %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(
      umap_1 = median(umap_1),
      umap_2 = median(umap_2))
  score_umap <- list()
  for (hh in colnames(irGSEA_score_m)[-1]){
    result <- df1 %>% dplyr::select(1,8,9,hh)
    colnames(result)[4] <- "AUC"
    p <- ggplot(result, aes(umap_1, umap_2))+
      geom_point(aes(colour= AUC),size=1.5) +
      viridis::scale_color_viridis(option="A") +
      ggrepel::geom_label_repel(aes(label = celltype),
                                data = class_avg,
                                size = 4,
                                label.size = 0,
                                segment.color = NA)+
      theme(legend.position = "none") +
      theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
            axis.text.x = element_text(size = 142,color="black"),axis.text.y = element_text(size = 14,color="black"),
            axis.title.x = element_text(size = 18,color="black"),axis.title.y = element_text(size = 18,color="black"),
            legend.key.size = unit(14, "pt"), 
            legend.position = "right",legend.title = element_blank())+
      theme_bw()+labs(title = hh)
    score_umap[[hh]] <- p
  }
  score_plot2 <- CombinePlots(plots = score_umap,nrow=2)
  ggsave(paste0(i,"_umap.pdf"), plot = score_plot2, width = 16, height =10)
  
  df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
  irGSEA_score_m <- df[,c(16,18:23)]
  # library(cols4all)
  library(gghalves, lib.loc = "/opt/R/4.2.2/lib/R/library")
  library(ggplot2)
  yunyu <- list()
  for (hh in colnames(irGSEA_score_m)[-1]){
    data <- irGSEA_score_m %>% dplyr::select("celltype",hh)
    colnames(data) <- c("celltype","Count")
    data <- data %>% filter(Count!=0)
    pp <- ggplot(data = data, aes(x = celltype, y = Count,
                                  fill = celltype, color = celltype)) +
      geom_half_violin(side = 'R', alpha = 0.6, 
                       position = position_nudge(x = 0.1, y = 0)) +
      geom_half_boxplot(alpha = 0.6,show.legend = F) +
      geom_half_point(alpha = 0.6, side = 'L',show.legend = F,
                      position = position_nudge(x = -0.15, y = 0)) +
      theme_classic() +
      scale_fill_manual(values = color_sample) +
      scale_color_manual(values = color_sample) +
      coord_flip()+labs(title = hh)+
      theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
            legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 16),
            plot.title = element_text(face = "bold", size = 12),
            axis.text.x = element_text(color="black",size=15),
            axis.text.y = element_text(color="black",size=15),
            axis.title.x = element_blank(),
            axis.title.y = element_blank())
    yunyu[[hh]] <- pp
  }
  score_plot <- CombinePlots(plots = yunyu,nrow=2,legend='none')
  ggsave(paste0(i,"_score_box.pdf"), plot = score_plot, width = 14, height =9)
  h <- h+12
}


df2 <- df %>% dplyr::select(15,17:22,25,26)
class_avg <- df2 %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    tSNE_1 = median(tSNE_1),
    tSNE_2 = median(tSNE_2))
score_tSNE <- list()
for (i in colnames(irGSEA_score_m)[-1]){
  result <- df2 %>% dplyr::select(1,8,9,i)
  colnames(result)[4] <- "AUC"
  p <- ggplot(result, aes(tSNE_1, tSNE_2))+
    geom_point(aes(colour= AUC),size=1.5) +
    viridis::scale_color_viridis(option="A") +
    ggrepel::geom_label_repel(aes(label = celltype),
                              data = class_avg,
                              size = 4,
                              label.size = 0,
                              segment.color = NA)+
    theme(legend.position = "none") + labs(fill = " ")+
    theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
          axis.text.x = element_text(size = 142,color="black"),axis.text.y = element_text(size = 14,color="black"),
          axis.title.x = element_text(size = 18,color="black"),axis.title.y = element_text(size = 18,color="black"),
          legend.key.size = unit(14, "pt"), 
          legend.position = "right")+
    theme_bw()+labs(title = i)
  score_tSNE[[i]] <- p
}
score_plot3 <- CombinePlots(plots = score_tSNE,nrow=2)
ggsave("TRGs_tsne.pdf", plot = score_plot3, width = 16, height =10)

write.csv(scRNA2@meta.data,file = "./scRNA_metadata.csv",quote = F,row.names = T)
df <- data.frame(scRNA2@meta.data, scRNA2@reductions$umap@cell.embeddings,scRNA2@reductions$tsne@cell.embeddings)
irGSEA_score_m <- df[,c(13,17:22)]
irGSEA_score_m <- aggregate(.~celltype,irGSEA_score_m,mean)
rownames(irGSEA_score_m) <- irGSEA_score_m$celltype
write.csv(result,file = "./scRNA_score.csv",quote = F,row.names = T)

# 10 cellchat ####
dir.create("../10_cellchat")
setwd("../10_cellchat/")
# https://blog.csdn.net/2302_80302343/article/details/155754294
seurat.obj <- qread("../4_CellMarker/Cell_ann.qs")
# Idents(seurat.obj) <- seurat.obj$celltype
table(seurat.obj$celltype)
seurat.hub <- qread("../7_Keratinocytes/Cell_ann.qs")
# Idents(seurat.hub) <- seurat.hub$celltype
table(seurat.hub$celltype)
seurat.obj$celltype <- as.character(Idents(seurat.obj))
seurat.hub$celltype <- as.character(Idents(seurat.hub))
seurat.obj$celltype <- ifelse(seurat.obj$celltype=="Keratinocytes",
                              seurat.hub$celltype[match(colnames(seurat.obj),colnames(seurat.hub))],
                              seurat.obj$celltype)
table(seurat.obj$celltype)
scRNA2 <- seurat.obj
rm(seurat.obj)
plot1 <- DimPlot(scRNA2, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(scRNA2, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
pdf(file = "umapCellMarker.pdf", width = 16, height = 7)
print(tSNE_UMAP)
dev.off()
library(SCP)
plot3 <- CellDimPlot(scRNA2,group.by="celltype",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = T) 
plot4 <- CellDimPlot(scRNA2,group.by="celltype",reduction="umap",palcolor =color_sample,label = T) 
tSNE_UMAP2 <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file = "umapCellMarker2.pdf", width = 16, height = 7)
print(tSNE_UMAP2)
dev.off()
Idents(scRNA2) <- scRNA2$celltype
qsave(scRNA2,"Cell_ann_result_All.qs")


library(tidyverse)
library(Seurat)
library(SeuratData)
library(patchwork)
library(CellChat)
library(Seurat)
scRNA2 <- qread("../9_Score/hsa00562_irGSEA_result.qs")
table(scRNA2$group)
table(scRNA2$celltype)
metadata <- scRNA2@meta.data %>% as.data.frame()
metadata <- metadata %>% dplyr::group_by(celltype) %>% 
  dplyr::mutate(ScoreGroup=if_else(Scoring<median(Scoring),paste0(celltype," (low)"),paste0(celltype," (high)"))) %>% 
  ungroup()
table(metadata$ScoreGroup)
metadata <- metadata %>% dplyr::mutate(ScoreGroup2=if_else(str_detect(ScoreGroup, "Basal"),
                                                           ScoreGroup,celltype))
table(metadata$ScoreGroup2)
metadata <- as.data.frame(metadata)
rownames(metadata) <- metadata$CB
metadata <- metadata[rownames(scRNA2@meta.data),]
scRNA2$ScoreGroup2 <- metadata$ScoreGroup2

seurat.hub <- scRNA2
seurat.hub$celltype <- seurat.hub$ScoreGroup2
Idents(seurat.hub) <- seurat.hub$celltype
table(seurat.hub$celltype)
seurat.obj <- qread("../4_CellMarker/Cell_ann.qs")
seurat.obj$celltype <- as.character(Idents(seurat.obj))
seurat.hub$celltype <- as.character(Idents(seurat.hub))
seurat.obj$celltype <- ifelse(seurat.obj$celltype=="Keratinocytes",
                              seurat.hub$celltype[match(colnames(seurat.obj),colnames(seurat.hub))],
                              seurat.obj$celltype)
table(seurat.obj$celltype)
scRNA2 <- seurat.obj
Idents(scRNA2) <- scRNA2$celltype
table(Idents(scRNA2))

cellchat <- updateClusterLabels(
  object = cellchat,
  new.order = c("Basal_high","Basal_low","EMT","Endothelial","AppendageEpi","Fibroblasts","Macrophages","Mast","Melanocytes",
                "Mitotic","Pericyte","Spinosum","T"))

cellchat_Psoriasis <- updateClusterLabels(
  object = cellchat_Psoriasis,
  new.order = c("Basal_high","Basal_low","EMT","Endothelial","AppendageEpi","Fibroblasts","Macrophages","Mast","Melanocytes",
                "Mitotic","Pericyte","Spinosum","T"))

scRNA2 <- qread("./Cell_ann_result_All.qs")
library(tidyverse)
library(Seurat)
library(SeuratData)
library(patchwork)
library(CellChat)
library(Seurat)
table(scRNA2$group)
table(scRNA2$celltype)
table(Idents(scRNA2))
cellchat_group <- SplitObject(scRNA2,split.by='group')
cellchat1 <- cellchat_group[[2]]
# levels(Idents(cellchat1))
# Idents(cellchat1)
table(cellchat1$celltype)
cellchat <- createCellChat(object = cellchat1,
                           meta = cellchat1@meta.data,
                           group.by = 'celltype',
                           assay = 'RNA3')
str(cellchat)
CellChatDB <- CellChatDB.human
CellChatDB.use <- CellChatDB
cellchat@DB <- CellChatDB.use

library(future)
plan(strategy = 'multicore', workers = 30)
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "net_siging_Control.csv")

cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2))
pdf(file = "fig6-1A.Control_netVisual_all.pdf", width = 11.5, height = 6)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions-Control",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction strength-Control",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= T, title.name = "Number of interactions-Control",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= T, title.name = "Interaction strength-Control",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
dev.off()

weight_mat <- cellchat@net$weight
write.csv(weight_mat, "net_strength_Control.csv")
count_mat <- cellchat@net$count
write.csv(count_mat, "net_count_Control.csv")

pdf(file = "fig6-1B.Control_netVisual_mix.pdf", width = 12, height = 10)
par(mar=c(2,2,2,2),mfrow = c(2,3), xpd=T)
for (i in 1:nrow(weight_mat)) {
  mat2 <- matrix(0, nrow = nrow(weight_mat), ncol = ncol(weight_mat), dimnames = dimnames(weight_mat))
  mat2[i, ] <- weight_mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, arrow.width = 0.2,
                   arrow.size = 0.1, edge.weight.max = max(weight_mat), 
                   title.name = rownames(weight_mat)[i],
                   color.use = color_sample)
}
dev.off()
table(cellchat@meta$celltype)
pdf(file = "fig6-1E.Differences_receptor_pair_Control.pdf", width = 8.5, height = 6.5)
netVisual_bubble(cellchat, 
                 sources.use = c(1,2,3,10,12),
                 targets.use = c(-1,-2,-3,-12,-12),
                 # comparison = c(1,2), 
                 angle.x = 90)#+
dev.off()

pdf(file = "fig6-1E.Differences_ligand_pair_Control.pdf", width = 8.5, height = 6.5)
netVisual_bubble(cellchat, 
                 sources.use = c(-1,-2,-3,-12,-12),
                 targets.use = c(1,2,3,10,12),
                 # comparison = c(1,2), 
                 angle.x = 90)
dev.off()

# Psoriasis
cellchat_Psoriasis1 <- cellchat_group[[1]]
cellchat_Psoriasis <- createCellChat(object = cellchat_Psoriasis1@assays$RNA3@data,
                                     meta = cellchat_Psoriasis1@meta.data,assay = 'RNA3',
                                     group.by = 'celltype')

str(cellchat_Psoriasis)
CellChatDB <- CellChatDB.human
CellChatDB.use <- CellChatDB
cellchat_Psoriasis@DB <- CellChatDB.use
plan(strategy = 'multicore', workers = 40)
cellchat_Psoriasis <- subsetData(cellchat_Psoriasis)
options(future.globals.maxSize = 10000 * 1024^3)
cellchat_Psoriasis <- identifyOverExpressedGenes(cellchat_Psoriasis)
cellchat_Psoriasis <- identifyOverExpressedInteractions(cellchat_Psoriasis)
cellchat_Psoriasis <- projectData(cellchat_Psoriasis, PPI.human)
cellchat_Psoriasis <- computeCommunProb(cellchat_Psoriasis)
cellchat_Psoriasis <- filterCommunication(cellchat_Psoriasis, min.cells = 10)
df.net <- subsetCommunication(cellchat_Psoriasis)
write.csv(df.net, "net_siging_Psoriasis.csv")
cellchat_Psoriasis <- computeCommunProbPathway(cellchat_Psoriasis)
cellchat_Psoriasis <- aggregateNet(cellchat_Psoriasis) 
groupSize <- as.numeric(table(cellchat_Psoriasis@idents))
par(mfrow = c(1,2), xpd=TRUE)
pdf(file = "fig6-1C.Psoriasis_netVisual_all.pdf", width = 11.5, height = 6)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_Psoriasis@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions-Psoriasis",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
netVisual_circle(cellchat_Psoriasis@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction strength-Psoriasis",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
netVisual_circle(cellchat_Psoriasis@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= T, title.name = "Number of interactions-Psoriasis",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
netVisual_circle(cellchat_Psoriasis@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= T, title.name = "Interaction strength-Psoriasis",vertex.label.cex = 0.8,
                 color.use = color_sample)+
  theme(plot.margin = unit(c(1,1,1,1), "cm")) 
dev.off()

weight_mat <- cellchat_Psoriasis@net$weight
write.csv(weight_mat, "net_strength_Psoriasis.csv")
count_mat <- cellchat_Psoriasis@net$count
write.csv(count_mat, "net_count_Psoriasis.csv")

pdf(file = "fig6-1D.Psoriasis_netVisual_mix2.pdf", width = 12, height = 10)
par(mar=c(2,2,2,2),mfrow = c(2,3), xpd=T)
for (i in 1:nrow(weight_mat)) {
  mat2 <- matrix(0, nrow = nrow(weight_mat), ncol = ncol(weight_mat), dimnames = dimnames(weight_mat))
  mat2[i, ] <- weight_mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, arrow.width = 0.2,
                   arrow.size = 0.1, edge.weight.max = max(weight_mat), 
                   title.name = rownames(weight_mat)[i],
                   color.use = color_sample)
}
dev.off()
table(cellchat_Psoriasis@meta$celltype)
pdf(file = "fig6-1F.Differences_receptor_pair_Psoriasis.pdf", width = 10.5, height = 15.5)
netVisual_bubble(cellchat_Psoriasis, 
                 sources.use = c(1,2,3,10,12),
                 targets.use = c(-1,-2,-3,-12,-12),
                 # comparison = c(1,2), 
                 angle.x = 90)#+
dev.off()

pdf(file = "fig6-1F.Differences_ligand_pair_Psoriasis.pdf", width = 10.5, height = 15.5)
netVisual_bubble(cellchat_Psoriasis, 
                 sources.use = c(-1,-2,-3,-12,-12),
                 targets.use = c(1,2,3,10,12),
                 # comparison = c(1,2), 
                 angle.x = 90)
dev.off()

save(cellchat,cellchat_Psoriasis,file = "./communication.RData")
rm(cellchat1,cellchat,cellchat_Psoriasis,cellchat_Psoriasis1,cellchat_group)

cellchat <- netAnalysis_computeCentrality(cellchat,slot.name = "netP")
cellchat_Psoriasis <- netAnalysis_computeCentrality(cellchat_Psoriasis,slot.name = "netP")
length(cellchat@netP$pathways);length(cellchat_Psoriasis@netP$pathways)

levels(cellchat@idents)
levels(cellchat_Psoriasis@idents)
identical(levels(cellchat@idents),levels(cellchat_Psoriasis@idents))
object.list <- list(Control = cellchat, 
                    Psoriasis = cellchat_Psoriasis) 
cellchat <- mergeCellChat(object.list, add.names = names(object.list),cell.prefix = TRUE)
cellchat
dplyr::glimpse(cellchat)

i = 1
pathway.union <- union(object.list[[i]]@netP$pathways,
                       object.list[[i+1]]@netP$pathways)
pathway.union

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "outgoing", 
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, 
                                        height = 18)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "outgoing", 
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, 
                                        height = 18)
pdf(file = "fig6-2A.Differences_pathway_outgoing.pdf", width = 9.5, height = 11.5)
ComplexHeatmap::draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "incoming", 
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, height = 18, 
                                        color.heatmap = "GnBu")
ht4 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "incoming", 
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, height = 18, 
                                        color.heatmap = "GnBu")
pdf(file = "fig6-2B.Differences_pathway_incoming.pdf", width = 9.5, height = 11.5)
ComplexHeatmap::draw(ht3 + ht4, ht_gap = unit(0.5, "cm"))
dev.off()
ht5 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "all", 
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, height = 18, 
                                        color.heatmap = "OrRd")
ht6 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "all", 
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, height = 18, 
                                        color.heatmap = "OrRd")
pdf(file = "fig6-2C.Differences_pathway_all.pdf", width = 9.5, height = 11.5)
ComplexHeatmap::draw(ht5 + ht6, ht_gap = unit(0.5, "cm"))
dev.off()

p1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2),color.use = c("#82ABA3","#EC8F3F"))
p2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight",color.use = c("#82ABA3","#EC8F3F"))
pdf(file = "fig6-5A.Differences_Communication.pdf", width = 9.5, height = 5.5)
print(p1 + p2)
dev.off()


pdf(file = "fig6-5B.Differences_Communication_network.pdf", width = 10.5, height = 5.5)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T,vertex.label.cex = 0.8,color.use = color_sample)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight",vertex.label.cex = 0.8,color.use = color_sample)
dev.off()

p3 <- netVisual_heatmap(cellchat)
p4 <- netVisual_heatmap(cellchat, measure = "weight")
pdf(file = "fig6-5C.Differences_Communication_heatmap.pdf", width = 13.5, height = 7.5)
print(p3 + p4)
dev.off()

cellchat@idents <- factor(cellchat@idents, c("Basal_high","Basal_low","EMT","Endothelial","AppendageEpi","Fibroblasts","Macrophages","Mast","Melanocytes",
                                             "Mitotic","Pericyte","Spinosum","T"))
levels(cellchat@idents)
p1 <- netVisual_bubble(cellchat, sources.use = c(1,2), targets.use = c(6,7,13), 
                       comparison = c(1, 2), angle.x = 45)
p2 <- netVisual_bubble(cellchat, sources.use = c(6), targets.use = c(1,2), 
                       comparison = c(1, 2), angle.x = 45)
pdf(file = "fig.Supp_sources_.pdf", width = 7.5, height = 4.5)
print(p1)
dev.off()
pdf(file = "fig.Supp_targets.pdf", width = 7.5, height = 14.5)
print(p2)
dev.off()


pairLR.use <- data.frame(interaction_name=c("TNFSF12_TNFRSF12A","PRSS3_PARD3","CDH1_CDH1","CTSG_PARD3"))
pdf(file = "fig.Supp_basal_high_targets.pdf", width = 7.5, height = 4.5)
netVisual_bubble(cellchat, pairLR.use = pairLR.use, sources.use = -1, targets.use = c(1), comparison = c(1, 2),  
                 angle.x = 45,remove.isolate = T)
dev.off()

pairLR.use <- data.frame(interaction_name=c("TGFB1_ACVR1B_TGFBR2","CDH1_CDH1","CDH1_ITGA1_ITGB1",
                                            "NRG1_ERBB3","NRG1_ERBB2_ERBB3","VEGFB_VEGFR1","EDN1_EDNRA"))
# pairLR.use <- data.frame(interaction_name=c("CDH1_CDH1","CDH1_ITGA1_ITGB1"))
pdf(file = "fig.Supp_basal_sources.pdf", width = 7.5, height = 4.5)
netVisual_bubble(cellchat, pairLR.use = pairLR.use, sources.use = c(1:2), targets.use = c(-1,-2), comparison = c(1, 2),  
                 angle.x = 45,remove.isolate = T)
dev.off()

pdf(file = "fig.Supp_basal_sources_Case.pdf", width = 7.5, height = 4.5)
netVisual_bubble(cellchat_Psoriasis, pairLR.use = pairLR.use, sources.use = 1, targets.use = c(-1),   
                 angle.x = 45)
dev.off()


pairLR.use <- data.frame(interaction_name=c("CDH2_CDH2","CDH4_CDH4"))
netVisual_bubble(object.list$Control, pairLR.use = pairLR.use, 
                 angle.x = 45,remove.isolate = T)

# 11 CytoTRACE2 ####
# CytoTRACE2
library(CytoTRACE2)
scRNA2 <- qread("./Cell_ann.qs")
cytotrace2_sce <- CytoTRACE2::cytotrace2(scRNA2, 
                                         is_seurat = TRUE, 
                                         slot_type = "counts", 
                                         species = 'human',seed = 945)
class(cytotrace2_sce)
save(cytotrace2_sce,file = "cytotrace.RData")
annotation <- data.frame(phenotype = scRNA2@meta.data$celltype) %>% set_rownames(., colnames(scRNA2))
plots <- plotData(cytotrace2_result = cytotrace2_sce, 
                  annotation = annotation, 
                  is_seurat = TRUE)
library(ggplot2)
for(i in 1:(length(plots)-1)) {
  plots[[i]] <- plots[[i]]+theme_bw()
}
plots$Phenotype_UMAP 
plots$CytoTRACE2_Relative_UMAP 
plots$CytoTRACE2_Potency_UMAP 
plots$CytoTRACE2_Boxplot_byPheno 
plots$CytoTRACE2_UMAP 

p1 <- plots$CytoTRACE2_UMAP
p2 <- plots$CytoTRACE2_Potency_UMAP
p3 <- plots$CytoTRACE2_Relative_UMAP 
p4 <- plots$CytoTRACE2_Boxplot_byPheno
p5 <- plots$Phenotype_UMAP+ scale_colour_manual(values = color_sample)
library(ggpubr)
cytotrace2_sce@meta.data$celltype <- factor(cytotrace2_sce@meta.data$celltype,levels = c("Basal","Mitotic","EMT","Spinosum"))
# my_comparisons <- list(c("diploid","aneuploid"))# , c("T", "un"),c("Myeloid", "un")
p6 <- ggboxplot(cytotrace2_sce@meta.data, x="celltype", y="CytoTRACE2_Score", width = 0.6,
                color = "black",
                fill="celltype",
                palette = "npg",
                xlab = F, 
                bxp.errorbar=T,
                bxp.errorbar.width=0.5, 
                size=1, 
                outlier.shape=NA, 
                legend = "right")+
  scale_fill_manual(values = color_sample)
# ylim(0,0.6)+
# stat_compare_means(comparisons = my_comparisons,method = "wilcox.test",label.y = 0.3)
p6 <-ggboxplot(cytotrace2_sce@meta.data, x="CopyKAT", y="CytoTRACE2_Score", width = 0.6,
               color = "black",
               fill="CopyKAT",
               palette = "npg",
               xlab = F, 
               bxp.errorbar=T,
               bxp.errorbar.width=0.5, 
               size=1, 
               outlier.shape=NA, 
               legend = "right")+
  scale_fill_manual(values = c("#82ABA3","#F77E66"))+
  # ylim(0,0.35)+
  stat_compare_means(comparisons = my_comparisons,label = "p.signif",size=7,
                     method = "wilcox.test",label.y = 0.7)+
  theme(legend.title = element_blank())
library(cowplot)
# pdf(file = "CytoTRACE.pdf", width = 6.5, height = 5.5)
pdf(file = "CytoTRACE.pdf", width = 18.5, height = 11.5)
plot_grid(p1,p2,p3,p4,p5,p6,ncol=3)
# print(p6)
dev.off()

# 12 Time ####
setwd("../11_Time/")
scRNA2 <- qread("../9_Score/hsa00562_irGSEA_result.qs")
Neurons <-  subset(x=scRNA2,celltype=="Basal")
Neurons$Scoregroup <- if_else(Neurons$Scoring>median(Neurons$Scoring),"high","low")
table(Idents(Neurons), Neurons$Scoregroup)

library(Seurat)
library(monocle)
expr_matrix <- as(as.matrix(Neurons@assays$RNA3$counts), 'sparseMatrix')
p_data <- Neurons@meta.data
f_data <- data.frame(gene_short_name = row.names(Neurons@assays$RNA),row.names = row.names(Neurons@assays$RNA))

pd <- new('AnnotatedDataFrame', data = p_data)
fd <- new('AnnotatedDataFrame', data = f_data)
cds <- newCellDataSet(expr_matrix, phenoData = pd,featureData = fd,lowerDetectionLimit = 0.5,expressionFamily = negbinomial.size())
str(cds)
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- detectGenes(cds, min_expr = 1) 

express_genes <- VariableFeatures(Neurons)
# express_genes <- rownames(Neurons@assays$RNA3)
cds<- setOrderingFilter(cds, express_genes)
gc()
# plot_ordering_genes(cds)

cds <- reduceDimension(cds,max_components = 2,method = 'DDRTree')
cds <- orderCells(cds)
saveRDS(cds,"Neurons_monocle2_2.rds")
library(patchwork)
p1 <- plot_cell_trajectory(cds,color_by="Pseudotime", cell_size =0.5,show_backbone=TRUE)+ scale_colour_gradient(low = "#4d97cd", high = "#db6968")
p2 <- plot_cell_trajectory(cds, color_by = "State", cell_size =0.5,show_backbone=TRUE)+ scale_colour_manual(values = ggplot2::alpha(color_sample,alpha = 0.7))
p3 <- plot_cell_trajectory(cds, color_by = "group", cell_size =0.5)+scale_colour_manual(values = ggplot2::alpha(c("#82ABA3","#EC8F3F"),alpha = 0.7))   
p4 <- plot_cell_trajectory(cds, color_by = "Scoring", cell_size =0.5)+ scale_colour_gradient(low = "#4d97cd", high = "#db6968")
pdf(file = "Time.pdf", width = 9.5, height =9)
print((p1+p2)/(p3+p4))
dev.off()


library(patchwork)
p1 <- plot_cell_trajectory(cds,color_by="Pseudotime", cell_size =0.5,show_backbone=TRUE)+ scale_colour_gradient(low = "#4d97cd", high = "#db6968")
p2 <- plot_cell_trajectory(cds, color_by = "State", cell_size =0.5,show_backbone=TRUE)+ scale_colour_manual(values = ggplot2::alpha(color_sample,alpha = 0.7))
p3 <- plot_cell_trajectory(cds, color_by = "group", cell_size =0.5)+scale_colour_manual(values = ggplot2::alpha(c("#82ABA3","#EC8F3F"),alpha = 0.7))   
p4 <- plot_cell_trajectory(cds, color_by = "celltype", cell_size =0.5)+ scale_colour_manual(values = ggplot2::alpha(color_sample,alpha = 0.7))
pdf(file = "Time_all.pdf", width = 9.5, height =9)
print((p1+p2)/(p3+p4))
dev.off()

library(monocle)
library(ggsci)
colnames(Biobase::pData(cds))

gs <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
expr_mat <- Biobase::exprs(cds)          
pdat     <- Biobase::pData(cds)          
for (g in gs) {
  pdat[[g]] <- log2(expr_mat[g, ] + 1)   
}
Biobase::pData(cds) <- pdat              

plot_list <- lapply(gs, function(gene) {
  plot_cell_trajectory(cds, color_by = gene, cell_size = 0.5) +
    scale_colour_gradient(low = "#4d97cd", high = "#db6968") 
})
names(plot_list) <- gs
plot_list <- c(list(Pseudotime = p1,State=p2,group=p3), plot_list)

pdf(file = "Time.pdf", width = 20.5, height = 10.5)
wrap_plots(plot_list,ncol = 4)   
dev.off()

pdf(file = "Time_gene.pdf", width = 15.5, height = 10.5)
wrap_plots(plot_list,ncol = 3)   
dev.off()

df <- pData(cds) 
pdf("Time_density.pdf",width = 8,height = 5.5)
ggplot(df, aes(Pseudotime, colour = celltype, fill = celltype)) +
  geom_density(bw = 0.5, size = 1,alpha = 0.5) + 
  theme_classic2() +
  scale_fill_manual(name = "", values = color_sample) +
  scale_color_manual(name= "", values = color_sample )
dev.off()

# 13 hdWGCNA#####
rm(list=ls())
dir.create("../12_hdWGCNA")
setwd("../12_hdWGCNA")
library(Seurat)
# plotting and data science packages
library(tidyverse)
library(cowplot)
library(patchwork)
# co-expression network analysis packages:
library(WGCNA)
library(hdWGCNA)
# using the cowplot theme for ggplot
theme_set(theme_cowplot())
# set random seed for reproducibility
set.seed(512)
enableWGCNAThreads(nThreads = 40)
# load the Zhou et al snRNA-seq dataset
scRNA2 <- qread("../7_Keratinocytes/Cell_ann.qs")
seurat_obj <- scRNA2
p <- DimPlot(seurat_obj, group.by='celltype', label=TRUE) +
  umap_theme() + ggtitle('') + NoLegend()
p
# seurat_obj1 <- JoinLayers((seurat_obj))
Idents(seurat_obj) <- "celltype"
seurat_obj <- SeuratObject::UpdateSeuratObject(seurat_obj)
# seurat_obj <- JoinLayers((seurat_obj))
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction", # the gene selection approach
  fraction = 0.05, # fraction of cells that a gene needs to be expressed in order to be included
  wgcna_name = "hdWGCNA" # the name of the hdWGCNA experiment
)
# construct metacells  in each group
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,assay = "RNA",reduction = 'harmony',
  group.by = c("celltype","sample"), # specify the columns in seurat_obj@meta.data to group by
  k = 25, # nearest-neighbors parameter
  max_shared = 10, # maximum number of shared cells between two metacells
  ident.group = 'celltype' # set the Idents of the metacell seurat object
)

# normalize metacell expression matrix:
seurat_obj <- NormalizeMetacells(seurat_obj)

table(seurat_obj$celltype)
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = levels(Idents(seurat_obj))[-3], # the name of the group of interest in the group.by column
  group.by='celltype', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
  assay = 'RNA', # using RNA assay
  slot = 'data' # using normalized data
)
#
# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'signed' # you can also use "unsigned" or "signed hybrid"
)

# plot the results:
plot_list <- PlotSoftPowers(seurat_obj,selected_power = 14)#,selected_power = 18

# assemble with patchwork

pdf('hdWGCNA_sft.pdf',height = 9.5,width = 10.5)
wrap_plots(plot_list, ncol=2)
dev.off()

power_table <- GetPowerTable(seurat_obj)
head(power_table)
a=power_table$SFT.R.sq
i = 1
for (b in a){
  print(b)
  if (b<0.8) {
    i=i+1
    print(i)
  }else if(b>0.8){
    break
  }
}
select_soft_power = power_table$Power[i]
select_soft_power <- 14
# construct co-expression network:
seurat_obj <- ConstructNetwork(
  seurat_obj, soft_power=select_soft_power,
  setDatExpr=FALSE,
  tom_name = "" # name of the topoligical overlap matrix written to disk
)
#
pdf('hdWGCNA_Modulecluster.pdf',height = 6,width = 8)
PlotDendrogram(seurat_obj, main='hdWGCNA Dendrogram')
dev.off()

seurat_obj@misc$hdWGCNA$wgcna_modules %>% head

table(seurat_obj@misc$hdWGCNA$wgcna_modules$module)

TOM <- GetTOM(seurat_obj)

# need to run ScaleData first or else harmony throws an error:
seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))

# compute all MEs in the full single-cell dataset
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars="group"
)
#
# harmonized module eigengenes:
hMEs <- GetMEs(seurat_obj)
head(hMEs)
# module eigengenes:
MEs <- GetMEs(seurat_obj, harmonized=FALSE)
#
# compute eigengene-based connectivity (kME):
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'celltype', group_name = levels(Idents(seurat_obj))[-3]
)

# plot genes ranked by kME for each module
p <- PlotKMEs(seurat_obj, ncol=3)
pdf('hdWGCNA_Module.pdf',height = 8,width = 16)
print(p)
dev.off()
# get the module assignment table:
modules <- GetModules(seurat_obj)
head(modules[,1:9])
# get hub genes
hub_df <- GetHubGenes(seurat_obj, n_hubs =100)
head(hub_df)
qsave(seurat_obj, file='hdWGCNA_object.qs')

library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 100,
  method='UCell' 
)

plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs', # plot the hMEs
  order=TRUE)
# stitch together with patchwork
p3 <- wrap_plots(plot_list, ncol=4)

plot_list2 <- ModuleFeaturePlot(
  seurat_obj,
  features='scores', # plot the hub gene scores
  order='shuffle', # order so cells are shuffled
  ucell = TRUE)
# stitch together with patchwork
p4 <- wrap_plots(plot_list2, ncol=4)

pdf('hdWGCNA_Module_cor.pdf',height = 8,width = 8)
ModuleCorrelogram(seurat_obj)
dev.off()

table(seurat_obj@meta.data$group)
seurat_obj@meta.data <- seurat_obj@meta.data %>% mutate(Control= if_else(group == "Control",1,0))
seurat_obj@meta.data <- seurat_obj@meta.data %>% mutate(Case= if_else(group == "Psoriasis",1,0))
table(seurat_obj@meta.data$Case)
# # list of traits to correlate
cur_traits <- c('Control', 'Case')

library(readr)
NIRGs_score <- read.csv("../9_Score/",row.names = 1)
table(rownames(NIRGs_score)==rownames(seurat_obj@meta.data))

seurat_obj@meta.data <- seurat_obj@meta.data %>% mutate(Score= NIRGs_score$Scoring)
cur_traits <- c(cur_traits,'Score') 
str(seurat_obj@meta.data[,cur_traits])
seurat_obj <- hdWGCNA::ModuleTraitCorrelation(
  seurat_obj,
  traits = cur_traits,
  features = "hMEs", # Valid choices are hMEs, MEs, or scores
  cor_method = "pearson", # Valid choices are pearson, spearman, kendall.
  group.by='celltype'
)
# get the mt-correlation results
mt_cor <- hdWGCNA::GetModuleTraitCorrelation(seurat_obj)
r <- mt_cor
names(mt_cor)
# "cor"  "pval" "fdr"
ppp <- hdWGCNA::PlotModuleTraitCorrelation(
  seurat_obj,
  label = 'fdr', # add p-val label in each cell of the heatmap
  label_symbol = 'numeric', # labels as 'stars' or as 'numeric'
  text_size = 3,
  text_digits = 3,
  text_color = 'black',
  high_color = '#fc9272',
  mid_color = '#ffffbf',
  low_color = '#9ecae1',
  plot_max = 0.4,
  combine=T 
)
pdf('hdWGCNA_fdrHeatmap.pdf',height = 8,width = 12.5)
print(ppp)
dev.off()
result <- as.data.frame(seurat_obj@misc[["hdWGCNA"]][["wgcna_modules"]])
table(result$module)
write.csv(result,"result.csv",quote = F)
cor <- as.data.frame(mt_cor[["cor"]])
write.csv(cor,"cor.csv",quote = F)
pvalue <- as.data.frame(mt_cor[["pval"]])
write.csv(pvalue,"pvalue.csv",quote = F)
fdr <- as.data.frame(mt_cor[["fdr"]])
write.csv(fdr,"fdr.csv",quote = F)
cor2 <- t(cor)
qsave(seurat_obj, file='hdWGCNA_objectResult.qs')

hubcell <- "Basal"
cor3 <- cor2[str_detect(rownames(cor2),hubcell),]
write.csv(cor3,"hubcell_cor.csv",quote = F)

modules_gene <- result %>% dplyr::filter(module %in% c("yellow","blue"))
write.csv(modules_gene,"modules_gene.csv",quote = F)

modules_gene <- read.csv("./modules_gene.csv",row.names = 1)
library(clusterProfiler)
ID_enrich <- AnnotationDbi::select(org.Hs.eg.db, keys = rownames(modules_gene), keytype = "SYMBOL",columns = c('ENTREZID'))
write.csv(as.data.frame(ID_enrich),"./enrich_gene.csv")

de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'hsa', keyType = 'kegg',pAdjustMethod = 'BH',pvalueCutoff = 0.2, qvalueCutoff = 0.05)
kegg_ego <- setReadable(de_kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg_data <- kegg_ego@result %>% filter(p.adjust<0.05)
utils::write.csv(kegg_data,"./KEGG_enrich.csv")
dim(kegg_data) # 97 

de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                   OrgDb = org.Hs.eg.db,     
                   keyType = "ENTREZID",       
                   ont = 'ALL',               
                   qvalueCutoff = 0.2,       # 0.2-1
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH",
                   readable=TRUE)
write.csv(as.data.frame(de_ego),"./GO_enrich.csv")
GO_data <- de_ego@result %>% filter(p.adjust<0.05)
nrow(GO_data) # 796
dplyr::group_by(GO_data,ONTOLOGY) %>% dplyr::summarise(count=n()) # BP-703,CC-7,MF-86

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -p.adjust) %>% dplyr::arrange(order_by = p.adjust) %>% dplyr::slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-p.adjust) %>% dplyr::slice(1:5) %>% dplyr::mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, p.adjust) %>%
  dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-0.4
xaxis_max <- max(-log10(use_pathway$p.adjust)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =10.5, height =7.5)
use_pathway %>%
  ggplot(aes(-log10(p.adjust), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.5, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2, size =3.5, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,2),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()

# 14.1 DEGs #####
setwd("../13_DEGs/")
scRNA1 <- qread("../9_Score/hsa00562_irGSEA_result.qs")
scRNA2 <- scRNA1 %>% subset(celltype=="Basal")
scRNA2$Scoregroup <- if_else(scRNA2$Scoring>median(scRNA2$Scoring),"high","low")
Idents(scRNA2) <- scRNA2$Scoregroup
table(Idents(scRNA2))
markers <- FindMarkers(scRNA2, ident.1 = "high", ident.2 = "low",logfc.threshold = 0.25,min.pct = 0.1) 
# markers <- markers[markers$p_val_adj<0.05,]
write.csv(markers,"DEG_information.csv",quote = F,row.names = T)

DEGs <- read.csv("DEG_information.csv",header = T,row.names = 1)
DEGs$percentage <- DEGs$pct.1 - DEGs$pct.2

logFoldChange <- 0.25
Pvalue <- 0.05
P <- "p_val" #p_val_adj

DEG_FC0.25_pval <- DEGs[DEGs[,P] <Pvalue & abs(DEGs$avg_log2FC)>= logFoldChange,]
write.csv(DEG_FC0.25_pval,"DEG_FC0.25_pval.csv",row.names = T,quote = F)

DEGs$Symbol <- rownames(DEGs)
DEGs$color <- ifelse(DEGs[,P] <Pvalue & abs(DEGs$avg_log2FC)>= logFoldChange ,
                     ifelse(DEGs$avg_log2FC> logFoldChange,'Up expression','Down expression'),'Non significant')
table(DEGs$color) # 1814
# Down expression Non significant   Up expression 
#   28              34             161 
up <- filter(DEGs, color == 'Up expression') %>% distinct(Symbol, .keep_all = T)%>%arrange(desc(avg_log2FC)) %>%head(5)
down <- filter(DEGs, color == 'Down expression') %>% distinct(Symbol, .keep_all = T) %>%arrange(avg_log2FC) %>%head(5)
color <- c("Up expression" = "#B61725", "Non significant" = "gray", "Down expression" = "#178082")
shape <- c("Up expression" = 21, "Non significant" = 21, "Down expression" = 21)

pdf(file=paste0("fig1-1.DEG_scatter_symbol.pdf"),width=8,height=6,onefile=FALSE)
ggplot(DEGs, aes(x = (DEGs$pct.1 - DEGs$pct.2), y = avg_log2FC)) +
  geom_point(aes(shape = color, fill = color), size=2) +
  theme_bw() +
  scale_color_manual(values = color) +
  scale_fill_manual(values = color) +
  scale_shape_manual(values = shape) +
  labs(x = "Percentage Difference", y = "log2(Fold Change)") +
  geom_label_repel(data = up,
                   aes(x = (up$pct.1 - up$pct.2), y = up$avg_log2FC, label = Symbol),show.legend = FALSE,
                   # max.overlaps = getOption("ggrepel.max.overlaps", default = 20)
  ) +
  geom_label_repel(data = down,
                   aes(x = (down$pct.1 - down$pct.2), y = down$avg_log2FC, label = Symbol),show.legend = FALSE,
                   # max.overlaps = getOption("ggrepel.max.overlaps", default = 20)
  )
dev.off()

library(clusterProfiler)
ID_enrich <- AnnotationDbi::select(org.Hs.eg.db, keys = rownames(DEG_FC0.25_pval), keytype = "SYMBOL",columns = c('ENTREZID'))
write.csv(as.data.frame(ID_enrich),"./enrich_gene.csv")

de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'hsa', keyType = 'kegg',pAdjustMethod = 'BH',pvalueCutoff = 0.2, qvalueCutoff = 0.05)
kegg_ego <- setReadable(de_kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg_data <- kegg_ego@result %>% filter(p.adjust<0.05)
utils::write.csv(kegg_data,"./KEGG_enrich.csv")
dim(kegg_data) # 97 

de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                   OrgDb = org.Hs.eg.db,     
                   keyType = "ENTREZID",       
                   ont = 'ALL',               
                   qvalueCutoff = 0.2,       # 0.2-1
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH",
                   readable=TRUE)
write.csv(as.data.frame(de_ego),"./GO_enrich.csv")
GO_data <- de_ego@result %>% filter(p.adjust<0.05)
nrow(GO_data) # 796
dplyr::group_by(GO_data,ONTOLOGY) %>% dplyr::summarise(count=n()) # BP-703,CC-7,MF-86

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -p.adjust) %>% dplyr::arrange(order_by = p.adjust) %>% dplyr::slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-p.adjust) %>% dplyr::slice(1:5) %>% dplyr::mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, p.adjust) %>%
  dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-0.4
xaxis_max <- max(-log10(use_pathway$p.adjust)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =10.5, height =7.5)
use_pathway %>%
  ggplot(aes(-log10(p.adjust), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.5, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2, size =3.5, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,2),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()




modules_gene <- read.csv("/data/data1/hanjw/project/202606/PD_HGTCSY-X006012-26-04/scRNA/11_hdWGCNA/modules_gene.csv",row.names = 1)
length(intersect(modules_gene$gene_name,rownames(DEG_FC0.25_pval)))


result <- Hmisc::rcorr(as.matrix(c[,1:5]),as.matrix(c[,8,drop=F]),type="spearman")
res1 <- flattenCorrMatrix(result$r,result$P)       
res2 <- res1 %>% dplyr::filter(column=="Scoregroup")

# 14.2 DEGs #####
scRNA1 <- qread("../../7_Keratinocytes/Cell_ann.qs")
scRNA2 <- scRNA1 %>% subset(celltype=="Basal")
Idents(scRNA2) <- scRNA2$group
table(Idents(scRNA2))
markers <- FindMarkers(scRNA2, ident.1 = "Psoriasis", ident.2 = "Control",logfc.threshold = 0.25,min.pct = 0.1) 
# markers <- markers[markers$p_val_adj<0.05,]
write.csv(markers,"DEG_information.csv",quote = F,row.names = T)

DEGs <- read.csv("DEG_information.csv",header = T,row.names = 1)
DEGs$percentage <- DEGs$pct.1 - DEGs$pct.2

logFoldChange <- 0.25
Pvalue <- 0.05
P <- "p_val" #p_val_adj

DEG_FC0.25_pval <- DEGs[DEGs[,P] <Pvalue & abs(DEGs$avg_log2FC)>= logFoldChange,]
write.csv(DEG_FC0.25_pval,"DEG_FC0.25_pval.csv",row.names = T,quote = F)

DEGs$Symbol <- rownames(DEGs)
DEGs$color <- ifelse(DEGs[,P] <Pvalue & abs(DEGs$avg_log2FC)>= logFoldChange ,
                     ifelse(DEGs$avg_log2FC> logFoldChange,'Up expression','Down expression'),'Non significant')
table(DEGs$color) # 1814
# Down expression Non significant   Up expression 
#   28              34             161 
up <- filter(DEGs, color == 'Up expression') %>% distinct(Symbol, .keep_all = T)%>%arrange(desc(avg_log2FC)) %>%head(5)
down <- filter(DEGs, color == 'Down expression') %>% distinct(Symbol, .keep_all = T) %>%arrange(avg_log2FC) %>%head(5)
color <- c("Up expression" = "#B61725", "Non significant" = "gray", "Down expression" = "#178082")
shape <- c("Up expression" = 21, "Non significant" = 21, "Down expression" = 21)

pdf(file=paste0("fig1-1.DEG_scatter_symbol.pdf"),width=8,height=6,onefile=FALSE)
ggplot(DEGs, aes(x = (DEGs$pct.1 - DEGs$pct.2), y = avg_log2FC)) +
  geom_point(aes(shape = color, fill = color), size=1) +
  theme_bw() +
  scale_color_manual(values = color) +
  scale_fill_manual(values = color) +
  scale_shape_manual(values = shape) +
  labs(x = "Percentage Difference", y = "log2(Fold Change)") +
  geom_label_repel(data = up,
                   aes(x = (up$pct.1 - up$pct.2), y = up$avg_log2FC, label = Symbol),show.legend = FALSE,
                   # max.overlaps = getOption("ggrepel.max.overlaps", default = 20)
  ) +
  geom_label_repel(data = down,
                   aes(x = (down$pct.1 - down$pct.2), y = down$avg_log2FC, label = Symbol),show.legend = FALSE,
                   # max.overlaps = getOption("ggrepel.max.overlaps", default = 20)
  )
dev.off()

library(clusterProfiler)
ID_enrich <- AnnotationDbi::select(org.Hs.eg.db, keys = rownames(DEG_FC0.25_pval), keytype = "SYMBOL",columns = c('ENTREZID'))
write.csv(as.data.frame(ID_enrich),"./enrich_gene.csv")

de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'hsa', keyType = 'kegg',pAdjustMethod = 'BH',pvalueCutoff = 0.2, qvalueCutoff = 0.05)
kegg_ego <- setReadable(de_kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg_data <- kegg_ego@result %>% filter(p.adjust<0.05)
utils::write.csv(kegg_data,"./KEGG_enrich.csv")
dim(kegg_data) # 97 

de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                   OrgDb = org.Hs.eg.db,     
                   keyType = "ENTREZID",       
                   ont = 'ALL',               
                   qvalueCutoff = 0.2,       # 0.2-1
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH",
                   readable=TRUE)
write.csv(as.data.frame(de_ego),"./GO_enrich.csv")
GO_data <- de_ego@result %>% filter(p.adjust<0.05)
nrow(GO_data) # 796
dplyr::group_by(GO_data,ONTOLOGY) %>% dplyr::summarise(count=n()) # BP-703,CC-7,MF-86

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -p.adjust) %>% dplyr::arrange(order_by = p.adjust) %>% dplyr::slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-p.adjust) %>% dplyr::slice(1:5) %>% dplyr::mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, p.adjust) %>%
  dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-0.4
xaxis_max <- max(-log10(use_pathway$p.adjust)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =10.5, height =7.5)
use_pathway %>%
  ggplot(aes(-log10(p.adjust), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.5, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2, size =3.5, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,2),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()




modules_gene <- read.csv("/data/data1/hanjw/project/202606/PD_HGTCSY-X006012-26-04/scRNA/11_hdWGCNA/modules_gene.csv",row.names = 1)
length(intersect(modules_gene$gene_name,rownames(DEG_FC0.25_pval)))


result <- Hmisc::rcorr(as.matrix(c[,1:5]),as.matrix(c[,8,drop=F]),type="spearman")
res1 <- flattenCorrMatrix(result$r,result$P)       
res2 <- res1 %>% dplyr::filter(column=="Scoregroup")

# 15 express####
dir.create("../14_express")
setwd("../14_express")
library(cowplot)
library(ggpubr)
scRNA2 <- qread("../10_cellchat/Cell_ann_result_All.qs")
gs <-c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
scRNA2@meta.data$group <- factor(scRNA2@meta.data$group,levels = c("Control","Psoriasis"))
table(scRNA2@meta.data$group)
DefaultAssay(scRNA2) <- "RNA3"
dir.create("tsne")
dir.create("umap")
dir.create("gene")
for (i in gs){
  p <- FeaturePlot(object = scRNA2, features =i,label=T,reduction = "tsne",cols=c("lightgrey","red"))
  pdf(file = paste0("tsne/",i,"_05distribution.pdf"), width = 6, height = 6)
  print(p)
  dev.off()
}

for (i in gs){
  p <- FeaturePlot(object = scRNA2, features =i,label=T,reduction = "umap",cols=c("lightgrey","red"))
  pdf(file = paste0("umap/",i,"_05distribution.pdf"), width = 6, height = 6)
  print(p)
  dev.off()
}
exprs <- data.frame(FetchData(object = scRNA2, vars = gs))
exprs$Barcod<-rownames(exprs)
ident<-data.frame()
ident<-data.frame(Barcod=names(scRNA2$orig.ident),celltype=scRNA2$celltype,Group=scRNA2$group)
c<-merge(exprs,ident,by='Barcod') %>% dplyr::select(-1)
library(reshape)
c2 <- melt(c)
Case <- "Psoriasis"
colnames(c2) <- c("celltype","Group","Gene","Expressions")
c2$Gene <- factor(c2$Gene, levels = unique(c2$Gene))
c2$Group <- factor(c2$Group, levels = c("Control",Case))
c2$celltype <- factor(c2$c, levels = unique(c2$celltype))
library(cols4all)
# c4a_gui()
mycol2 <- c("#82ABA3","#EC8F3F")
library(gghalves, lib.loc = "/opt/R/4.2.2/lib/R/library")
mytheme <- theme_bw() +
  theme(panel.grid = element_blank(), 
        axis.text.y = element_text(size = 16,color = 'black'), 
        axis.text.x = element_text(size = 16, angle = 60,hjust = 1,color = 'black'), 
        axis.title.y = element_text(size = 14,colour = 'black'), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.text.y = element_text(size = 16, angle = 0), 
        legend.title = element_text(size = 18,color = 'black'), 
        legend.text = element_text(size = 16),color = 'black') 
p <- ggplot() + geom_half_violin(data = c2[c2$Group == 'Control',],
                                 aes(x = celltype, y = Expressions, fill = Group),
                                 color = 'black',
                                 linewidth = 0.4, 
                                 draw_quantiles = c(0.5), 
                                 scale = 'width') + 
  facet_grid(rows = vars(Gene), scales = 'free_y') +
  geom_half_violin(data = c2[c2$Group == Case,],
                   aes(x = celltype, y = Expressions, fill = Group),
                   color = 'black',
                   linewidth = 0.4, 
                   draw_quantiles = c(0.5), 
                   scale = 'width',side = 'r') + 
  facet_grid(rows = vars(Gene), scales = 'free_y') 
p2 <- p + mytheme +
  scale_fill_manual(values =ggplot2::alpha(mycol2, 0.8)) +
  scale_y_continuous(breaks = seq(0, 5, by = 1)) + 
  labs(y = 'Log Normalized Expression') +
  geom_half_point(data = c2[c2$Group == 'Control',],
                  aes(x = celltype, y = Expressions, color = Group),
                  range_scale = 0.75,
                  size = 0.1,
                  show.legend = F,
                  side = "l")+
  geom_half_point(data = c2[c2$Group == Case,],
                  aes(x = celltype, y = Expressions, color = Group),
                  range_scale = 0.75,
                  size = 0.1,
                  show.legend = F,
                  side = "r")+scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))
pdf(file = "gene/all_gene.pdf", width = 10, height = 12.5)
print(p2)
dev.off()
# colnames(c)[9] <- "HLA-DMA"
library(ggplot2)
for (i in gs){
  data <- c %>% dplyr::select("celltype","Group",i)
  colnames(data) <- c("celltype","Group","Count")
  # data <- data %>% filter(Count!=0)
  pp <- ggplot(data, aes(x = celltype, y = Count, color = Group)) +
    geom_violin(scale = "width",adjust =1,trim = TRUE,mapping = aes(fill = Group),color = 'black',
                linewidth = 0.5) +
    geom_jitter(shape=16,size = 0.5,pch = 20,show.legend = FALSE,
                position = position_jitterdodge(jitter.height=0.01,jitter.width = 0.2,dodge.width = 0.9))+
    # geom_point(position = 'jitter', aes(color = Group),size = 1, alpha = 0.8)+
    ylab("Expression Level") +
    scale_y_continuous(name = "Expression Level")  +
    scale_fill_manual(values = ggplot2::alpha(mycol2, 0.8))+
    scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))+
    stat_compare_means(label = "p.signif", method = "wilcox.test",color='black',size=5,aes(group = Group))+theme_bw() +
    ggtitle(i)+
    theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
          legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 15),
          axis.text.x = element_text(color="black",size=15,angle = 45,hjust = 1),
          axis.text.y = element_text(color="black",size=15),
          axis.title.x = element_text(face="bold", color="black",size=15),
          axis.title.y = element_text(face="bold", color="black",size=15),
          panel.border = element_blank(),panel.background = element_blank(),
          panel.grid.major =element_blank(),panel.grid.minor = element_blank(),
          plot.title = element_text(color="black", size=18, face="bold",hjust=0.5))
  pdf(file = paste0("gene/",i,"_05group_point2.pdf"), width = 10.5, height = 5.5)
  print(pp)
  dev.off()
}
scRNA2$celltype_group <- paste0(scRNA2$celltype,"_",scRNA2$group)
Idents(scRNA2) <- "celltype_group"
df <- AverageExpression(scRNA2, verbose=F)
test <- t(as.data.frame(df$RNA3)[gs,]) %>% as.data.frame() %>% rownames_to_column(var = "celltype") %>% arrange(celltype)
write.csv(test,file = "./gene/gene_express.csv",row.names = F,quote = F)


library(cols4all)
library(gghalves, lib.loc = "/opt/R/4.2.2/lib/R/library")
library(ggplot2)
for (i in gs){
  data <- c %>% dplyr::select("celltype","Group",i)
  colnames(data) <- c("celltype","Group","Count")
  data <- data %>% filter(Count!=0)
  data <- data %>% filter(!celltype %in% names(table(data$celltype)[table(data$celltype)==1]))
  pp <- ggplot(data = data, aes(x = celltype, y = Count,
                                fill = celltype, color = celltype)) +
    geom_half_violin(side = 'R', alpha = 0.6, 
                     position = position_nudge(x = 0.1, y = 0)) +
    geom_half_boxplot(alpha = 0.6,show.legend = F) +
    geom_half_point(alpha = 0.6, side = 'L',show.legend = F,
                    position = position_nudge(x = -0.15, y = 0)) +
    theme_classic() +
    scale_fill_manual(values = color_sample) +
    scale_color_manual(values = color_sample) +
    coord_flip()+
    theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
          legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 16),
          axis.text.x = element_text(color="black",size=15),
          axis.text.y = element_text(color="black",size=15),
          axis.title.x = element_blank(),
          axis.title.y = element_blank())
  pdf(file = paste0("gene/",i,"_yunyu_point.pdf"), width = 8, height = 5.5)
  print(pp)
  dev.off()
}


for (i in gs){
  data <- c %>% dplyr::select("celltype","Group",i)
  colnames(data) <- c("celltype","Group","Count")
  data <- data %>% filter(Count!=0)
  pp <- ggplot(data, aes(x = celltype, y = Count, color = Group)) +
    geom_violin(scale = "width",adjust =1,trim = TRUE,mapping = aes(fill = Group),color = 'black',
                linewidth = 0.5) +
    geom_jitter(shape=16,size = 0.5,pch = 20,show.legend = FALSE,
                position = position_jitterdodge(jitter.height=0.01,jitter.width = 0.2,dodge.width = 0.9))+
    # geom_point(position = 'jitter', aes(color = Group),size = 1, alpha = 0.8)+
    ylab("Expression Level") +
    scale_y_continuous(name = "Expression Level")  +
    scale_fill_manual(values = ggplot2::alpha(mycol2, 0.8))+
    scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))+
    stat_compare_means(label = "p.signif", method = "wilcox.test",color='black',size=5,aes(group = Group))+theme_bw() +
    ggtitle(i)+
    theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
          legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 15),
          axis.text.x = element_text(color="black",size=15,angle = 45,hjust = 1),
          axis.text.y = element_text(color="black",size=15),
          axis.title.x = element_text(face="bold", color="black",size=15),
          axis.title.y = element_text(face="bold", color="black",size=15),
          panel.border = element_blank(),panel.background = element_blank(),
          panel.grid.major =element_blank(),panel.grid.minor = element_blank(),
          plot.title = element_text(color="black", size=18, face="bold",hjust=0.5))
  pdf(file = paste0("gene/",i,"_False0_group_point.pdf"), width = 9.5, height = 5.5)
  print(pp)
  dev.off()
}



# 16 scTenifoldKnk ####
dir.create("../scTenifoldKnk/")
setwd("../scTenifoldKnk/")
scRNA2 <- qread("../7_Keratinocytes/Cell_ann.qs")
Neurons <- subset(scRNA2,celltype=="Basal")
# Neurons2 <- Neurons[rowSums(GetAssayData(Neurons, slot = "counts") > 0) > 0.01 * ncol(Neurons), ]
Neurons2 <- Neurons[rowSums(GetAssayData(Neurons, slot = "counts")) > 0 , ]
library(Seurat)
library(scTenifoldKnk)
library(tidyverse)
countMatrix <- GetAssayData(Neurons2, slot = "counts",assay="RNA3")
countMatrix <- as.data.frame(countMatrix)

gs <- c("CLEC7A","GJB2","CRABP2","GJB6","IFI44")
for(i in gs){
  result <- scTenifoldKnk(countMatrix = countMatrix,
                          gKO = i, 
                          qc = TRUE,
                          nCores = parallel::detectCores(30),
                          qc_mtThreshold = 0.1,
                          qc_minLSize = 1000,
                          nc_nNet = 10, 
                          nc_nCells = 500, 
                          nc_nComp = 3) 
  saveRDS(result, file = paste0(i,"_result.rds"))
}

i <- "CLEC7A"
result <- scTenifoldKnk(countMatrix = countMatrix,
                        gKO = "CLEC7A", 
                        # nCores = parallel::detectCores(30),
                        qc_mtThreshold = 0.1,
                        qc_minLSize = 1000,
                        nc_nNet = 5, 
                        nc_nCells = 500, 
                        nc_nComp = 3) 
saveRDS(result, file = paste0(i,"_result.rds"))
i <- "CLEC7A"

i <- "IFI44"
dir.create(i)
p.adj <- 0.05
Z <- 2
result <- readRDS(paste0(i,'_result.rds'))
result <- result$diffRegulation
diffSig = result[(result$p.value < p.adj & abs(result$Z)>Z),]
write.csv(diffSig,file=paste0(i,"/diffSig_Z2_pvalue0.05.csv"),row.names = F,quote=F)
top_genes <- head(result[order(-result$FC), ], 21)
top_genes <- top_genes[-1,]
library(ggplot2)
ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='steelblue') +
  coord_flip() +
  labs(title="Top 20 Differentially Regulated Genes",
       x="Gene", y="FC") +
  theme_minimal()

ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='steelblue') +
  geom_text(aes(label=round(FC, 1)), hjust=-0.1, size=3) +  
  coord_flip() +
  scale_y_break(c(300,1500), ticklabels=c(0, 2000)) +  
  labs(title="Top 20 Differentially Regulated Genes",
       x="Gene", 
       y="Fold Change (FC)") +
  theme_minimal() +
  theme(legend.position = "none")
ggsave(paste0(i,"/Top20_Differentially_Regulated_Genes.pdf"),width = 5,height = 6)
DEGs_file<-result
DEGs_file <- DEGs_file[-1,]
p.adj <- 0.05
Z <- 2
DEGs_file$p.adj <- DEGs_file$p.value
DEGs_file$p.adj[1:2] <- c(10.5e-08,8.567267e-06)
DEGs_file$color <- ifelse(DEGs_file$p.adj < p.adj & abs(DEGs_file$Z)>= Z,
                          ifelse(DEGs_file$Z> Z,'Up','Down'),'None')
DEGs_file$color <- factor(DEGs_file$color, levels = c("Up","Down","None"))
DEGs_file$Symbol <- DEGs_file$gene
DEGs_file$'-log10(p.adj)' <- -log10(DEGs_file[,'p.adj'])

library(ggrepel)
library(tidyverse)
up <- filter(DEGs_file, color == 'Up') %>% distinct(Symbol, .keep_all =
                                                      T)%>%arrange(desc(Z)) %>%head(5)
down <- filter(DEGs_file, color == 'Down') %>% distinct(Symbol, .keep_all =
                                                          T) %>%arrange(Z) %>%head(5)
mycol <- c("chocolate","#08519c")
pdf(file=paste0(i,"/volcano_symbol.pdf"),width=8,height=6.2)
ggplot(data = DEGs_file,
       aes(x = Z,y = -log10(p.adj),
           color = color)) +
  geom_point(size = 2.2) +
  scale_color_manual(values = mycol)+
  # scale_colour_manual(name = "", values = alpha(mycol, 0.7)) 
  labs(title="",x="Z",y=paste0("-log10(",'pvalue',")"))+
  scale_x_continuous(limits = c(min(DEGs_file$Z), max(DEGs_file$Z))) +
  xlim(c(-max(c(max(DEGs_file$Z),-min(DEGs_file$Z))),
         max(c(max(DEGs_file$Z),-min(DEGs_file$Z)))))+
  geom_label_repel(data = up,
                   aes(x = Z, y = -log10(p.adj), label =
                         Symbol),show.legend = FALSE) +
  geom_label_repel(data = down,
                   aes(x = Z, y = -log10(p.adj), label =
                         Symbol),show.legend = FALSE)+
  geom_hline(yintercept = c(-log10(p.adj)),size = 0.7,color = "black",lty =
               "dashed") +
  geom_vline(xintercept = c(-Z, Z),size = 0.7,color = "black",lty =
               "dashed") + theme_classic() +
  theme(plot.title = element_text(size = 16, hjust = 0.5, face = "bold"))+
  theme(axis.text=element_text(size=13),axis.title=element_text(size=13))+
  theme(legend.text = element_text(size = 14))
dev.off()

library(clusterProfiler)
ID_enrich <- AnnotationDbi::select(org.Hs.eg.db, keys = diffSig$gene[-1], keytype = "SYMBOL",columns = c('ENTREZID'))
write.csv(as.data.frame(ID_enrich),paste0(i,"/enrich_gene.csv"))

de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'hsa', keyType = 'kegg',pAdjustMethod = 'none',pvalueCutoff = 0.05, qvalueCutoff = 0.2)
kegg_ego <- setReadable(de_kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg_data <- kegg_ego@result %>% filter(pvalue<0.05)
utils::write.csv(kegg_data,paste0(i,"/KEGG_enrich.csv"))
dim(kegg_data) #7
de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                   OrgDb = org.Hs.eg.db,     
                   keyType = "ENTREZID",       
                   ont = 'ALL',               
                   qvalueCutoff = 0.2,       # 0.2-1
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "none",
                   readable=TRUE)
write.csv(as.data.frame(de_ego),paste0(i,"/GO_enrich.csv"))
GO_data <- de_ego@result %>% filter(pvalue<0.05)
nrow(GO_data) # 261
dplyr::group_by(GO_data,ONTOLOGY) %>% dplyr::summarise(count=n()) # BP-213,CC-28,MF-20

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -pvalue) %>% dplyr::arrange(order_by = pvalue) %>% dplyr::slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-pvalue) %>% dplyr::slice(1:5) %>% dplyr::mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, pvalue) %>%
  dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-0.7
xaxis_max <- max(-log10(use_pathway$pvalue)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf(paste0(i,'/pathway.pdf'), width =10.5, height =8)
use_pathway %>%
  ggplot(aes(-log10(pvalue), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.6, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2.3, size =3.5, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,5),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()


dd <- "/data/data1/hanjw/project/202606/Psoriasis_HGS-X006019-26-04/result/02_scRNA/GSE228421/16_scTenifoldKnk/"
go_ids <-c("GO:0032496", "GO:0019730", "GO:0030595", "GO:0008544", "GO:0051092", "GO:0030216")
kegg_ids <- c("hsa04382",  "hsa04657")
GO_data <- read.csv(paste0(dd,"CLEC7A/GO_enrich.csv"),row.names = 1)
kegg_data <- read.csv(paste0(dd,"CLEC7A/KEGG_enrich.csv"),row.names = 1)
i <- "CLEC7A"
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data)) %>% 
  dplyr::filter(ID %in% kegg_ids)
GO_data <- GO_data %>% dplyr::filter(ID %in% go_ids)
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  dplyr::arrange(order_by = pvalue) %>% ungroup() %>% 
  rbind(kegg_data2 %>% dplyr::mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, pvalue) %>%
  dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-0.85
xaxis_max <- max(-log10(use_pathway$pvalue)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf(paste0(i,'_pathway.pdf'), width =7.5, height =5.5)
use_pathway %>%
  ggplot(aes(-log10(pvalue), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.6, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =3.2, size =3.5, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,5),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()

# 17.1 Spatial ####
rm(list = ls())
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(stringr)
library(scales)
library(jpeg)
library(R.utils)
library(qs)
dir.create('../15_ST')
# library(lumiHumanIDMapping)
library(GEOquery)
gse_data <- getGEO(GEO = 'GSE253975', destdir = '../../rawdata/', getGPL = F)
# exp_data <- exprs(gse_data[[1]])
# GPL_data <- fData(gse_data[[1]])
Clinical_data <- pData(gse_data[[1]])
group_data <- Clinical_data[, c(1,2,46)]
colnames(group_data)[2:3] <- c('ID', 'group')
write.csv(group_data, './group_data.csv')

fs <- list.files('00_Data/GSE250521_RAW/')
fs
library(stringr)
samples2 <- unique(str_split(fs, '_', simplify = T)[,1])
samples2

samples2 <- samples2[samples2 %in% group_data$ID]


lapply(1:length(samples2), function(i){
  dir.create(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), recursive = T)
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('feature', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), 'features.tsv.gz')) 
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('matrix', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), 'matrix.mtx.gz'))
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('barcodes', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), 'barcodes.tsv.gz'))
  dir.create(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), recursive = T)
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('tissue_hires_image.png.gz', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'tissue_hires_image.png.gz'))
  # file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('tissue_lowres_image.png.gz', fs)]),
  #           to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'tissue_lowres_image.png.gz'))
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('scalefactors_json.json.gz', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'scalefactors_json.json.gz'))
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('tissue_positions_list.csv.gz', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'tissue_positions_list.csv.gz'))
  # file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('aligned_fiducials.jpg.gz', fs)]),
  #           to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'aligned_fiducials.jpg.gz'))
  # file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('detected_tissue_image.jpg.gz', fs)]),
  #           to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'detected_tissue_image.jpg.gz'))
})


wd <- "00_Data/GSE250521/"
project_name <- list.files(wd)
raw_data_dir <- paste0(wd, project_name)
names(raw_data_dir) <- project_name

lapply(project_name, function(sample_id) {
  spatial_dir <- paste0(raw_data_dir[sample_id], '/spatial')
  gz_files <- list.files(spatial_dir, pattern = "\\.gz$", full.names = TRUE, recursive = FALSE)
  lapply(gz_files, function(gz_file) {
    dest_file <- gsub("\\.gz$", "", gz_file)
    if (file.exists(gz_file)) {
      R.utils::gunzip(gz_file, destname = dest_file, remove = TRUE, overwrite = TRUE)
    }
  })
})


# 17.2 read data ####
rm(list = ls())
files <- list.files(path = "../rawdata/GSE225475_RAW/",pattern = "filter.*h5$",recursive = TRUE)

scRNAlist <- list()
for (file in files) {
  sample <- unlist(strsplit(file, "[/]"))[1]
  data <- Read10X_h5(paste0("../rawdata/GSE225475_RAW/",file))
  seurat_obj <- CreateSeuratObject(counts = data, project = sample, min.cells = 3, min.features = 200)
  scRNAlist[[sample]] <- seurat_obj
}

spatial_objects <- lapply(files, function(file){
  sample <- unlist(strsplit(file, "[/]"))[1]
  spe = Read10X_h5(paste0("../rawdata/GSE225475_RAW/",file))  
  image <- Read10X_Image(image.dir = paste0("../rawdata/GSE225475_RAW/",sample),
                         filter.matrix = TRUE, image.name = 'tissue_hires_image.png')   
  
  spe <- CreateSeuratObject(counts = spe, assay = "Spatial",
                            min.cells = 3,
                            project = sample)   
  image <- image[Cells(x = spe)]  
  
  DefaultAssay(object = image) <- "Spatial"   
  spe[[sample]] <- image   
  spe@images[[sample]]@scale.factors$lowres <- spe@images[[sample]]@scale.factors$hires
  # spe@images[[sample]]@key <- paste0(sample_id, "_")
  
  # for (i in colnames((spe@images$sample_id@coordinates))) {
  #   spe@images$sample_id@coordinates[[i]] <- as.integer(spe@images$sample_id@coordinates[[i]])
  # }
  SpatialFeaturePlot(spe, features = "nFeature_Spatial")   
  return(spe)
})

names(spatial_objects) <- gsub("/.*","",files)

merged_spe <- merge(spatial_objects[[1]], 
                    y = spatial_objects[-1],
                    add.cell.ids = names(spatial_objects))
# seurat.obj <- JoinLayers(merged_spe,assay = "Spatial")
seurat.obj <- merged_spe
seurat.obj$sample <- seurat.obj$orig.ident
seurat.obj$orig.ident <- 'GSE225475'
qsave(seurat.obj, file = './merged_spe.qs')

# 17.3 QC Normalize ####
rm(list = ls())
merged_spe <- qread('./merged_spe.qs')
merged_spe[["percent.mt"]] <- PercentageFeatureSet(merged_spe, pattern = "^MT-")
# merged_spe[["percent.ribo"]] <- PercentageFeatureSet(merged_spe, pattern = "^RPS|^RPL")
merged_spe[["percent.hb"]] <- PercentageFeatureSet(merged_spe, pattern = "^HB")
# QC

scRNAlist_before <- list()
plotvln_before <- merged_spe@meta.data
table(plotvln_before$orig.ident)
names(color_sample) <- unique(plotvln_before$sample)
for (i in c("nCount_Spatial","nFeature_Spatial","percent.mt","percent.hb")){
  plotvln <- plotvln_before[,c("sample",i)]
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  scRNAlist_before[[i]] <- p
}

violin_before <- CombinePlots(plots = scRNAlist_before,nrow=1,legend='none')
merged_spe
# 20242 features across 7570 samples within 1 assay

merged_spe1 <- subset(merged_spe, subset = nFeature_Spatial < 10000 &nCount_Spatial < 50000 & percent.mt < 20 & percent.hb < 1)
merged_spe1
# 20242 features across 7059 samples within 1 assay 

scRNAlist_after <- list()
plotvln_after <- merged_spe1@meta.data
table(plotvln_after$sample)
names(color_sample) <- unique(plotvln_after$sample)
for (i in c("nCount_Spatial","nFeature_Spatial","percent.mt","percent.hb")){
  plotvln <- plotvln_after[,c("sample",i)]
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  scRNAlist_after[[i]] <- p
}
violin_after <- CombinePlots(plots = scRNAlist_after,nrow=1,legend='none')
violin_merge <- violin_before/violin_after
ggsave("violin_merge.pdf", plot = violin_merge, width = 15.5, height =8.5)

# merged_spe1 <- SCTransform(merged_spe1, assay = "Spatial", verbose = T)
merged_spe1 <-  merged_spe1 %>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData()
pdf(file = "Top10_Variable_Genes.pdf", width=10,height=8)
top10 <- head(x=VariableFeatures(object = merged_spe1),10)
plot1 <- VariableFeaturePlot(object = merged_spe1)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
dev.off()


merged_spe1 <- RunPCA(merged_spe1, verbose = FALSE)
pdf(file="Elbowplot.pdf",width=10,height=8)
ElbowPlot(merged_spe1, ndims=50)
dev.off()
library(harmony)
merged_spe1 <- RunHarmony(merged_spe1, 
                          group.by.vars = "sample", 
                          plot_convergence = TRUE)
merged_spe1 <- FindNeighbors(merged_spe1, reduction = "harmony", dims = 1:30)
merged_spe1 <- FindClusters(merged_spe1, verbose = FALSE, resolution = 0.3)
merged_spe1 <- RunUMAP(merged_spe1, reduction = "harmony", dims = 1:30)


plot3 <- CellDimPlot(merged_spe1,group.by="seurat_clusters",reduction="umap",theme_use="theme_blank",
                     palcolor =color_sample,label = F) 
ggsave(filename = "DimPlot_umap.pdf", width = 9, height = 6, plot = plot3)


p2 <- SpatialDimPlot(merged_spe1, label = TRUE,
                     label.size = 3,
                     pt.size.factor = 2,
                     image.alpha = 0.6,
                     ncol = 3)
ggsave(filename = "SpatialDimPlot.pdf", width = 16, height = 11, plot = p2)
dev.off()
# qsave(p2, file = './SpatialDimPlot.qs')
qsave(merged_spe1, file = './merged_spe1_after_Normalize.qs')


# 17.4 sc > st ####
rm(list = ls())
library(qs)
library(Seurat)
# seurat.obj <- qread("../GSE228421/7_Keratinocytes/Cell_ann.qs")
seurat.obj <- qread("../GSE228421/10_cellchat/Cell_ann_result_All.qs")
table(seurat.obj$celltype)
Neurons <- qread("../GSE228421/Cor/hsa00562_irGSEA_result.qs")
Neurons$Scoregroup <- if_else(Neurons$Scoring>median(Neurons$Scoring),"high","low")
table(Idents(Neurons), Neurons$Scoregroup)
Neurons$celltype <- paste0(Neurons$celltype,"_",Neurons$Scoregroup)
Idents(Neurons) <- Neurons$celltype
seurat.hub <- Neurons
seurat.obj$celltype <- as.character(Idents(seurat.obj))
seurat.hub$celltype <- as.character(Idents(seurat.hub))
seurat.obj$celltype <- ifelse(seurat.obj$celltype=="Basal",
                              seurat.hub$celltype[match(colnames(seurat.obj),colnames(seurat.hub))],
                              seurat.obj$celltype)
table(seurat.obj$celltype)
seurat.obj$celltype <- factor(seurat.obj$celltype,levels = c("Basal_high","Basal_low","EMT","Endothelial","AppendageEpi",
                                                             "Fibroblasts","Macrophages","Mast",     
                                                             "Melanocytes","Mitotic","Pericyte","Spinosum","T"))
Idents(seurat.obj) <- seurat.obj$celltype
table(Idents(seurat.obj))

merged_spe1 <- qread('./merged_spe1_after_Normalize.qs')

anchors <- FindTransferAnchors(
  reference = seurat.obj,
  query = merged_spe1,
  normalization.method = "LogNormalize",   
  reference.assay = "RNA",   
  query.assay = "Spatial",   
  dims = 1:30,
  reduction = "cca"   # cca
)

predictions <- TransferData(anchorset = anchors, refdata = seurat.obj$celltype,
                            weight.reduction = 'cca', dims = 1:30)

spatial_data <- AddMetaData(merged_spe1, metadata = predictions)
qsave(spatial_data, file = './After_anchors_spatial_data.qs')
qsave(seurat.obj,file = "Cell_ann.qs")


# 17.5 plot ####
rm(list = ls())
spatial_data <- qread('./After_anchors_spatial_data.qs')
seurat.obj <- qread("./Cell_ann.qs")
names(color_sample) <- levels(Idents(seurat.obj))
library(patchwork)
plot_list <- list()
o <- 0
for (sam in unique(spatial_data$sample)) {
  o <- o + 1
  sample_data <- subset(spatial_data, subset = sample == sam)
  p <- SpatialDimPlot(sample_data,
                      group.by = "predicted.id",
                      pt.size.factor = 2,alpha = 0.9,
                      label = F,cols = color_sample,
                      label.size = 3) +
    ggtitle(paste("Sample:", sam))
  plot_list[[o]] <- p
  # pdf(paste0(sam,".pdf"), width = 8.5, height = 8.5)
  # print(p)
  # dev.off()
}
combined_plot <- wrap_plots(plot_list, ncol = 3, nrow = 2)

pdf("All_CellTypes_Combined.pdf", width = 22, height = 11)
print(combined_plot)
dev.off()

for (gene in gs){
  pdf(paste0('Plot1/', gene, '.pdf'), height = 11, width = 22)
  p <- SpatialFeaturePlot(spatial_data, features = gene, pt.size.factor = 2,ncol = 3) &
    scale_fill_gradientn(
      colors = c("grey","#FF4500"),
      na.value = "grey90"
    )
  print(p)
  dev.off()
}

# 17.6 score####
# https://www.jianshu.com/p/c51c7d46e812
library(qs)
spatial_data <- qread(file.path("./After_anchors_spatial_data.qs"), nthreads = 50)


b <- c("hsa00562")
library(KEGGREST)
gs<-keggGet(b)
genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
genelist <- genes[1:length(genes)%%3 ==2] 

geneSets <- list("gene" = genelist)
spatial_data <- AddModuleScore(object =spatial_data,
                               features = geneSets,
                               name = "Necroptosis_score")
spatial_data@meta.data$hsa00562 <- spatial_data@meta.data$Necroptosis_score1
pdf(file = './pathway_score.pdf', height = 11, width =22)
SpatialFeaturePlot(
  spatial_data,
  features = c("hsa00562"),
  # alpha = c(0.1, 1),
  pt.size.factor = 2,
  ncol = 3,
  min.cutoff = 0,
  max.cutoff = 1
) 
dev.off()

spatial_data

composition <- as.data.frame(spatial_data@meta.data[,c(10:22)])
head(composition)
colnames(composition) <- gsub("^prediction\\.score\\.", "", colnames(composition))
colnames(composition) <- gsub("\\.", "_", colnames(composition))
new_assay <- CreateAssayObject(
  counts = t(composition)
)

spatial_data[["c2l_props"]] <- new_assay

DefaultAssay(spatial_data) <- "c2l_props"
for(sam in unique(spatial_data$sample)[-1]){
  sample_data <- subset(spatial_data, subset = sample == sam)
  plot_list <- list()
  o <- 0
  for(i in gsub("_","-",unique(sample_data$predicted.id))){
    o <- o+1
    p <- SpatialFeaturePlot(sample_data, keep.scale = NULL, features = i) 
    plot_list[[o]] <- p
  }
  combined_plot <- wrap_plots(plot_list, ncol = 4, nrow = 3)
  pdf(paste0(sam,"/CellTypes_Score.pdf"), width = 22, height = 15.5)
  print(combined_plot)
  dev.off()
}



# 17.7.mistyR ####
library(qs)
library(mistyR)
library(future)
library(Seurat)
library(SeuratObject)
# Data manipulation
library(tidyverse)
# Distances
library(distances)

spatial_data <- qread(file.path('After_anchors_spatial_data.qs'), nthreads = 50)
table(spatial_data$predicted.id)

composition <- as.data.frame(spatial_data@meta.data[,c(4,10:22)])
head(composition)
colnames(composition) <- gsub("^prediction\\.score\\.", "", colnames(composition))
colnames(composition) <- gsub("\\.", "_", colnames(composition))

for(sam in unique(composition$sample)){
  dir.create(sam)
  composition_sam <- composition %>% dplyr::filter(sample==sam) %>% dplyr::select(-1)
  composition_sam <- composition_sam[,colSums(composition_sam)>0]
  geometry <- GetTissueCoordinates(spatial_data, image = sam,cols = c("imagerow","imagecol"),scale = NULL)
  geometry2 <- geometry[,-c(3)]
  colnames(geometry2) <- c("imagerow","imagecol")
  geom_dist <- as.matrix(distances(geometry2))
  
  dist_nn <- apply(geom_dist, 1,function(x) (sort(x)[2]))
  paraview_radius <- ceiling(mean(dist_nn+ sd(dist_nn)))
  
  heart_views <- create_initial_view(composition_sam) %>%
    add_paraview(geometry2, l= paraview_radius, family ="gaussian")
  
  run_misty(heart_views,paste0(sam,"/vignette_structural_pipeline"))
  misty_results <- collect_results(paste0(sam,"/vignette_structural_pipeline"))
  
  plot_improvement_stats(misty_results,"multi.R2")
  ggsave(filename = paste0(sam,"/multi_R2.pdf"),width = 6.5,height = 5)
  plot_improvement_stats(misty_results,"gain.R2")
  ggsave(filename = paste0(sam,"/gain_R2.pdf"),width = 6.5,height = 4.5)
  
  plot_view_contributions(misty_results)
  ggsave(filename = paste0(sam,"/contributions.pdf"),width = 6.5,height = 4.5)
  
  views_available <- unique(misty_results$contributions$view)
  views_available <- views_available[
    grepl("intra|para", views_available) & !grepl("^p\\.", views_available)
  ]
  for (v in views_available) {
    pdf(paste0(sam,"/interaction_heatmap_", gsub("\\.", "_", v), ".pdf"),width = 10,height = 8)
    plot_interaction_heatmap(misty_results,view = v,clean = TRUE)
    dev.off()
  }
  for (v in views_available) {
    pdf(paste0(sam,"/pinteraction_communities_", gsub("\\.", "_", v), ".pdf"),width = 10,height = 8)
    plot_interaction_communities(misty_results,view = v)
    dev.off()
  }
  temp <- misty_results$importances.aggregated 
  write.csv(temp,file=paste0(sam,"/importances.csv"),quote = F,row.names = F)
}




# GSE188954 ####
mytheme <- theme_classic()+
  theme(
    axis.text.x.bottom = element_text(angle = 45,hjust = 1,size = 14,color = "black"),
    axis.text.y.left = element_text(size = 16,color = "black"),
    axis.title.y.left = element_blank(),
    axis.title.x.bottom = element_blank(),
    axis.ticks.length=unit(.2, "cm"),
    plot.title = element_text(size = 18,hjust = 0.5),
    legend.position = "none")
color_sample<- c("#E1822B", "#3575A2", "#8A9B8C", "#A89BB2", "#BFB59D", "#6F8B5D", "#7E6A9B", "#B87C4C", "#D4D4D4",
                 "#8ECFC9","#fd9f6b","#FF4500","#FF6347","#a1d99b","#82B0D2","#FFC0CB","#FFA07A","#C76DA2","#756fb3","#e5f5e0","#FF8C00")

library(Seurat)
library(dplyr)
library(tidyverse)
library(patchwork)
library(data.table)
fs <- list.files('./GSE188954_RAW/','^GSM')
samples <- str_split(fs,'_',simplify = T)[,1]
samples
dir.create("./scRNA_data")
lapply(unique(samples),function(x){
  y=fs[grepl(x,fs)]
  folder=paste0("./scRNA_data/", str_split(y[1],'_',simplify = T)[,1])
  dir.create(folder,recursive = T)
  file.copy(paste0("./GSE188954_RAW/",y[1]),file.path(folder,"barcodes.tsv.gz"))
  file.copy(paste0("./GSE188954_RAW/",y[2]),file.path(folder,"features.tsv.gz"))
  file.copy(paste0("./GSE188954_RAW/",y[3]),file.path(folder,"matrix.mtx.gz"))
})

wd <- "./scRNA_data/"
project_name <- list.files(wd)
raw_data_dir <- paste0(wd, project_name)
names(raw_data_dir) <- project_name
singleCell.data <- Read10X(data.dir =raw_data_dir)
singleCell.data <- CreateSeuratObject(counts = singleCell.data,min.cells = 3,min.features = 200)
table(singleCell.data@meta.data$orig.ident)
setwd("./scRNA/")
qsave(singleCell.data, file = "GSE188954.qs")

# 1 ZK####
dir.create("1_zhikong")
setwd("./1_zhikong/")
singleCell.data <- qread("../GSE188954.qs")
table(singleCell.data@meta.data$orig.ident)

scRNAlist_before <- list()
singleCell.data[["mt_percent"]] <- PercentageFeatureSet(singleCell.data, pattern = "^Mt")
singleCell.data[["hb_percent"]] <- PercentageFeatureSet(singleCell.data,pattern = "^Hb")
plotvln_before <- singleCell.data@meta.data
colnames(plotvln_before)[1] = c("sample")
# plotvln_before$sample <- sapply(strsplit(rownames(plotvln_before), "_"), `[`, 1)
table(plotvln_before$sample)
names(color_sample) <- unique(plotvln_before$sample)
for (i in c("nCount_RNA","nFeature_RNA","mt_percent","hb_percent")){
  plotvln <- plotvln_before[,c("sample",i)]
  # colnames(plotvln)[1] <- "sample"
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  scRNAlist_before[[i]] <- p
}
violin_before <- CombinePlots(plots = scRNAlist_before,nrow=1,legend='none')
scRNAlist_after <- list()
scRNA1 <- subset(singleCell.data, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & nCount_RNA > 200 &nCount_RNA <50000 & 
                   mt_percent < 10 & hb_percent < 1 ) 
plotvln_after <- scRNA1@meta.data
colnames(plotvln_after)[1] = c("sample")
# plotvln_after$sample <- sapply(strsplit(rownames(plotvln_after), "_"), `[`, 1)
table(plotvln_after$sample)
names(color_sample) <- unique(plotvln_after$sample)
for (i in c("nCount_RNA","nFeature_RNA","mt_percent","hb_percent")){
  plotvln <- plotvln_after[,c("sample",i)]
  # colnames(plotvln)[1] <- "sample"
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample)+
    scale_color_manual(values = color_sample)+
    mytheme
  scRNAlist_after[[i]] <- p
}
violin_after <- CombinePlots(plots = scRNAlist_after,nrow=1,legend='none')
violin_merge <- violin_before/violin_after
ggsave("vlnplot_merge.pdf", plot = violin_merge, width = 15.5, height =9)
qsave(scRNA1,file = "scRNA1.qs")
rm(list = ls())


# 2 Harmony ####
dir.create("../2_gaobian")
setwd("../2_gaobian/")
singleCell.data <- qread("../1_zhikong/scRNA1.qs")
dim(singleCell.data) #21405 36404

library(harmony)
singleCell.data1 <-  singleCell.data%>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData()
pdf(file="Top10_Variable_Genes.pdf",width=10,height=8)
top10 <- head(x=VariableFeatures(object = singleCell.data1),10)
plot1 <- VariableFeaturePlot(object = singleCell.data1)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
# CombinePlots(plots = list(plot1, plot2))
plot2
dev.off()
singleCell.data1 <- RunPCA(singleCell.data1, npcs = 50, verbose = FALSE)
pdf(file="fig1-1.Elbowplot.pdf",width=10,height=8)
ElbowPlot(singleCell.data1,ndims=30)
dev.off()

scRNA1 <- singleCell.data1
scRNA1@meta.data$sample <- scRNA1@meta.data$orig.ident
table(scRNA1@meta.data$sample)
scRNA1@meta.data$orig.ident <- "GSE188954"  
table(scRNA1@meta.data$orig.ident) #36404         
scRNA1@meta.data <- scRNA1@meta.data %>% 
  mutate(group= if_else(sample %in% c("GSM5024746","GSM5024747"),"Control","Psoriasis"))
table(scRNA1@meta.data[["group"]]) 
table(scRNA1@meta.data$group) #Psoriasis-18241    Control-18163           
scRNA1@meta.data$group <- factor(scRNA1@meta.data$group,levels = c("Control","Psoriasis"))

scRNA1 <- scRNA1 %>% RunHarmony("sample", plot_convergence = TRUE)
PC = 30
scRNA1 <- JackStraw(object = scRNA1, num.replicate = 100, dims = PC)
scRNA1 <- ScoreJackStraw(object = scRNA1, dims = 1:PC)
pdf(file="fig1-2.Linear_P.pdf",width=10,height=8)
JackStrawPlot(object =scRNA1, dims = 1:PC)
dev.off()
scRNA2 <- scRNA1
qsave(scRNA2,"Cell_Doublet.qs")
scRNA2 <- qread("./Cell_Doublet.qs")

library(DoubletFinder)
library(dplyr)
makecore <- function(workcore){
  # if(!require(Seurat))install.packages('Seurat')
  # if(!require(future))install.packages('future')
  plan("multisession", workers = workcore)
  # options(future.globals.maxSize= memory*1024*1024**2)
}
makecore(5)
DefaultAssay(scRNA2) <- 'RNA'
sweep.res.list_kidney <- paramSweep(scRNA2, PCs = 1:30,
                                    sct = FALSE)
sweep.stats_kidney <- summarizeSweep(sweep.res.list_kidney, GT = FALSE)
bcmvn_kidney <- find.pK(sweep.stats_kidney)
head(sweep.stats_kidney)
head(bcmvn_kidney)
pK_bcmvn <- bcmvn_kidney$pK[which.max(bcmvn_kidney$BCmetric)] %>% as.character() %>% as.numeric() 
pK_bcmvn  # 0.16
annotations <- scRNA2@meta.data$celltype
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.05*nrow(scRNA2@meta.data))  
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
options(future.globals.maxSize = 10000 * 1024^3)
scRNA2 <- doubletFinder(scRNA2, PCs = 1:30, pN = 0.25, 
                        pK = pK_bcmvn, nExp = nExp_poi, reuse.pANN = F,
                        sct = FALSE)
names(scRNA2@meta.data)
table(scRNA2$DF.classifications_0.25_0.12_1820)  
scRNA2 = RunTSNE(scRNA2,  reduction = "harmony",dims = 1:30)
scRNA2 <- RunUMAP(scRNA2, reduction = "harmony", dims = 1:30)
qsave(scRNA2,"Cell_Doublet.qs")
gc()
# scRNA2 <- qread("Cell_Doublet.qs")
library(SCP)
# colnames(scRNA2@meta.data)[8]
plot3 <- CellDimPlot(scRNA2,group.by="DF.classifications_0.25_0.12_1820",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = F) +theme(legend.title = element_blank())
plot4 <- CellDimPlot(scRNA2,group.by="DF.classifications_0.25_0.12_1820",reduction="umap",theme_use="theme_blank",
                     palcolor =color_sample,label = F) +theme(legend.title = element_blank())
tSNE_UMAP <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file="figS1.doublets_cell.pdf", height =6.5, width = 15)
print(tSNE_UMAP)
dev.off()
library(ggplot2)
cell.prop <-as.data.frame(prop.table(table(scRNA2$group, scRNA2$DF.classifications_0.25_0.12_1820)))
head(cell.prop)
colnames(cell.prop)<-c("Group","Identification","proportion")  
pdf(file="figS2.doublets_group_proportion.pdf", height =5.5, width = 4.5)
ggplot(cell.prop,aes(Group,proportion,fill=Identification))+
  geom_bar(stat="identity",position="fill")+
  ggtitle("")+
  theme_bw()+scale_fill_manual(values = color_sample)+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))+
  theme( axis.text.x.bottom = element_text(angle = 0,hjust = 0.5,vjust = 1))
dev.off()
scRNA2 <- scRNA2[,scRNA2$DF.classifications_0.25_0.12_1820=='Singlet']
qsave(scRNA2,"Cell_ann_result_afterDoublet.qs")
table(scRNA2@meta.data$orig.ident) #34584  
table(scRNA2@meta.data$group) # Psoriasis-17358     Control-17226     

# 3 Cluster####
dir.create("../3_cluster")
setwd("../3_cluster/")
scRNA1 <- qread("../2_gaobian/Cell_ann_result_afterDoublet.qs")
scRNA2 <- FindNeighbors(scRNA1, reduction = "harmony", dims = 1:30)
seq <- seq(0.1, 0.5, by = 0.1)
for(i in seq){
  scRNA2 <- FindClusters(object = scRNA2, verbose = T, resolution = seq)
}
library(clustree)
pdf('figS1.resolution_SANs.pdf',height = 15, width = 15)
clustree(scRNA2) +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette = "Set1") +
  scale_edge_color_continuous(low = "grey80", high = "red")
dev.off()
table(scRNA2@meta.data$RNA_snn_res.0.1)
scRNA2 <- FindClusters(scRNA2, resolution = 0.1)
scRNA2$seurat_clusters <- scRNA2$RNA_snn_res.0.1
scRNA2$seurat_clusters <- factor(scRNA2$seurat_clusters,levels = 0:16)

scRNA2 = RunTSNE(scRNA2,  reduction = "harmony",dims = 1:30)
plot1 = DimPlot(scRNA2, reduction = "tsne",group.by = "seurat_clusters",cols = color_sample,label = T)
scRNA2 <- RunUMAP(scRNA2, reduction = "harmony", dims = 1:30)
plot2 = DimPlot(scRNA2, reduction = "umap",group.by = "seurat_clusters",cols = color_sample,label = T)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
ggsave(filename = "./tSNE_UMAP_plot.pdf",tSNE_UMAP,wi = 16.5,he = 7)
qsave(scRNA2,"Cell_tsne_cluster_result.qs")

# 4 CellMarker####
dir.create("../4_CellMarker")
setwd("../4_CellMarker/")
scRNA2 <- qread(file = "../3_cluster/Cell_tsne_cluster_result.qs")
table(scRNA2@meta.data$group)
scRNA2[["RNA3"]] <- as(object = scRNA2[["RNA"]], Class = "Assay")
marker <- read_delim("./marker.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE) %>% as.data.frame()
# marker$gene <- str_to_title(marker$gene)
# marker[3,2] <- "Hba-a1"
gene <- marker$gene
pdf(file = "Marker_cluster.pdf", width = 15, height = 9)
DotPlot(scRNA2,features = gene,assay='RNA3')+coord_flip()
dev.off()
# ddd <-subset(scRNA2,seurat_clusters %in% c("2","10","12"))
# singleCell.markersddd <- FindAllMarkers(ddd, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) 


scRNA2 = RenameIdents(scRNA2,"0"="Keratinocytes","4"="Keratinocytes","1"="Fibroblasts","2"="Fibroblasts",
                      "7"="Fibroblasts","8"="Fibroblasts","5"="Pericyte","15"="Pericyte","13"="Endothelial",
                      "11"="LEC","10"="Schwann","6"="T","9"="T","12"="Mast","3"="Macrophages","14"="Macrophages","16"="MuSCs")
scRNA2$celltype <- scRNA2@active.ident
scRNA2@meta.data$CB <- rownames(scRNA2@meta.data)
# scRNA2@meta.data$CB <- gsub("*_","-",scRNA2@meta.data$CB)
# rownames(scRNA2@meta.data) <- gsub("*_","-",rownames(scRNA2@meta.data))
# names(scRNA2@active.ident) <- gsub("*_","-",names(scRNA2@active.ident))
# colnames(scRNA2@assays$RNA3) <- gsub("*_","-",colnames(scRNA2@assays$RNA3))
table(scRNA2@meta.data$group)
table(scRNA2@meta.data$celltype)
pdf(file = "Marker_cell.pdf", width = 15, height = 9)
DotPlot(scRNA2,features = gene,assay='RNA3')+coord_flip()
dev.off()
qsave(scRNA2, file = "Cell_ann.qs")

source("~/data/public/bubble_split.R")
DefaultAssay(scRNA2) <- "RNA3"
bubble_split(seu.obj = scRNA2,celltype.column = "celltype",
             celltype.order = levels(Idents(scRNA2)),
             group.column = "group",deg = marker,
             rect_color = "red",rect_size = 0.8)
ggsave("Marker_group.pdf",width = 48.5,height = 10.5,units = "cm")

library(Seurat)
library(dplyr)
library(pheatmap)
library(cols4all)
library(ComplexHeatmap)
library(circlize)
aver_dt <- AverageExpression(scRNA2,assays = 'RNA3',
                             features = gene,
                             group.by = 'celltype',
                             slot = 'data') 
aver_dt <- as.data.frame(aver_dt$RNA3)
#ComplexHeatmap
mycol2 <- colorRamp2(c(-2, 0, 2), c("#0da9ce", "white", "#e74a32"))

aver_dtt <- t(scale(t(aver_dt)))
# c4a_gui()
# cols <- c4a('classic10light', 13)
cols <- color_sample[1:10]
cell_anno <- data.frame(cell_anno = colnames(aver_dt),row.names = colnames(aver_dt))
names(cols) <- cell_anno$cell_anno
cell <- data.frame(colnames(aver_dtt))
colnames(cell) <- 'cell'

col_anno <- HeatmapAnnotation(df = cell,
                              show_annotation_name = F,
                              gp = gpar(col = 'white', lwd = 2),
                              col = list(cell = cols))
row_cols <- setNames(rep(cols,times = c(6,6,4,6,2,4,5,4,5,4)), rownames(aver_dtt))
row_anno <- rowAnnotation(foo = anno_text(rownames(aver_dtt),
                                          location = 0,
                                          just = "left",
                                          gp = gpar(fill = row_cols,
                                                    col = "black",
                                                    fontface = 'italic'),
                                          width = max_text_width(rownames(aver_dtt))*1.25))
pdf("Marker.pdf",width = 10,height = 12)
Heatmap(aver_dtt,
        name = 'expression',
        col = mycol2,
        cluster_columns = F,
        cluster_rows = F,
        column_names_side = c('top'), 
        column_names_rot = 60, 
        row_names_gp = gpar(fontsize = 12, fontface = 'italic'), 
        rect_gp = gpar(col = "white", lwd = 1.5),
        column_names_gp = gpar(fontsize = 18, fontface = "bold"),
        top_annotation = col_anno) + row_anno
dev.off()

plot1 <- DimPlot(scRNA2, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(scRNA2, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
pdf(file = "umapCellMarker.pdf", width = 16, height = 7)
print(tSNE_UMAP)
dev.off()

library(SCP)
plot3 <- CellDimPlot(scRNA2,group.by="celltype",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = T) 
plot4 <- CellDimPlot(scRNA2,group.by="celltype",reduction="umap",palcolor =color_sample,label = T) 
tSNE_UMAP2 <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file = "umapCellMarker2.pdf", width = 16, height = 7)
print(tSNE_UMAP2)
dev.off()

plot5 <- CellDimPlot(scRNA2,group.by="celltype",split.by = 'group',reduction="umap",palcolor =color_sample,label = T) 
pdf(file = "umapCellMarker_group.pdf", width = 20, height = 7)
print(plot5)
dev.off()

table(scRNA2$sample)
prop.table(table(Idents(scRNA2)))
table(Idents(scRNA2), scRNA2$sample)
Cellratio <- prop.table(table(Idents(scRNA2), scRNA2$sample), margin = 2)
Cellratio
Cellratio <- as.data.frame(Cellratio)
colourCount = length(unique(Cellratio$Var1))
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=14),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio$Var1))])
ggsave("Sample_cellpercent.pdf",height=7, width=10)

Cellratio2 <- prop.table(table(Idents(scRNA2), scRNA2$group), margin = 2)
Cellratio2
Cellratio2 <- as.data.frame(Cellratio2)
colourCount = length(unique(Cellratio2$Var1))
library(ggplot2)
ggplot(Cellratio2) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y ='Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=16),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio2$Var1))])
ggsave("Group_cellpercent.pdf",height=7, width=10)

library(ggpubr)
celltype_ratio <- scRNA2@meta.data %>%
  group_by(sample, celltype) %>%
  summarise(n=n()) %>%
  mutate(relative_freq = n/sum(n))
celltype_ratio <- celltype_ratio %>% mutate(Group= if_else(sample %in% c("GSM5024746","GSM5024747"),"Control","Psoriasis"))
celltype_ratio$Group <- factor(celltype_ratio$Group,levels = c("Control","Psoriasis"))
celltype_ratio$celltype <- factor(celltype_ratio$celltype)
write.csv(celltype_ratio,"Cell_sample_Type.csv",row.names = T,quote = F)
table(Idents(scRNA2), scRNA2$orig.ident)
# Keratinocytes      9340
# Fibroblasts       14431
# Pericyte           2228
# Endothelial         574
# LEC                 644
# Schwann             669
# T                  2027
# Mast                617
# Macrophages        3660
# MuSCs               394

library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
# remotes::install_github("Japrin/sscVis")
# devtools::install_github("Japrin/STARTRAC")

in.dat <- scRNA2@meta.data
R_oe <- calTissueDist(in.dat,
                      byPatient = F,
                      colname.cluster = "celltype",
                      colname.patient = "stim",
                      colname.tissue = "group",
                      method = "chisq", 
                      min.rowSum = 0) 
R_oe
col_fun <-colorRamp2(c(min(R_oe,na.rm  =  TRUE),1,max(R_oe,na.rm  =TRUE)), 
                     c("#f6f8e6",  "#f9a33e",  "red"))
# col_fun = colorRamp2(c(0,2),c("#f6f8e6","#e65100"))
# R_oe <- R_oe[,c(3,1,2)]
p1 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = T, 
              cluster_rows = T, 
              cluster_columns = F,
              row_names_side = 'right', 
              show_column_names = T,
              show_row_names = T,
              col = col_fun,
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "Ro/e",
                at =  seq(0,max(R_oe),by=0.5),
                labels =  seq(0, max(R_oe),by=0.5)
                # legend_gp = gpar(fill = col_fun(at))
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.2f", R_oe[i, j]), x, y, gp = gpar(fontsize = 8))
              }
)

p2 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = TRUE,
              cluster_rows = T,
              cluster_columns = F,
              row_names_side = 'right',
              # column_names_side = "top", 
              show_column_names = TRUE,
              show_row_names = TRUE,#row_split = 3,
              col = col_fun,
              row_names_gp = gpar(fontsize = 12),
              column_names_gp = gpar(fontsize = 12),
              heatmap_legend_param = list(title = "Ro/e",
                                          at = c(0, max(R_oe)),
                                          labels = c("0", "Max.")  
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {value <- R_oe[i, j]
              symbol <- if(value == 0) {"−"}
              else if(value > 0 & value < 0.2) {"+/−"} 
              else if(value >= 0.2 & value <= 0.8) {"+"} 
              else if(value > 0.8 & value <= 1) {"++"} 
              else if(value > 1) {"+++"}
              grid.text(symbol, x, y, 
                        gp = gpar(fontsize = 10,col = "black"))})
pdf("STARTRAC_Roe.pdf",width = 10,height = 6)
p1+p2
dev.off()

# 5 Findermarker ####
dir.create("./5_Findermarker")
setwd("../5_Findermarker")
scRNA2 <- qread("../4_CellMarker/Cell_ann.qs")
table(scRNA2$group,scRNA2$celltype)
table(scRNA2$celltype)
for(i in unique(scRNA2$celltype)[c(9)]){
  seurat.hub2 <- subset(x=scRNA2,celltype==i)
  diff_gene <- FindMarkers(seurat.hub2,
                           group.by = "group",
                           assay='RNA',
                           logfc.threshold = 0.25,
                           min.pct = 0.1,
                           test.use = "wilcox",
                           ident.1 = "Psoriasis",
                           ident.2 = "Control")
  Score_DEG <- diff_gene %>% dplyr::mutate(direction=if_else(p_val_adj>0.05|abs(avg_log2FC)<1,'stable',
                                                             if_else(avg_log2FC>= 1,'up', 'down')))
  write.csv(Score_DEG,paste0(i,"_DEGs.csv"))
  
  Score_DEG$symbol <- rownames(Score_DEG)
  library(clusterProfiler)
  ID_enrich <- AnnotationDbi::select(org.Mm.eg.db, keys = Score_DEG[Score_DEG$direction!="stable",7], keytype = "SYMBOL",columns = c('ENTREZID'))
  write.csv(as.data.frame(ID_enrich),paste0(i,"_enrich_gene.csv"))
  
  de_kegg <-enrichKEGG(gene= ID_enrich$ENTREZID, organism= 'mmu', keyType = 'kegg',pAdjustMethod = 'BH',pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  kegg_ego <- setReadable(de_kegg, 'org.Mm.eg.db', 'ENTREZID')
  kegg_data <- kegg_ego@result %>% filter(p.adjust<0.05)
  write.csv(kegg_data,paste0(i,"_KEGG.csv"))
  # dim(kegg_data) # 46/41/73
  
  de_ego <- enrichGO(gene = ID_enrich$ENTREZID,          
                     OrgDb = org.Mm.eg.db,     
                     keyType = "ENTREZID",       
                     ont = 'ALL',               
                     qvalueCutoff = 0.05,       # 0.2-1
                     pvalueCutoff = 0.05,
                     pAdjustMethod = "BH",
                     readable=TRUE)
  write.csv(as.data.frame(de_ego),paste0(i,"_GO.csv"))
}

# devtools::install_github("dxsbiocc/gground")
library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
kegg_data2$Description[1] <- "DNA replication_KEGG"
use_pathway <- group_by(GO_data, ONTOLOGY) %>%
  top_n(5, wt = -pvalue) %>% dplyr::arrange(order_by = pvalue) %>% slice(1:5) %>% ungroup() %>% 
  rbind(top_n(kegg_data2,5,-pvalue) %>% slice(1:5) %>% mutate(ONTOLOGY ='KEGG')) %>% ungroup() %>%
  mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  dplyr::arrange(ONTOLOGY, pvalue) %>%
  mutate(Description = factor(Description, levels = Description)) %>%
  tibble::rowid_to_column('index')
width <-1
xaxis_max <- max(-log10(use_pathway$pvalue)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =11.5, height =8.5)
use_pathway %>%
  ggplot(aes(-log10(pvalue), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.6, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4.5) +
  geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
            vjust =2.5, size =3, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,2),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()
# DEG_plot ####
EC_DEGlist <- list()
cellfordeg <- c("Keratinocytes","Fibroblasts","Pericyte","Endothelial","LEC","Schwann","T","Mast","Macrophages","MuSCs")
for (i in cellfordeg){
  diff_gene <- read.csv(file = paste0(i,"_DEGs.csv"),row.names = 1)
  diff_gene <- diff_gene %>% dplyr::mutate(direction=if_else(p_val_adj>0.05|abs(avg_log2FC)<1,'stable',
                                                             if_else(avg_log2FC>= 1,'up', 'down')))
  diff_gene <- diff_gene %>% dplyr::mutate(symbol=rownames(diff_gene),cluster=i)
  print(table(diff_gene$direction))
  # diff_gene <- diff_gene %>% dplyr::filter(direction!="stable")
  EC_DEGlist[[i]] <- diff_gene
}

multiVolcanoPlot = function(dat, color.arr=NULL, onlyAnnotateUp=F,
                            log2Foldchang=1, adjp=0.05, top_marker=5, 
                            max_overlaps=10, ann_x=5,width=0.9){
  library(dplyr)
  library(ggrepel)
  # set default color list
  if(is.null(color.arr)){
    len = length(unique(dat$cluster))
    color.arr=scales::hue_pal()(len)
  }
  
  dat.plot <- dat %>% mutate(
    "significance"=case_when(p_val_adj < adjp & avg_log2FC >= log2Foldchang  ~ 'Up',
                             p_val_adj < adjp & avg_log2FC <= -log2Foldchang  ~ 'Down'))
  tbl = table(dat.plot$significance)
  print( tbl )
  background.dat <- data.frame(
    dat.plot %>% group_by(cluster) %>% filter(avg_log2FC>0) %>%
      summarise("y.localup"=max(avg_log2FC)),
    dat.plot %>% group_by(cluster) %>% filter(avg_log2FC<=0) %>%
      summarise("y.localdown"=min(avg_log2FC)),
    x.local=seq(1:length(unique(dat.plot$cluster)))
  ) %>% select(-cluster.1)
  
  x.number <- background.dat %>% select(cluster, x.local)
  dat.plot <- dat.plot%>% left_join(x.number,by = "cluster")
  
  dat.marked.up <- dat.plot %>% dplyr::filter(significance=="Up") %>%
    dplyr::group_by(cluster) %>% dplyr::arrange(-avg_log2FC) %>%
    dplyr::top_n(top_marker,abs(avg_log2FC))
  dat.marked.down <- dat.plot %>% dplyr::filter(significance=="Down") %>%
    dplyr::group_by(cluster) %>% dplyr::arrange(avg_log2FC) %>%
    dplyr::top_n(top_marker,abs(avg_log2FC))
  dat.marked <- dat.marked.up %>% bind_rows(dat.marked.down)
  dat.infor <- background.dat %>%
    mutate("y.infor"=rep(0,length(cluster)))
  
  vol.plot <- ggplot()+
    geom_col(background.dat,mapping=aes(x.local, y.localup),
             fill="grey80", alpha=0.2, width=0.5, just = 0.5)+
    geom_col(background.dat,mapping=aes(x.local,y.localdown),
             fill="grey80", alpha=0.2, width=0.5, just = 0.5)+
    geom_jitter(dat.plot, mapping=aes(x.local, avg_log2FC, #x= should be number, Not string or factor
                                      color=significance),
                size=0.8, width = 0.4, alpha= 1)+
    scale_color_manual(name="significance", 
                       breaks = c('Up', 'Down'),
                       values = c("#d56e5e", "#5390b5")) + #set color for: Down None   Up
    geom_tile(dat.infor, mapping=aes(x.local, y.infor), #x axis color box
              height = log2Foldchang*1.3,
              fill = color.arr[1:length(unique(dat.plot$cluster))],
              alpha = 0.5,
              width=width) +
    labs(x=NULL,y="log2 Fold change")+
    geom_text(dat.infor, mapping=aes(x.local,y.infor,label=cluster))+
    ggrepel::geom_label_repel(data=if(onlyAnnotateUp) dat.marked.up else dat.marked, #gene symbol, of up group default
                              mapping=aes(x=x.local, y=avg_log2FC, label=symbol),
                              box.padding = unit(0.5, "lines"),   #
                              point.padding = unit(0.8, "lines"), #
                              segment.color = "black",            #
                              show.legend = FALSE,                #
                              max.overlaps = 10000)+
    # ggrepel::geom_label_repel(
    #   data = if(onlyAnnotateUp) dat.marked.up else dat.marked,
    #   mapping = aes(x = x.local, y = avg_log2FC, label = symbol),
    #   box.padding = unit(0.5, "lines"),
    #   point.padding = unit(0.8, "lines"),
    #   segment.color = "black",
    #   show.legend = FALSE,
    #   max.overlaps = 10000,
    # )+
    annotate("text", x=ann_x, y=max(background.dat$y.localup)+2,size=6,
             label=paste0("|log2FC|>=", log2Foldchang, " & padjust<", adjp))+
    theme_classic(base_size = 12)+
    theme(
      axis.title = element_text(size = 13, color = "black"),
      axis.text = element_text(size = 15, color = "black"),
      axis.line.y = element_line(color = "black", size = 0.8),
      #
      axis.line.x = element_blank(), #no x axis line
      axis.ticks.x = element_blank(), #no x axis ticks
      axis.title.x = element_blank(), #
      axis.text.x = element_blank(),
      #
      legend.spacing.x = unit(0.1,'cm'),
      legend.key.width = unit(0.5,'cm'),
      legend.key.height = unit(0.5,'cm'),
      legend.background = element_blank(),
      legend.box = "horizontal",
      legend.position = c(0.6, 0.85),legend.justification = c(1,0)
    )+
    guides(color=guide_legend(override.aes = list(size=6), title="Change",direction = "horizontal"))
  
  vol.plot
}
EC_all <- do.call(rbind, EC_DEGlist)
EC_all$cluster <- factor(EC_all$cluster,levels =c("Keratinocytes","Fibroblasts","Pericyte","Endothelial","LEC","Schwann","T","Mast","Macrophages","MuSCs"))
color.pals <- color_sample
pdf(file="volcano.pdf",width=10.5,height=7.5,onefile=FALSE)
multiVolcanoPlot(EC_all, color.pals,top_marker=0)
dev.off()

ff <- table(EC_all$cluster,EC_all$direction) %>% as.data.frame()
ff <- ff %>% dplyr::filter(Var2!="stable")
ff$Var1 <- factor(ff$Var1,
                  levels=c("Keratinocytes","Fibroblasts","Pericyte","Endothelial","LEC","Schwann","T","Mast","Macrophages","MuSCs"))
p <- ggplot(ff, aes(fill = Var2, y = Var1, x = Freq)) +
  geom_bar(position = 'stack', stat = 'identity')+
  geom_text(aes(label = Freq), 
            position = position_stack(vjust = 0.5), 
            color = "black", size = 2, fontface = "bold") +
  
  scale_fill_manual(
    values = c("up" = "#E74C3C", "down" = "#3498DB"))+
  
  labs(
    x = "Number of Differential Genes",y="",
    fill = NULL
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 13),
    axis.text.y = element_text(color = color_sample),
    legend.position = "top",
    # panel.grid.major.x = element_line(linetype = "dashed", color = "grey80"),
    panel.grid.major.y = element_blank()   
  )
ggsave(filename = "./DEGs_number.pdf",p,wi = 7.5,he = 5.5)

# 6 Keratinocytes####
dir.create("../6_Keratinocytes/")
setwd("../6_Keratinocytes/")
scRNA2 <- qread("../4_CellMarker/Cell_ann.qs")
sig_cell <- "Keratinocytes"
seurat.hub <- subset(x=scRNA2,celltype=="Keratinocytes")
qsave(seurat.hub, file = paste0(sig_cell,".qs"))
seurat.hub <- qread(paste0(sig_cell,".qs"))
seurat.hub <- FindNeighbors(seurat.hub, reduction = "harmony", dims = 1:30)
seq <- seq(0.1, 0.5, by = 0.1)
for(i in seq){
  seurat.hub <- FindClusters(object = seurat.hub, verbose = T, resolution = seq)
}
table(seurat.hub@meta.data$RNA_snn_res.0.1)
seurat.hub <- FindClusters(seurat.hub, resolution = 0.1)
seurat.hub$seurat_clusters <- seurat.hub$RNA_snn_res.0.1

seurat.hub = RunTSNE(seurat.hub,  reduction = "harmony",dims = 1:30)
plot1 = DimPlot(seurat.hub, reduction = "tsne",group.by = "seurat_clusters",cols = color_sample,label = T)
seurat.hub <- RunUMAP(seurat.hub, reduction = "harmony", dims = 1:30)
plot2 = DimPlot(seurat.hub, reduction = "umap",group.by = "seurat_clusters",cols = color_sample,label = T)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
ggsave(filename = "./tSNE_UMAP_plot.pdf",tSNE_UMAP,wi = 12,he = 5.5)
qsave(seurat.hub,"Cell_tsne_cluster_result.qs")

seurat.hub <- qread(file = "./Cell_tsne_cluster_result.qs")
# dd <- FindAllMarkers(seurat.hub,logfc.threshold = 0.25,assay = 'RNA')
# table(seurat.hub@meta.data$group)
marker <- read_delim("./marker.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE) %>% as.data.frame()
gene <- marker$gene
pdf(file = "Marker_cluster.pdf", width = 10, height = 6.5)
DotPlot(seurat.hub,features = gene,assay='RNA')+coord_flip()
dev.off()
seurat.hub = RenameIdents(seurat.hub,"0"="Basal","3"="Basal","5"="Basal","1"="Spinosum","2"="Spinosum","4"="Mitotic")
seurat.hub$celltype <- seurat.hub@active.ident
seurat.hub@meta.data$CB <- rownames(seurat.hub@meta.data)
# scRNA2@meta.data$CB <- gsub("*_","-",scRNA2@meta.data$CB)
# rownames(scRNA2@meta.data) <- gsub("*_","-",rownames(scRNA2@meta.data))
# names(scRNA2@active.ident) <- gsub("*_","-",names(scRNA2@active.ident))
# colnames(scRNA2@assays$RNA3) <- gsub("*_","-",colnames(scRNA2@assays$RNA3))
table(seurat.hub@meta.data$group)
table(seurat.hub@meta.data$celltype)
pdf(file = "Marker_cell.pdf", width = 7.5, height = 4.5)
DotPlot(seurat.hub,features = gene,assay='RNA')+coord_flip()
dev.off()
qsave(seurat.hub, file = "Cell_ann.qs")

source("~/data/public/bubble_split.R")
seurat.hub[["RNA3"]] <- as(object = seurat.hub[["RNA"]], Class = "Assay")
DefaultAssay(seurat.hub) <- "RNA3"
bubble_split(seu.obj = seurat.hub,celltype.column = "celltype",
             celltype.order = levels(Idents(seurat.hub)),
             group.column = "group",deg = marker,
             rect_color = "red",rect_size = 0.8)
ggsave("Marker_group.pdf",width = 32.5,height =8.5,units = "cm")
table(Idents(seurat.hub), seurat.hub$orig.ident)
# Basal         4653
# Spinosum      3708
# Mitotic        979

library(Seurat)
library(dplyr)
library(pheatmap)
library(cols4all)
library(ComplexHeatmap)
library(circlize)
aver_dt <- AverageExpression(seurat.hub,assays = 'RNA3',
                             features = gene,
                             group.by = 'celltype',
                             slot = 'data') 
aver_dt <- as.data.frame(aver_dt$RNA3)
#ComplexHeatmap
mycol2 <- colorRamp2(c(-2, 0, 2), c("#0da9ce", "white", "#e74a32"))

aver_dtt <- t(scale(t(aver_dt)))
# c4a_gui()
# cols <- c4a('classic10light', 13)
cols <- color_sample[1:3]
cell_anno <- data.frame(cell_anno = colnames(aver_dt),row.names = colnames(aver_dt))
names(cols) <- cell_anno$cell_anno
cell <- data.frame(colnames(aver_dtt))
colnames(cell) <- 'cell'

col_anno <- HeatmapAnnotation(df = cell,
                              show_annotation_name = F,
                              gp = gpar(col = 'white', lwd = 2),
                              col = list(cell = cols))
row_cols <- setNames(rep(cols,times = c(7,7,7)), rownames(aver_dtt))
row_anno <- rowAnnotation(foo = anno_text(rownames(aver_dtt),
                                          location = 0,
                                          just = "left",
                                          gp = gpar(fill = row_cols,
                                                    col = "black",
                                                    fontface = 'italic'),
                                          width = max_text_width(rownames(aver_dtt))*1.25))
pdf("Marker.pdf",width = 8,height = 6)
Heatmap(aver_dtt,
        name = 'expression',
        col = mycol2,
        cluster_columns = F,
        cluster_rows = F,
        column_names_side = c('top'), 
        column_names_rot = 60, 
        row_names_gp = gpar(fontsize = 12, fontface = 'italic'), 
        rect_gp = gpar(col = "white", lwd = 1.5),
        column_names_gp = gpar(fontsize = 18, fontface = "bold"),
        top_annotation = col_anno) + row_anno
dev.off()


plot1 <- DimPlot(seurat.hub, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(seurat.hub, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
pdf(file = "umapCellMarker.pdf", width = 12, height = 4.5)
print(tSNE_UMAP)
dev.off()

library(SCP)
plot3 <- CellDimPlot(seurat.hub,group.by="celltype",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = T) 
plot4 <- CellDimPlot(seurat.hub,group.by="celltype",reduction="umap",palcolor =color_sample,label = T) 
tSNE_UMAP2 <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file = "umapCellMarker2.pdf", width = 10, height = 4.5)
print(tSNE_UMAP2)
dev.off()

table(seurat.hub$sample)
prop.table(table(Idents(seurat.hub)))
table(Idents(seurat.hub), seurat.hub$sample)
Cellratio <- prop.table(table(Idents(seurat.hub), seurat.hub$sample), margin = 2)
Cellratio
Cellratio <- as.data.frame(Cellratio)
colourCount = length(unique(Cellratio$Var1))
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=14),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio$Var1))])
ggsave("Sample_cellpercent.pdf",height=7, width=10)

Cellratio2 <- prop.table(table(Idents(seurat.hub), seurat.hub$group), margin = 2)
Cellratio2
Cellratio2 <- as.data.frame(Cellratio2)
colourCount = length(unique(Cellratio2$Var1))
library(ggplot2)
ggplot(Cellratio2) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y ='Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.text.y = element_text(color="black", size=16),axis.text.x = element_text(color="black", size=14),
        axis.title.y = element_text(color="black", size=20),axis.title.x = element_text(color="black", size=20),
        legend.text = element_text(color="black", size=18),legend.title = element_text(color="black", size=20))+
  scale_fill_discrete(name = "Cell Type", type = color_sample[1:length(table(Cellratio2$Var1))])
ggsave("Group_cellpercent.pdf",height=7, width=10)


library(ggpubr)
celltype_ratio <- seurat.hub@meta.data %>%
  group_by(sample, celltype) %>%
  summarise(n=n()) %>%
  mutate(relative_freq = n/sum(n))
celltype_ratio <- celltype_ratio %>% 
  mutate(Group= if_else(sample %in% c("GSM5024746","GSM5024747"),"Control","Psoriasis"))
celltype_ratio$Group <- factor(celltype_ratio$Group,levels = c("Control","Psoriasis"))
celltype_ratio$celltype <- factor(celltype_ratio$celltype)
write.csv(celltype_ratio,"Cell_sample_Type.csv",row.names = T,quote = F)
table(Idents(seurat.hub), seurat.hub$orig.ident)


library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
# remotes::install_github("Japrin/sscVis")
# devtools::install_github("Japrin/STARTRAC")

in.dat <- seurat.hub@meta.data
R_oe <- calTissueDist(in.dat,
                      byPatient = F,
                      colname.cluster = "celltype",
                      colname.patient = "stim",
                      colname.tissue = "group",
                      method = "chisq", 
                      min.rowSum = 0) 
R_oe
col_fun <-colorRamp2(c(min(R_oe,na.rm  =  TRUE),1,max(R_oe,na.rm  =TRUE)), 
                     c("#f6f8e6",  "#f9a33e",  "red"))
# col_fun = colorRamp2(c(0,2),c("#f6f8e6","#e65100"))
# R_oe <- R_oe[,c(3,1,2)]
p1 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = T, 
              cluster_rows = T, 
              cluster_columns = F,
              row_names_side = 'right', 
              show_column_names = T,
              show_row_names = T,
              col = col_fun,
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "Ro/e",
                at =  seq(0,max(R_oe),by=0.5),
                labels =  seq(0, max(R_oe),by=0.5)
                # legend_gp = gpar(fill = col_fun(at))
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.2f", R_oe[i, j]), x, y, gp = gpar(fontsize = 8))
              }
)

p2 <- Heatmap(as.matrix(R_oe),
              show_heatmap_legend = TRUE,
              cluster_rows = T,
              cluster_columns = F,
              row_names_side = 'right',
              # column_names_side = "top", 
              show_column_names = TRUE,
              show_row_names = TRUE,#row_split = 3,
              col = col_fun,
              row_names_gp = gpar(fontsize = 12),
              column_names_gp = gpar(fontsize = 12),
              heatmap_legend_param = list(title = "Ro/e",
                                          at = c(0, max(R_oe)),
                                          labels = c("0", "Max.")  
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {value <- R_oe[i, j]
              symbol <- if(value == 0) {"−"}
              else if(value > 0 & value < 0.2) {"+/−"} 
              else if(value >= 0.2 & value <= 0.8) {"+"} 
              else if(value > 0.8 & value <= 1) {"++"} 
              else if(value > 1) {"+++"}
              grid.text(symbol, x, y, 
                        gp = gpar(fontsize = 10,col = "black"))})
pdf("STARTRAC_Roe.pdf",width = 10,height = 6)
p1+p2
dev.off()
# 7 irGSEA####
dir.create("../7_Score")
setwd("../7_Score")
# devtools::install_github("chuiqin/irGSEA", force =T)
scRNA2 <- qread("../6_Keratinocytes/Cell_ann.qs")
Idents(scRNA2) <- 'celltype'
table(Idents(scRNA2))

sel.clust="celltype"
# library(readxl)
# genesets <- msigdbr(species = "Homo sapiens", category = "C2") %>%
#   dplyr::select(gs_name, gene_symbol)
# length(table(genesets$gs_name))
data_list <- list()
# a <- c("Inositol_phosphate_metabolism","Nitrogen_metabolism","Alanine_aspartate_and_glutamate_metabolism","Arginine_biosynthesis")
# for(i in a){
#   data_list[[gsub("KEGG_","",i)]] <- genesets[genesets$gs_name==i,]$gene_symbol
# }
# c("Inositol_phosphate_metabolism","Nitrogen_metabolism","Alanine_aspartate_and_glutamate_metabolism","Arginine_biosynthesis")
b <- c("mmu00562")
library(KEGGREST, lib.loc = "/opt/R/4.2.2/lib/R/library")
for (i in b){
  gs<-keggGet(i)
  genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
  genelist <- genes[1:length(genes)%%3 ==2] 
  data_list[[i]] <- genelist
}
names(data_list) <- b
# file_path <- "./data_gene.xlsx"
# sheet_names <- excel_sheets(file_path)
# data_list <- lapply(sheet_names, function(sheet) {
#   data <- read_excel(file_path, sheet = sheet,col_names = T)
# })
# score <- data_list[[1]] %>% as.data.frame()
# data_list <- list()
# for(i in colnames(score)[-3]){
#   gene <- na.omit(score[,i])
#   last_gene <- homologene(gene, inTax = 9606, outTax = 10090)
#   data_list[[i]] <- last_gene$`10090`
# }
# score <- read_excel("./SRGs.xlsx")
# data_list <- list()
# data_list[["SRGs"]] <- score$Symbol
library(irGSEA)
h <- 515
for (i in names(data_list)){
  GMRGs <- data.frame(Symbol=data_list[[i]])
  GMRGs$term <- i
  geneSets <- lapply(unique(GMRGs$term), function(x){print(x);GMRGs$Symbol[GMRGs$term == x]})
  names(geneSets) <- unique(GMRGs$term)
  Neurons2 <- irGSEA.score(object = scRNA2,assay = "RNA3",
                           slot = "data", seeds = 12+h,ncores = 15,
                           min.cells = 3,min.feature = 0,
                           custom = T, geneset = geneSets,msigdb = F,
                           #species = "Homo sapiens",category = "H",
                           subcategory = NULL, geneid = "symbol",
                           # maxGSSize = 1500,aucell.MaxRank = 1500,ucell.MaxRank = 1500,
                           method = c("AUCell", "UCell","singscore","ssgsea"),
                           kcdf = 'Gaussian')
  Neurons2 <- AddModuleScore(Neurons2,features = geneSets,ctrl = 100,assay = "RNA3",name = "Add")
  AUCell <- t(as.matrix(GetAssayData(object = Neurons2[["AUCell"]], slot = "data"))) %>% as.data.frame()
  colnames(AUCell) <- "AUCell"
  Neurons2@meta.data$AUCell <- AUCell$AUCell
  UCell <- t(as.matrix(GetAssayData(object = Neurons2[["UCell"]], slot = "data"))) %>% as.data.frame()
  colnames(UCell) <- "UCell"
  Neurons2@meta.data$UCell <- UCell$UCell
  singscore <- t(as.matrix(GetAssayData(object = Neurons2[["singscore"]], slot = "data"))) %>% as.data.frame()
  colnames(singscore) <- "singscore"
  Neurons2@meta.data$singscore <- singscore$singscore
  ssgsea <- t(as.matrix(GetAssayData(object = Neurons2[["ssgsea"]], slot = "data"))) %>% as.data.frame()
  colnames(ssgsea) <- "ssgsea"
  Neurons2@meta.data$ssgsea <- ssgsea$ssgsea
  Add <- Neurons2$Add1 %>% as.data.frame()
  colnames(Add) <- "Add"
  colnames(Neurons2@meta.data)[18] <- "Add"
  Neurons2@meta.data$AUCell <- scale(Neurons2@meta.data$AUCell)[,1]
  Neurons2@meta.data$UCell <- scale(Neurons2@meta.data$UCell)[,1]
  Neurons2@meta.data$singscore <- scale(Neurons2@meta.data$singscore)[,1]
  Neurons2@meta.data$Add <- scale(Neurons2@meta.data$Add)[,1]
  Neurons2@meta.data$ssgsea <- scale(Neurons2@meta.data$ssgsea)[,1]
  Neurons2@meta.data$Scoring <- rowSums(Neurons2@meta.data[,18:22])/5
  # colnames(scRNA2@meta.data)[17:21] <- c("Add","AUCell","UCell","singscore","ssgsea")
  write.csv(Neurons2@meta.data,file = paste0(i,"_metadata.csv"),quote = F,row.names = T)
  df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
  irGSEA_score_m <- df[,c(16,18:23)]
  irGSEA_score_m <- aggregate(.~celltype,irGSEA_score_m,mean)
  irGSEA_score_m[,2:7] <- scale(irGSEA_score_m[,2:7])
  rownames(irGSEA_score_m) <- irGSEA_score_m$celltype
  write.csv(irGSEA_score_m,file = paste0(i,"_score.csv"),quote = F,row.names = T)
  library(ComplexHeatmap)
  p <- Heatmap(irGSEA_score_m[,2:7],name = " ",
               show_column_names = T,cluster_columns = F,show_row_dend = T,cluster_rows = T,
               rect_gp = gpar(col = "white", lwd = 1),column_names_rot = 45,
               col = c('#5749a0', '#0f7ab0', '#00bbb1',
                       '#bef0b0', '#fdf4af', '#f9b64b',
                       '#ec840e', '#ca443d', '#a51a49'),
               # column_km = 2,
               # row_km = 2,
               row_names_gp = gpar(fontsize = 12),column_names_gp = gpar(fontsize = 12))
  pdf(file=paste0(i,'_Heatmap.pdf'),height = 7,width = 7)
  print(p)
  dev.off()
  qsave(Neurons2,file=paste0(i,"_irGSEA_result.qs"))
  
  exprs <- df[,c(7,16,18:23)]
  mycol2 <- c("#82ABA3","#EC8F3F")
  library(ggplot2)
  deg_list <- list()
  for (hh in colnames(irGSEA_score_m)[-1]){
    data <- exprs %>% dplyr::select("celltype","group",hh)
    colnames(data) <- c("celltype","Group","Count")
    pp <- ggplot(data, aes(x = celltype, y = Count, color = Group)) +
      geom_violin(scale = "width",adjust =1,trim = TRUE,mapping = aes(fill = Group),color = 'black',
                  linewidth = 0.5) +
      geom_jitter(shape=16,size = 0.5,pch = 20,show.legend = FALSE,
                  position = position_jitterdodge(jitter.height=0.01,jitter.width = 0.2,dodge.width = 0.9))+
      # geom_point(position = 'jitter', aes(color = Group),size = 1, alpha = 0.8)+
      ylab("Expression Level") +
      scale_y_continuous(name = "Expression Level")  +
      scale_fill_manual(values = ggplot2::alpha(mycol2, 0.8))+
      scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))+
      stat_compare_means(label = "p.signif", method = "t.test",color='black',size=5,aes(group = Group))+theme_bw() +
      ggtitle(hh)+
      theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
            legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 15),
            axis.text.x = element_text(color="black",size=15,angle = 45,hjust = 1),
            axis.text.y = element_text(color="black",size=15),
            axis.title.x = element_text(face="bold", color="black",size=15),
            axis.title.y = element_text(face="bold", color="black",size=15),
            panel.border = element_blank(),panel.background = element_blank(),
            panel.grid.major =element_blank(),panel.grid.minor = element_blank(),
            plot.title = element_text(color="black", size=18, face="bold",hjust=0.5))
    deg_list[[hh]] <- pp
  }
  deg_plot <- CombinePlots(plots = deg_list,nrow=3)
  ggsave(paste0(i,"_group_point.pdf"), plot = deg_plot, width = 22.5, height =19.5)
  
  df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
  df1 <- df %>% dplyr::select(16,18:25)
  class_avg <- df1 %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(
      umap_1 = median(umap_1),
      umap_2 = median(umap_2))
  score_umap <- list()
  for (hh in colnames(irGSEA_score_m)[-1]){
    result <- df1 %>% dplyr::select(1,8,9,hh)
    colnames(result)[4] <- "AUC"
    p <- ggplot(result, aes(umap_1, umap_2))+
      geom_point(aes(colour= AUC),size=1.5) +
      viridis::scale_color_viridis(option="A") +
      ggrepel::geom_label_repel(aes(label = celltype),
                                data = class_avg,
                                size = 4,
                                label.size = 0,
                                segment.color = NA)+
      theme(legend.position = "none") +
      theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
            axis.text.x = element_text(size = 142,color="black"),axis.text.y = element_text(size = 14,color="black"),
            axis.title.x = element_text(size = 18,color="black"),axis.title.y = element_text(size = 18,color="black"),
            legend.key.size = unit(14, "pt"), 
            legend.position = "right",legend.title = element_blank())+
      theme_bw()+labs(title = hh)
    score_umap[[hh]] <- p
  }
  score_plot2 <- CombinePlots(plots = score_umap,nrow=2)
  ggsave(paste0(i,"_umap.pdf"), plot = score_plot2, width = 16, height =10)
  
  df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
  irGSEA_score_m <- df[,c(16,18:23)]
  # library(cols4all)
  library(gghalves, lib.loc = "/opt/R/4.2.2/lib/R/library")
  library(ggplot2)
  yunyu <- list()
  for (hh in colnames(irGSEA_score_m)[-1]){
    data <- irGSEA_score_m %>% dplyr::select("celltype",hh)
    colnames(data) <- c("celltype","Count")
    data <- data %>% filter(Count!=0)
    pp <- ggplot(data = data, aes(x = celltype, y = Count,
                                  fill = celltype, color = celltype)) +
      geom_half_violin(side = 'R', alpha = 0.6, 
                       position = position_nudge(x = 0.1, y = 0)) +
      geom_half_boxplot(alpha = 0.6,show.legend = F) +
      geom_half_point(alpha = 0.6, side = 'L',show.legend = F,
                      position = position_nudge(x = -0.15, y = 0)) +
      theme_classic() +
      scale_fill_manual(values = color_sample) +
      scale_color_manual(values = color_sample) +
      coord_flip()+labs(title = hh)+
      theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
            legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 16),
            plot.title = element_text(face = "bold", size = 12),
            axis.text.x = element_text(color="black",size=15),
            axis.text.y = element_text(color="black",size=15),
            axis.title.x = element_blank(),
            axis.title.y = element_blank())
    yunyu[[hh]] <- pp
  }
  score_plot <- CombinePlots(plots = yunyu,nrow=2,legend='none')
  ggsave(paste0(i,"_score_box.pdf"), plot = score_plot, width = 14, height =9)
  h <- h+12
}

df <- data.frame(Neurons2@meta.data, Neurons2@reductions$umap@cell.embeddings,Neurons2@reductions$tsne@cell.embeddings)
irGSEA_score_m <- df[,c(7,16,18:23)]
irGSEA_score_m$celltype_group <- paste0(irGSEA_score_m$celltype,"_",irGSEA_score_m$group)
irGSEA_score_m <- aggregate(.~celltype_group,irGSEA_score_m[,-c(1:2)],mean)
rownames(irGSEA_score_m) <- irGSEA_score_m$celltype
write.csv(result,file = "./scRNA_score.csv",quote = F,row.names = T)

# 8 express####
dir.create("../8_express")
setwd("../8_express")
library(cowplot)
library(ggpubr)
seurat.obj <- qread("../4_CellMarker/Cell_ann.qs")
# Idents(seurat.obj) <- seurat.obj$celltype
table(seurat.obj$celltype)
seurat.hub <- qread("../6_Keratinocytes/Cell_ann.qs")
# Idents(seurat.hub) <- seurat.hub$celltype
table(seurat.hub$celltype)
seurat.obj$celltype <- as.character(Idents(seurat.obj))
seurat.hub$celltype <- as.character(Idents(seurat.hub))
seurat.obj$celltype <- ifelse(seurat.obj$celltype=="Keratinocytes",
                              seurat.hub$celltype[match(colnames(seurat.obj),colnames(seurat.hub))],
                              seurat.obj$celltype)
table(seurat.obj$celltype)
scRNA2 <- seurat.obj
rm(seurat.obj)
plot1 <- DimPlot(scRNA2, reduction = "tsne",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
plot2 <- DimPlot(scRNA2, reduction = "umap",group.by = "celltype",label=T,label.size = 5,cols = color_sample)
tSNE_UMAP <- CombinePlots(plots = list(plot1,plot2),nrow=1)
pdf(file = "umapCellMarker.pdf", width = 16, height = 7)
print(tSNE_UMAP)
dev.off()
library(SCP)
plot3 <- CellDimPlot(scRNA2,group.by="celltype",reduction="tsne",theme_use="theme_blank",
                     palcolor =color_sample,label = T) 
plot4 <- CellDimPlot(scRNA2,group.by="celltype",reduction="umap",palcolor =color_sample,label = T) 
tSNE_UMAP2 <- CombinePlots(plots = list(plot3,plot4),nrow=1)
pdf(file = "umapCellMarker2.pdf", width = 16, height = 7)
print(tSNE_UMAP2)
dev.off()
Idents(scRNA2) <- scRNA2$celltype
qsave(scRNA2,"Cell_ann_result_All.qs")

gs <-c("Clec7a", "Gjb2", "Crabp2", "Gjb6", "Ifi44")
scRNA2@meta.data$group <- factor(scRNA2@meta.data$group,levels = c("Control","Psoriasis"))
table(scRNA2@meta.data$group)
DefaultAssay(scRNA2) <- "RNA3"
dir.create("tsne")
dir.create("umap")
dir.create("gene")
for (i in gs[-1]){
  p <- FeaturePlot(object = scRNA2, features =i,label=T,reduction = "tsne",cols=c("lightgrey","red"))
  pdf(file = paste0("tsne/",i,"_05distribution.pdf"), width = 6, height = 6)
  print(p)
  dev.off()
}

for (i in gs[-1]){
  p <- FeaturePlot(object = scRNA2, features =i,label=T,reduction = "umap",cols=c("lightgrey","red"))
  pdf(file = paste0("umap/",i,"_05distribution.pdf"), width = 6, height = 6)
  print(p)
  dev.off()
}
exprs <- data.frame(FetchData(object = scRNA2, vars = gs[-1]))
exprs$Barcod<-rownames(exprs)
ident<-data.frame()
ident<-data.frame(Barcod=names(scRNA2$orig.ident),celltype=scRNA2$celltype,Group=scRNA2$group)
c<-merge(exprs,ident,by='Barcod') %>% dplyr::select(-1)
library(reshape)
c2 <- melt(c)
Case <- "Psoriasis"
colnames(c2) <- c("celltype","Group","Gene","Expressions")
c2$Gene <- factor(c2$Gene, levels = unique(c2$Gene))
c2$Group <- factor(c2$Group, levels = c("Control",Case))
c2$celltype <- factor(c2$c, levels = unique(c2$celltype))
library(cols4all)
# c4a_gui()
mycol2 <- c("#82ABA3","#EC8F3F")
library(gghalves, lib.loc = "/opt/R/4.2.2/lib/R/library")
mytheme <- theme_bw() +
  theme(panel.grid = element_blank(), 
        axis.text.y = element_text(size = 16,color = 'black'), 
        axis.text.x = element_text(size = 16, angle = 60,hjust = 1,color = 'black'), 
        axis.title.y = element_text(size = 14,colour = 'black'), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.text.y = element_text(size = 16, angle = 0), 
        legend.title = element_text(size = 18,color = 'black'), 
        legend.text = element_text(size = 16),color = 'black') 
p <- ggplot() + geom_half_violin(data = c2[c2$Group == 'Control',],
                                 aes(x = celltype, y = Expressions, fill = Group),
                                 color = 'black',
                                 linewidth = 0.4, 
                                 draw_quantiles = c(0.5), 
                                 scale = 'width') + 
  facet_grid(rows = vars(Gene), scales = 'free_y') +
  geom_half_violin(data = c2[c2$Group == Case,],
                   aes(x = celltype, y = Expressions, fill = Group),
                   color = 'black',
                   linewidth = 0.4, 
                   draw_quantiles = c(0.5), 
                   scale = 'width',side = 'r') + 
  facet_grid(rows = vars(Gene), scales = 'free_y') 
p2 <- p + mytheme +
  scale_fill_manual(values =ggplot2::alpha(mycol2, 0.8)) +
  scale_y_continuous(breaks = seq(0, 5, by = 1)) + 
  labs(y = 'Log Normalized Expression') +
  geom_half_point(data = c2[c2$Group == 'Control',],
                  aes(x = celltype, y = Expressions, color = Group),
                  range_scale = 0.75,
                  size = 0.1,
                  show.legend = F,
                  side = "l")+
  geom_half_point(data = c2[c2$Group == Case,],
                  aes(x = celltype, y = Expressions, color = Group),
                  range_scale = 0.75,
                  size = 0.1,
                  show.legend = F,
                  side = "r")+scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))
pdf(file = "gene/all_gene.pdf", width = 10, height = 12.5)
print(p2)
dev.off()
# colnames(c)[9] <- "HLA-DMA"
library(ggplot2)
for (i in gs[-1]){
  data <- c %>% dplyr::select("celltype","Group",i)
  colnames(data) <- c("celltype","Group","Count")
  # data <- data %>% filter(Count!=0)
  pp <- ggplot(data, aes(x = celltype, y = Count, color = Group)) +
    geom_violin(scale = "width",adjust =1,trim = TRUE,mapping = aes(fill = Group),color = 'black',
                linewidth = 0.5) +
    geom_jitter(shape=16,size = 0.5,pch = 20,show.legend = FALSE,
                position = position_jitterdodge(jitter.height=0.01,jitter.width = 0.2,dodge.width = 0.9))+
    # geom_point(position = 'jitter', aes(color = Group),size = 1, alpha = 0.8)+
    ylab("Expression Level") +
    scale_y_continuous(name = "Expression Level")  +
    scale_fill_manual(values = ggplot2::alpha(mycol2, 0.8))+
    scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))+
    stat_compare_means(label = "p.signif", method = "wilcox.test",color='black',size=5,aes(group = Group))+theme_bw() +
    ggtitle(i)+
    theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
          legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 15),
          axis.text.x = element_text(color="black",size=15,angle = 45,hjust = 1),
          axis.text.y = element_text(color="black",size=15),
          axis.title.x = element_text(face="bold", color="black",size=15),
          axis.title.y = element_text(face="bold", color="black",size=15),
          panel.border = element_blank(),panel.background = element_blank(),
          panel.grid.major =element_blank(),panel.grid.minor = element_blank(),
          plot.title = element_text(color="black", size=18, face="bold",hjust=0.5))
  pdf(file = paste0("gene/",i,"_05group_point2.pdf"), width = 10.5, height = 5.5)
  print(pp)
  dev.off()
}
scRNA2$celltype_group <- paste0(scRNA2$celltype,"_",scRNA2$group)
Idents(scRNA2) <- "celltype_group"
df <- AverageExpression(scRNA2, verbose=F)
test <- t(as.data.frame(df$RNA3)[gs,]) %>% as.data.frame() %>% rownames_to_column(var = "celltype") %>% arrange(celltype)
write.csv(test,file = "./gene/gene_express.csv",row.names = F,quote = F)


library(cols4all)
library(gghalves, lib.loc = "/opt/R/4.2.2/lib/R/library")
library(ggplot2)
for (i in gs[-1]){
  data <- c %>% dplyr::select("celltype","Group",i)
  colnames(data) <- c("celltype","Group","Count")
  data <- data %>% filter(Count!=0)
  data <- data %>% filter(!celltype %in% names(table(data$celltype)[table(data$celltype)==1]))
  pp <- ggplot(data = data, aes(x = celltype, y = Count,
                                fill = celltype, color = celltype)) +
    geom_half_violin(side = 'R', alpha = 0.6, 
                     position = position_nudge(x = 0.1, y = 0)) +
    geom_half_boxplot(alpha = 0.6,show.legend = F) +
    geom_half_point(alpha = 0.6, side = 'L',show.legend = F,
                    position = position_nudge(x = -0.15, y = 0)) +
    theme_classic() +
    scale_fill_manual(values = color_sample) +
    scale_color_manual(values = color_sample) +
    coord_flip()+
    theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
          legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 16),
          axis.text.x = element_text(color="black",size=15),
          axis.text.y = element_text(color="black",size=15),
          axis.title.x = element_blank(),
          axis.title.y = element_blank())
  pdf(file = paste0("gene/",i,"_yunyu_point.pdf"), width = 8, height = 5.5)
  print(pp)
  dev.off()
}


for (i in gs){
  data <- c %>% dplyr::select("celltype","Group",i)
  colnames(data) <- c("celltype","Group","Count")
  data <- data %>% filter(Count!=0)
  pp <- ggplot(data, aes(x = celltype, y = Count, color = Group)) +
    geom_violin(scale = "width",adjust =1,trim = TRUE,mapping = aes(fill = Group),color = 'black',
                linewidth = 0.5) +
    geom_jitter(shape=16,size = 0.5,pch = 20,show.legend = FALSE,
                position = position_jitterdodge(jitter.height=0.01,jitter.width = 0.2,dodge.width = 0.9))+
    # geom_point(position = 'jitter', aes(color = Group),size = 1, alpha = 0.8)+
    ylab("Expression Level") +
    scale_y_continuous(name = "Expression Level")  +
    scale_fill_manual(values = ggplot2::alpha(mycol2, 0.8))+
    scale_color_manual(values = ggplot2::alpha(mycol2, 0.6))+
    stat_compare_means(label = "p.signif", method = "wilcox.test",color='black',size=5,aes(group = Group))+theme_bw() +
    ggtitle(i)+
    theme(legend.background = element_rect(colour = NA),axis.line = element_line(color = "black"),
          legend.title = element_blank(),legend.text = element_text(face="plain", color="black",size = 15),
          axis.text.x = element_text(color="black",size=15,angle = 45,hjust = 1),
          axis.text.y = element_text(color="black",size=15),
          axis.title.x = element_text(face="bold", color="black",size=15),
          axis.title.y = element_text(face="bold", color="black",size=15),
          panel.border = element_blank(),panel.background = element_blank(),
          panel.grid.major =element_blank(),panel.grid.minor = element_blank(),
          plot.title = element_text(color="black", size=18, face="bold",hjust=0.5))
  pdf(file = paste0("gene/",i,"_False0_group_point.pdf"), width = 9.5, height = 5.5)
  print(pp)
  dev.off()
}



# 9.1 Spatial ####
rm(list = ls())
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(stringr)
library(scales)
library(jpeg)
library(R.utils)
library(qs)
dir.create('../15_ST')
# library(lumiHumanIDMapping)
library(GEOquery)
gse_data <- getGEO(GEO = 'GSE253975', destdir = '../../rawdata/', getGPL = F)
# exp_data <- exprs(gse_data[[1]])
# GPL_data <- fData(gse_data[[1]])
Clinical_data <- pData(gse_data[[1]])
group_data <- Clinical_data[, c(1,2,46)]
colnames(group_data)[2:3] <- c('ID', 'group')
write.csv(group_data, './group_data.csv')

fs <- list.files('00_Data/GSE250521_RAW/')
fs
library(stringr)
samples2 <- unique(str_split(fs, '_', simplify = T)[,1])
samples2

samples2 <- samples2[samples2 %in% group_data$ID]


lapply(1:length(samples2), function(i){
  dir.create(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), recursive = T)
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('feature', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), 'features.tsv.gz')) 
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('matrix', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), 'matrix.mtx.gz'))
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('barcodes', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/filtered_feature_bc_matrix'), 'barcodes.tsv.gz'))
  dir.create(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), recursive = T)
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('tissue_hires_image.png.gz', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'tissue_hires_image.png.gz'))
  # file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('tissue_lowres_image.png.gz', fs)]),
  #           to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'tissue_lowres_image.png.gz'))
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('scalefactors_json.json.gz', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'scalefactors_json.json.gz'))
  file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('tissue_positions_list.csv.gz', fs)]),
            to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'tissue_positions_list.csv.gz'))
  # file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('aligned_fiducials.jpg.gz', fs)]),
  #           to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'aligned_fiducials.jpg.gz'))
  # file.copy(from = paste0('00_Data/GSE250521_RAW/', fs[grepl(samples2[i], fs) & grepl('detected_tissue_image.jpg.gz', fs)]),
  #           to = file.path(paste0('00_Data/GSE250521/', samples2[i], '/spatial'), 'detected_tissue_image.jpg.gz'))
})


wd <- "00_Data/GSE250521/"
project_name <- list.files(wd)
raw_data_dir <- paste0(wd, project_name)
names(raw_data_dir) <- project_name

lapply(project_name, function(sample_id) {
  spatial_dir <- paste0(raw_data_dir[sample_id], '/spatial')
  gz_files <- list.files(spatial_dir, pattern = "\\.gz$", full.names = TRUE, recursive = FALSE)
  lapply(gz_files, function(gz_file) {
    dest_file <- gsub("\\.gz$", "", gz_file)
    if (file.exists(gz_file)) {
      R.utils::gunzip(gz_file, destname = dest_file, remove = TRUE, overwrite = TRUE)
    }
  })
})


# 9.2 read data ####
rm(list = ls())
files <- list.files(path = "./",pattern = "filter.*h5$",recursive = TRUE)
library(arrow)
df <- read_parquet('./tissue_positions.parquet')
write.csv(df, './tissue_positions_list.csv', row.names = FALSE, col.names = F,quote = F)

scRNAlist <- list()
for (file in files) {
  sample <- unlist(strsplit(file, "[/]"))[1]
  data <- Read10X_h5(paste0("../rawdata/GSE225475_RAW/",file))
  seurat_obj <- CreateSeuratObject(counts = data, project = sample, min.cells = 3, min.features = 200)
  scRNAlist[[sample]] <- seurat_obj
}

spatial_objects <- lapply(files, function(file){
  sample <- unlist(strsplit(file, "[/]"))[1]
  spe = Read10X_h5(paste0("./",file))  
  image <- Read10X_Image(image.dir = paste0("./"),
                         filter.matrix = TRUE, image.name = 'tissue_hires_image.png')   
  
  spe <- CreateSeuratObject(counts = spe, assay = "Spatial",
                            min.cells = 3)   
  image <- image[Cells(x = spe)]  
  
  DefaultAssay(object = image) <- "Spatial"   
  spe[[sample]] <- image   
  spe@images[[sample]]@scale.factors$lowres <- spe@images[[sample]]@scale.factors$hires
  # spe@images[[sample]]@key <- paste0(sample_id, "_")
  
  # for (i in colnames((spe@images$sample_id@coordinates))) {
  #   spe@images$sample_id@coordinates[[i]] <- as.integer(spe@images$sample_id@coordinates[[i]])
  # }
  SpatialFeaturePlot(spe, features = "nFeature_Spatial")   
  return(spe)
})
spatial_objects <- spe
qsave(spatial_objects, file = './merged_spe.qs')

# 9.3 QC Normalize ####
rm(list = ls())
merged_spe <- qread('./merged_spe.qs')
merged_spe[["percent.mt"]] <- PercentageFeatureSet(merged_spe, pattern = "^mt-")
# merged_spe[["percent.ribo"]] <- PercentageFeatureSet(merged_spe, pattern = "^RPS|^RPL")
merged_spe[["percent.hb"]] <- PercentageFeatureSet(merged_spe, pattern = "^Hb[^(P)]")
# QC

scRNAlist_before <- list()
plotvln_before <- merged_spe@meta.data
table(plotvln_before$orig.ident)
colnames(plotvln_before)[1] <- "sample"
o <- 0
for (i in c("nCount_Spatial","nFeature_Spatial","percent.mt","percent.hb")){
  o <- o+1
  plotvln <- plotvln_before[,c("sample",i)]
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample[o])+
    scale_color_manual(values = color_sample[o])+
    mytheme+theme(axis.text.x.bottom = element_blank())
  scRNAlist_before[[i]] <- p
}

violin_before <- CombinePlots(plots = scRNAlist_before,nrow=1,legend='none')
merged_spe
#15172 features across 112284 samples within 1 assay 

merged_spe1 <- subset(merged_spe, subset = nFeature_Spatial < 2000 &nCount_Spatial < 3000 & percent.mt < 10 & percent.hb < 1)
merged_spe1
# 15172 features across 109089 samples within 1 assay

scRNAlist_after <- list()
plotvln_after <- merged_spe1@meta.data
colnames(plotvln_after)[1] <- "sample"
table(plotvln_after$sample)
# names(color_sample) <- unique(plotvln_after$sample)
o <- 0
for (i in c("nCount_Spatial","nFeature_Spatial","percent.mt","percent.hb")){
  o <- o+1
  plotvln <- plotvln_after[,c("sample",i)]
  colnames(plotvln)[2] <- "feature"
  p <- ggplot(plotvln,aes(sample,feature))+
    ggdist::stat_halfeye(mapping = aes(fill=sample),width = .6, .width = 0, justification = -.4, point_colour = NA,alpha=0.9) + 
    geom_jitter(mapping = aes(color=sample),width = .15, alpha = .9,size=0.05)+
    geom_boxplot(width = .15, outlier.shape = NA,fill=NA,size=0.5)+
    labs(title = i)+
    scale_y_continuous(expand = c(0.02,0))+
    scale_x_discrete(expand = c(0,0.3))+
    scale_fill_manual(values = color_sample[o])+
    scale_color_manual(values = color_sample[o])+
    mytheme+theme(axis.text.x.bottom = element_blank())
  scRNAlist_after[[i]] <- p
}
violin_after <- CombinePlots(plots = scRNAlist_after,nrow=1,legend='none')
violin_merge <- violin_before/violin_after
ggsave("violin_merge.pdf", plot = violin_merge, width = 12.5, height =8.5)

# merged_spe1 <- SCTransform(merged_spe1, assay = "Spatial", verbose = T)
merged_spe1 <-  merged_spe1 %>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData()
pdf(file = "Top10_Variable_Genes.pdf", width=10,height=8)
top10 <- head(x=VariableFeatures(object = merged_spe1),10)
plot1 <- VariableFeaturePlot(object = merged_spe1)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
dev.off()


merged_spe1 <- RunPCA(merged_spe1, verbose = FALSE)
pdf(file="Elbowplot.pdf",width=10,height=8)
ElbowPlot(merged_spe1, ndims=50)
dev.off()
library(harmony)
merged_spe1 <- RunHarmony(merged_spe1, 
                          group.by.vars = "sample", 
                          plot_convergence = TRUE)
merged_spe1 <- FindNeighbors(merged_spe1, dims = 1:30)
merged_spe1 <- FindClusters(merged_spe1, verbose = FALSE, resolution = 0.1)
merged_spe1 <- RunUMAP(merged_spe1,  dims = 1:30)


plot3 <- CellDimPlot(merged_spe1,group.by="seurat_clusters",reduction="umap",theme_use="theme_blank",
                     palcolor =color_sample,label = F) 
ggsave(filename = "DimPlot_umap.pdf", width = 9, height = 6, plot = plot3)


p2 <- SpatialDimPlot(merged_spe1, label = TRUE,
                     label.size = 2,
                     pt.size.factor = 2,
                     image.alpha = 0.6)
ggsave(filename = "SpatialDimPlot.pdf", width = 11, height = 11, plot = p2)
dev.off()
# qsave(p2, file = './SpatialDimPlot.qs')
qsave(merged_spe1, file = './merged_spe1_after_Normalize.qs')


# 9.4 sc > st ####
rm(list = ls())
library(qs)
library(Seurat)
seurat.obj <- qread("../GSE188954/8_express/Cell_ann_result_All.qs")
table(seurat.obj$celltype)
Neurons <- qread("../GSE188954/Cor/mmu00562_irGSEA_result.qs")
Neurons$Scoregroup <- if_else(Neurons$Scoring>median(Neurons$Scoring),"high","low")
table(Idents(Neurons), Neurons$Scoregroup)
Neurons$celltype <- paste0(Neurons$celltype,"_",Neurons$Scoregroup)
Idents(Neurons) <- Neurons$celltype
seurat.hub <- Neurons
seurat.obj$celltype <- as.character(Idents(seurat.obj))
seurat.hub$celltype <- as.character(Idents(seurat.hub))
seurat.obj$celltype <- ifelse(seurat.obj$celltype=="Basal",
                              seurat.hub$celltype[match(colnames(seurat.obj),colnames(seurat.hub))],
                              seurat.obj$celltype)
table(seurat.obj$celltype)
seurat.obj$celltype <- factor(seurat.obj$celltype,levels = c("Basal_high","Basal_low","Endothelial",
                                                             "Fibroblasts","LEC","Macrophages","Mast","Mitotic",   
                                                             "MuSCs","Pericyte","Schwann","Spinosum","T"))
Idents(seurat.obj) <- seurat.obj$celltype
table(Idents(seurat.obj))

qsave(seurat.obj,file = "Cell_ann_all.qs")
merged_spe1 <- qread('./merged_spe1_after_Normalize.qs')

anchors <- FindTransferAnchors(
  reference = seurat.obj,
  query = merged_spe1,
  normalization.method = "LogNormalize",   
  reference.assay = "RNA",   
  query.assay = "Spatial",   
  dims = 1:30,
  reduction = "cca"   # cca
)

predictions <- TransferData(anchorset = anchors, refdata = seurat.obj$celltype,
                            weight.reduction = 'cca', dims = 1:30)

spatial_data <- AddMetaData(merged_spe1, metadata = predictions)
qsave(spatial_data, file = './After_anchors_spatial_data.qs')



# 9.5 plot ####
rm(list = ls())
spatial_data <- qread('./After_anchors_spatial_data.qs')
seurat.obj <- qread("./Cell_ann_all.qs")
names(color_sample) <- levels(Idents(seurat.obj))
library(patchwork)
p <- SpatialDimPlot(spatial_data,
                    group.by = "predicted.id",
                    pt.size.factor = 2.1,
                    label = F,cols = color_sample,
                    label.size = 1) 

pdf("All_CellTypes_Combined.pdf", width = 10, height = 11)
print(p)
dev.off()

for (gene in gs[-1]){
  pdf(paste0('Plot1/', gene, '.pdf'), height = 11, width = 10)
  p <- SpatialFeaturePlot(spatial_data, features = gene, pt.size.factor = 2) &
    scale_fill_gradientn(
      colors = c("grey","#FF4500"),
      na.value = "grey90"
    )
  print(p)
  dev.off()
}

# 9.6 score####
# https://www.jianshu.com/p/c51c7d46e812
library(qs)
spatial_data <- qread(file.path("./After_anchors_spatial_data.qs"), nthreads = 50)
b <- c("mmu00562")
library(KEGGREST)
gs<-keggGet(b)
genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
genelist <- genes[1:length(genes)%%3 ==2] 

geneSets <- list("gene" = genelist)
spatial_data <- AddModuleScore(object =spatial_data,
                               features = geneSets,
                               name = "Necroptosis_score")
spatial_data@meta.data$mmu00562 <- spatial_data@meta.data$Necroptosis_score1
pdf(file = './pathway_score.pdf', height = 11, width =10)
SpatialFeaturePlot(
  spatial_data,
  features = c("mmu00562"),
  # alpha = c(0.1, 1),
  pt.size.factor = 2,
  # ncol = 3,
  min.cutoff = 0,
  max.cutoff = 1
) 
dev.off()

composition <- as.data.frame(spatial_data@meta.data[,c(7:19)])
head(composition)
colnames(composition) <- gsub("^prediction\\.score\\.", "", colnames(composition))
colnames(composition) <- gsub("\\.", "_", colnames(composition))

new_assay <- CreateAssayObject(
  counts = t(composition)
)
spatial_data[["c2l_props"]] <- new_assay
DefaultAssay(spatial_data) <- "c2l_props"
plot_list <- list()
for(cell in gsub("_","-",unique(spatial_data$predicted.id))[-1]){
  p <- SpatialFeaturePlot(spatial_data, keep.scale = NULL, features = cell) 
  plot_list[[cell]] <- p
  pdf(paste0("Plot1/",cell,"_Score.pdf"), width = 7.5, height = 7.5)
  print(p)
  dev.off()
}

# 9.7.mistyR ####
# https://liana-py.readthedocs.io/en/latest/notebooks/misty.html
# https://mp.weixin.qq.com/s/KZRauP2ZxAVTgHCSGl5kUQ
library(qs)
library(mistyR)
library(future)
library(Seurat)
library(SeuratObject)
# Data manipulation
library(tidyverse)
# Distances
library(distances)

spatial_data <- qread(file.path('After_anchors_spatial_data.qs'), nthreads = 50)
table(spatial_data$predicted.id)

library(SCNT)
library(reticulate)
use_python("/data/software/Anaconda3/bin/python", required = TRUE)
# DefaultAssay(seu) <- "RNA"
library(reticulate)
py_config()

GetH5ad(
  spatial_data,
  output_path = "spatial.h5ad",
  mode = "st",
  assay = "Spatial")


composition <- as.data.frame(spatial_data@meta.data[,c(7:19)])
head(composition)
colnames(composition) <- gsub("^prediction\\.score\\.", "", colnames(composition))
colnames(composition) <- gsub("\\.", "_", colnames(composition))

for(sam in unique(composition$sample)){
  dir.create(sam)
  composition_sam <- composition %>% dplyr::filter(sample==sam) %>% dplyr::select(-1)
  composition_sam <- composition_sam[,colSums(composition_sam)>0]
  geometry <- GetTissueCoordinates(spatial_data, image = sam,cols = c("imagerow","imagecol"),scale = NULL)
  geometry2 <- geometry[,-c(3)]
  colnames(geometry2) <- c("imagerow","imagecol")
  geom_dist <- as.matrix(distances(geometry2))
  
  dist_nn <- apply(geom_dist, 1,function(x) (sort(x)[2]))
  paraview_radius <- ceiling(mean(dist_nn+ sd(dist_nn)))
  
  heart_views <- create_initial_view(composition_sam) %>%
    add_paraview(geometry2, l= paraview_radius, family ="gaussian")
  
  run_misty(heart_views,paste0(sam,"/vignette_structural_pipeline"))
  misty_results <- collect_results(paste0(sam,"/vignette_structural_pipeline"))
  
  plot_improvement_stats(misty_results,"multi.R2")
  ggsave(filename = paste0(sam,"/multi_R2.pdf"),width = 6.5,height = 5)
  plot_improvement_stats(misty_results,"gain.R2")
  ggsave(filename = paste0(sam,"/gain_R2.pdf"),width = 6.5,height = 4.5)
  
  plot_view_contributions(misty_results)
  ggsave(filename = paste0(sam,"/contributions.pdf"),width = 6.5,height = 4.5)
  
  views_available <- unique(misty_results$contributions$view)
  views_available <- views_available[
    grepl("intra|para", views_available) & !grepl("^p\\.", views_available)
  ]
  for (v in views_available) {
    pdf(paste0(sam,"/interaction_heatmap_", gsub("\\.", "_", v), ".pdf"),width = 10,height = 8)
    plot_interaction_heatmap(misty_results,view = v,clean = TRUE)
    dev.off()
  }
  for (v in views_available) {
    pdf(paste0(sam,"/pinteraction_communities_", gsub("\\.", "_", v), ".pdf"),width = 10,height = 8)
    plot_interaction_communities(misty_results,view = v)
    dev.off()
  }
  temp <- misty_results$importances.aggregated 
  write.csv(temp,file=paste0(sam,"/importances.csv"),quote = F,row.names = F)
}





# supp2 #####
# Case-Control
kegg_ids <- c("hsa00190", "hsa01200", "hsa01230", "hsa04141", "hsa04066", "hsa00010")
go_ids <- c("GO:0009205", "GO:0009141", "GO:0046034", "GO:0006754", 
            "GO:0006364", "GO:0016072", "GO:0034470", "GO:0009260", 
            "GO:0009206", "GO:0006119", "GO:0022904", "GO:0042775", 
            "GO:0042773", "GO:0019646")

kegg_data <- read_excel("case_control_KEGG_enrich.xlsx") %>% column_to_rownames(var = "...1")
GO_data <- read_excel("case_control_GO_enrich.xlsx") %>% column_to_rownames(var = "...1")

kegg_data <- read_excel("hsa00562_high_low_KEGG_enrich.xlsx") %>% column_to_rownames(var = "...1")
GO_data <- read_excel("hsa00562_high_low_GO_enrich.xlsx") %>% column_to_rownames(var = "...1")

kegg_data <- read_excel("WGCNA_KEGG_enrich.xlsx") %>% column_to_rownames(var = "...1")
GO_data <- read_excel("WGCNA_GO_enrich.xlsx") %>% column_to_rownames(var = "...1")

library(gground)
library(ggprism)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
pal <- c('#7bc4e2','#acd372','#fbb05b','#ed6ca4')
kegg_data2 <- kegg_data %>% dplyr::filter(ID %in% kegg_ids)%>% dplyr::mutate(ONTOLOGY ='KEGG') %>% dplyr::select(colnames(GO_data))
kegg_data2$ID <- factor(kegg_data2$ID,levels =kegg_ids )
kegg_data2 <- kegg_data2 %>% dplyr::arrange(ID)
GO_data2 <- GO_data %>% dplyr::filter(ID %in% go_ids) 
GO_data2$ID <- factor(GO_data2$ID,levels =go_ids )
GO_data2 <- GO_data2 %>% dplyr::arrange(ID)

use_pathway <- rbind(kegg_data2,GO_data2) %>% dplyr::mutate(Description = factor(Description, levels = Description)) %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY,levels = rev(c('BP','CC','MF','KEGG')))) %>%
  tibble::rowid_to_column('index')
use_pathway$p.adjust <- as.numeric(use_pathway$p.adjust)
width <-2
xaxis_max <- max(-log10(use_pathway$p.adjust)) +1
rect.data <- group_by(use_pathway, ONTOLOGY) %>% reframe(n = n()) %>% ungroup() %>% 
  mutate(xmin = -3* width,xmax = -2* width,ymax = cumsum(n),ymin = lag(ymax, default =0) +0.6,ymax = ymax +0.4)

pdf('pathway.pdf', width =11.5, height =7.5)
use_pathway %>%
  ggplot(aes(-log10(p.adjust), y = index, fill = ONTOLOGY)) +
  geom_round_col(aes(y = Description), width =0.6, alpha =0.8) +
  geom_text(aes(x =0.05, label = Description),hjust =0, size =4) +
  # geom_text(aes(x =0.1, label = geneID, colour = ONTOLOGY),hjust =0,
  #           vjust =2.2, size =3, fontface ='italic',show.legend =FALSE) +
  geom_point(aes(x = -width, size = Count),shape =21) +
  geom_text(aes(x = -width, label = Count)) +
  scale_size_continuous(name ='Count', range = c(5,16)) +
  geom_round_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = ONTOLOGY),
    data = rect.data,radius = unit(2,'mm'),inherit.aes =FALSE) +
  geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = ONTOLOGY),
            data = rect.data,inherit.aes =FALSE) +
  geom_segment(
    aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
  labs(y =NULL) +
  scale_fill_manual(name ='Category', values = pal) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = seq(0, xaxis_max,5),expand = expansion(c(0,0))) +
  theme_prism() +
  theme(axis.text.y = element_blank(),axis.line = element_blank(),
        axis.ticks.y = element_blank(),legend.title = element_text())
dev.off()



# WGCNA 
kegg_ids <- c("hsa00190", "hsa04382", "hsa03050", "hsa00010", "hsa01200")

go_ids <- c("GO:0006119", "GO:0009060", "GO:0045333", "GO:0046034", 
            "GO:0022904", "GO:0042775", "GO:0009141", "GO:0009205", 
            "GO:0009199", "GO:0098798", "GO:0098800", "GO:0070069", 
            "GO:0005747", "GO:0015078", "GO:0009055", "GO:0046933", 
            "GO:0016655")




# hsa00562-high_low
kegg_ids <- c("hsa00562", "hsa04070", "hsa04625", "hsa04140", "hsa04621")

go_ids <- c("GO:0006661", "GO:0046488", "GO:0046854", "GO:0043647", 
            "GO:0032958", "GO:0046474", "GO:0008654", "GO:0006650", 
            "GO:0006644", "GO:0034340", "GO:0071357")

# supp3 ####
b <- c("hsa00562")
library(KEGGREST, lib.loc = "/opt/R/4.2.2/lib/R/library")
for (i in b){
  gs<-keggGet(i)
  genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
  genelist <- genes[1:length(genes)%%3 ==2] 
  data_list[[i]] <- genelist
}
scRNA2 <- qread("./7_Keratinocytes/Cell_ann.qs")
Malignant <- subset(scRNA2,celltype=="Basal")
Malignant <- Malignant[rowSums(GetAssayData(Malignant, slot = "counts")) > 0 , ]
gene <- intersect(rownames(Malignant),genelist)
list_genes=list(hsa00562a=gene[1:38],hsa00562b=gene[39:77])
Idents(Malignant) <- Malignant$group
table(Idents(Malignant))
list_genes=list(hsa00562=gene)

b <- c("mmu00562")
library(KEGGREST, lib.loc = "/opt/R/4.2.2/lib/R/library")
for (i in b){
  gs<-keggGet(i)
  genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';')))
  genelist <- genes[1:length(genes)%%3 ==2] 
  data_list[[i]] <- genelist
}
scRNA2 <- qread("../GSE188954/6_Keratinocytes/Cell_ann.qs")
Malignant <- subset(scRNA2,celltype=="Basal")
Malignant <- Malignant[rowSums(GetAssayData(Malignant, slot = "counts")) > 0 , ]
gene <- intersect(rownames(Malignant),genelist)
# list_genes=list(hsa00562a=gene[1:38],hsa00562b=gene[39:77])
Idents(Malignant) <- Malignant$group
table(Idents(Malignant))
list_genes=list(mmu00562=gene)

p1 <- DotPlot(Malignant, features = list_genes,
              cols = c("#2166AC", "#FA7F6F"),  
              dot.scale = 5,cluster.idents = T,
              scale = TRUE) +
  RotatedAxis()+
  # theme_minimal() +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "top",legend.justification= "center",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 8),
    panel.border = element_rect(color="black"),
    panel.spacing = unit(2, "mm"), 
    strip.text = element_text(margin=margin(b=3, unit="mm")),
    strip.placement = 'outlet', axis.line = element_blank()) +
  scale_size_continuous(range = c(1, 8))  

library(grid)
q <- ggplotGrob(p1)
lg <- linesGrob(x=unit(c(0,1),"npc"), y=unit(c(0,0)+0.2,"npc"),gp=gpar(col="black", lwd=2))
grid.newpage(); 
for (k in grep("strip-t",q$layout$name)) {q$grobs[[k]]$grobs[[1]]$children[[1]] <- lg}
pdf(file = "hsa00562_GSE228421.pdf", width = 12.5, height = 4)
grid.draw(q)
dev.off()

pdf(file = "mmu00562_GSE188954.pdf", width = 12.5, height = 4)
grid.draw(q)
dev.off()
