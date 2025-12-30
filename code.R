library(Seurat)
library(tidyverse)
library(data.table)
library(Matrix)
library(qs)
library(ggpubr)

basePath <- "E:/SCI/25.8.31 nupr1/"

setwd(basePath)

source("sc_pipline.R")



# 1 读取 ####

#读取数据
dat <- fread("GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv")
rownames(dat) <- dat$GENE
dat$GENE <- NULL

#创建修拉对象
Seurat_objects <- CreateSeuratObject(dat, names.delim = "_")
rm(dat)
Seurat_objects <- Seurat_objects %>% subset(orig.ident != "GENE")

#保存
dir.create("1_read")
setwd('1_read/')
qsave(Seurat_objects, "Seurat_objects.qs")
setwd(basePath)





# 2 分裂object、流程 ####

#分裂多个样本的矩阵
Seurat_object_list <- SplitObject(Seurat_objects, split.by = "orig.ident")
Seurat_object_list_after_df <- list()
for (i in 1:length(Seurat_object_list)) {
  Seurat_object_list_after_df[[i]] <- Seurat_object_list[[i]] %>%
    sqy_sc_process()
  print(i)
}




# 3 harmony ####

#合并
sqy <- merge(Seurat_object_list_after_df[[1]],
             c(Seurat_object_list_after_df[[2]],
               Seurat_object_list_after_df[[3]],
               Seurat_object_list_after_df[[4]],
               Seurat_object_list_after_df[[5]],
               Seurat_object_list_after_df[[6]],
               Seurat_object_list_after_df[[7]],
               Seurat_object_list_after_df[[8]],
               Seurat_object_list_after_df[[9]],
               Seurat_object_list_after_df[[10]]))
rm(Seurat_object_list_after_df, Seurat_object_list_after_df, Seurat_objects,Seurat_object_list)
sqy <- JoinLayers(sqy)

#PCA降维
sqy <- sqy %>%
  NormalizeData(normalization.method = "LogNormalize",
                scale.factor = 10000) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA()

#harmony去批次前
dir.create("2_harmony")
DimPlot(object = sqy, reduction = "pca", pt.size = 1, group.by = "orig.ident")
setwd("2_harmony/")
ggsave("去批次前.pdf", width = 5, height = 5)

#harmony去批次
library(harmony)
sqy<-RunHarmony(sqy,
                group.by.vars = c("orig.ident"),
                plot_convergence = TRUE,verbose = T)
harmony_embeddings <- Embeddings(sqy, 'harmony')

#去批次后
DimPlot(object = sqy, reduction = "harmony", pt.size = 1, group.by = "orig.ident")
ggsave("去批次后.pdf", width = 5, height = 5)

#聚类，umap降维
sqy <- sqy %>%
  FindNeighbors(dims = 1:20, reduction = "harmony") %>%
  FindClusters(resolution = 0.5) %>%
  RunUMAP(dims = 1:20, reduction = "harmony")

#保存
qsave(sqy, "after_harmony.qs")





# 4 umap 可视化, NUPR1表达 ####
setwd(basePath)
dir.create("3_umap")
setwd("3_umap/")

#cluster 的 umap
DimPlot(sqy, reduction = "umap", group.by = "seurat_clusters", label = T, repel = T)
ggsave("cluster.pdf", width = 5, height = 5)

#样本的 umap
DimPlot(sqy, reduction = "umap", group.by = "orig.ident")
ggsave("sample.pdf", width = 5, height = 5)

#每群的质控，发现没有低质量群
VlnPlot(sqy, features = "nFeature_RNA") |
VlnPlot(sqy, features = "nCount_RNA") |
VlnPlot(sqy, features = "percent.mt")
ggsave("nFea_nCou_mt.pdf", width = 15, height = 5)

#目标基因表达情况：免疫、肿瘤部分表达
FeaturePlot(sqy, features = "NUPR1")
ggsave("Umap_NUPR1_exp.pdf", width = 5, height = 5)
VlnPlot(sqy, features = "NUPR1", pt.size = 0) +
  geom_boxplot(outliers = F)
ggsave("Vln_NUPR1_exp.pdf", width = 5, height = 5)

#保存
qsave(sqy, "umap之后.qs")





# 5 一次注释 ####
setwd(basePath)
dir.create("4_annotation1")
setwd("4_annotation1/")

#降低分辨率到0.1，方便注释
sqy <- FindClusters(sqy, resolution = 0.1)
sqy <- RunUMAP(sqy, dims = 1:20, reduction = "harmony")

#umap
UMAPPlot(sqy, label = T)
ggsave("umap_0.1resolution.pdf", width = 5, height = 5)

#免疫、少突、神经元、增殖标志物
FeaturePlot(sqy, features = c("PTPRC", "MBP", "MAP2", "MKI67"))
ggsave("umap_markers.pdf", width = 8, height = 8)

#一次注释
sqy <- RenameIdents(sqy,
                    "0" = "Immune",
                    "1" = "Tumor",
                    "2" = "Tumor", 
                    "3" = "Tumor", 
                    "4" = "Tumor", 
                    "5" = "Oligo",
                    "6" = "Immune",
                    "7" = "Unknown")
sqy$Celltype_1 <- sqy@active.ident

#可视化一次注释
DimPlot(sqy, label = T, group.by = "Celltype_1")
ggsave("Umap_celltype_1.pdf", width = 5, height = 5)

#保存
qsave(sqy, "一次注释之后.qs")




# 5.5 inferCNV ####
library(AnnoProbe)
library(infercnv)

#路径设置
setwd(basePath)
dir.create("4.5_inferCNV")
setwd("4.5_inferCNV/")
rm(list=ls())
gc()

#读取
sqy <- qread("E:/SCI/25.8.31 nupr1/4_annotation1/一次注释之后.qs")
sqy$RNA_snn_res.0.5 %>% table()

#下采样至2000
set.seed(123)
sqy_name <- sample(rownames(sqy@meta.data), 2000)
sqy <- sqy[,sqy_name]
UMAPPlot(sqy, group.by = "RNA_snn_res.0.5")

#准备文件
cellAnnota <- subset(sqy@meta.data, select='RNA_snn_res.0.5')#改成自己细胞类型那一列
exprMatrix <- as.matrix(GetAssayData(sqy, slot='counts'))
write.table(exprMatrix, 'exprMatrix.txt', col.names=NA, sep='\t')
write.table(cellAnnota, 'cellAnnota.txt', col.names=F, sep='\t')

#准备文件2
geneInfor=annoGene(rownames(exprMatrix),"SYMBOL","human")
colnames(geneInfor)
geneInfor=geneInfor[with(geneInfor, order(chr, start)),c(1,4:6)]
geneInfor=geneInfor[!duplicated(geneInfor[,1]),]
length(unique(geneInfor[,1]))
head(geneInfor)
exprMatrix=exprMatrix[rownames(exprMatrix) %in% geneInfor[,1],]
exprMatrix=exprMatrix[match( geneInfor[,1], rownames(exprMatrix) ),] 
dim(exprMatrix)
head(geneInfor)
write.table(geneInfor,file = "geneLocate.txt",sep = '\t',quote = F,col.names = F,row.names = F)
rm(exprMatrix,geneInfor,infercnv_obj,sqy)
gc()

#创建inferCNV对象
table(cellAnnota$cell_cluster_origin)
rm(cellAnnota)
infercnv_obj = CreateInfercnvObject(delim = '\t',
                                    raw_counts_matrix = 'exprMatrix.txt',
                                    annotations_file = 'cellAnnota.txt',
                                    gene_order_file = 'geneLocate.txt',
                                    ref_group_names = c("0", "8", "3", "11", "12")) #正常细胞

#运行inferCNV
dir.create("gse131928")
infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1, 
                             out_dir='gse131928/', 
                             cluster_by_groups=TRUE, 
                             write_expr_matrix = TRUE
)
qsave(infercnv_obj, "inferCNV_object.qs")

#可视化#
library(tibble)

# 1. 读取 inferCNV 输出
data <- read.table("gse131928/infercnv.observations.txt", header = TRUE)
expr <- data %>% as.matrix()

# 2. 数据标准化
expr.scale <- scale(t(expr))

# 3. 最小值归一化
tmp1 <- sweep(expr.scale, 2, apply(expr.scale, 2, min), '-')
tmp2 <- apply(expr.scale, 2, max) - apply(expr.scale, 2, min)

# 4. 归一化到 [-1, 1]
expr_1 <- t(2 * sweep(tmp1, 2, tmp2, "/") - 1)

# 5. 计算 CNV score
cnv_score <- as.data.frame(colSums(expr_1 * expr_1))
colnames(cnv_score) <- "cnv_score"
cnv_score <- rownames_to_column(cnv_score, var = 'cell')

# 6. 合并细胞注释
sqy <- qread("E:/SCI/25.8.31 nupr1/4_annotation1/一次注释之后.qs")
set.seed(123)
sqy_name <- sample(rownames(sqy@meta.data), 2000)
sqy <- sqy[,sqy_name]
Anno <- subset(sqy@meta.data, select='RNA_snn_res.0.5')
Anno$cell <- rownames(Anno)
colnames(Anno)[1] <- "cluster"
cnv_score$cell <- gsub("X", "", cnv_score$cell)
test <- merge(cnv_score, Anno, by = "cell", all = FALSE)

# 7. 绘制 CNV score 小提琴图 + 箱线图
ggplot(test, aes(x = cluster, y = cnv_score)) +
  geom_boxplot(outlier.shape = NA, fill = "lightblue", alpha = 0.5) +
  geom_jitter(width = 0.2, size = 2, aes(color = cluster), alpha = 0.2) +
  theme_classic(base_size = 14) +
  labs(x = "Cluster", y = "CNV Score", 
       title = "CNV Score") +
  theme(legend.position = "none")
ggsave("box_cnv_score.pdf", width = 5, height = 5)









# 6 Tumor内部 ####
setwd(basePath)
dir.create("5_tumor内部")
setwd("5_tumor内部/")

#提取tumor样大群的细胞
tum <- sqy %>% subset(Celltype_1 == "Tumor")
dim(tum)

# pseudo-bulk RNA-seq获取，方便后边的分析（按样本）
df <- AverageExpression(tum, group.by = "orig.ident")
df <- df$RNA %>% as.data.frame()
qsave(df, "假bulk矩阵（样本）.qs")

# 重新降维
tum <- tum %>%
  NormalizeData(normalization.method = "LogNormalize",
                scale.factor = 10000) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA() 

# 去批次
tum <- RunHarmony(tum,
                  group.by.vars = c("orig.ident"),
                  plot_convergence = TRUE,verbose = T)

# 聚类，umap降维
tum <- tum %>%
  FindNeighbors(dims = 1:20, reduction = "harmony") %>%
  FindClusters(resolution = 0.5) %>%
  RunUMAP(dims = 1:20, reduction = "harmony")

DimPlot(tum, group.by = "seurat_clusters", label = T,label.box = T)
ggsave("umap_tum_cluster.pdf", width = 5, height = 5)

DimPlot(tum, group.by = "orig.ident")
ggsave("umap_tum_sample.pdf", width = 5, height = 5)

# 获得假bulk矩阵
tab <- AverageExpression(tum, group.by = c("seurat_clusters", "orig.ident"))[[1]] %>%
  as.data.frame()
nupr1_exp <- tab["NUPR1",]
# 假设你的数据叫 nupr1_exp，是一个 data.frame 或 matrix
df <- as.data.frame(t(nupr1_exp))  # 转置后每行是一个样本
df$sample <- rownames(df)
# 分解列名：g0_102 → cluster=g0, sample_id=102
df <- df %>%
  separate(sample, into = c("cluster", "sample_id"), sep = "_") %>%
  mutate(cluster = factor(cluster, levels = paste0("g", 0:8)))  # 保证cluster顺序
df$cluster <- gsub("g", "", df$cluster)


# vlnplot看每群表达量
ggplot(df, aes(x = cluster, y = NUPR1)) +
  geom_boxplot(outlier.shape = NA, fill = "lightblue", alpha = 0.5) +
  geom_jitter(width = 0.2, size = 2, aes(color = cluster)) +
  theme_classic(base_size = 14) +
  labs(x = "Cluster", y = "NUPR1 expression", 
       title = "NUPR1 expression across clusters") +
  theme(legend.position = "none")
ggsave("box_NUPR1_exp.pdf", width = 5, height = 5)


# featureplot 每群表达量地图
gene <- "NUPR1"
df <- data.frame(
  Embeddings(tum, reduction = "umap"),
  expr = FetchData(tum, vars = gene)[,1]
)
# 绘制
ggplot(df, aes(umap_1, umap_2)) +
  # 表达量 > 0 的细胞才参与等高线绘制
  geom_point(color = "gray", alpha = 0.4) +
  stat_density_2d(geom = "density_2d_filled", contour = T, aes(fill = after_stat(level)), data = subset(df, expr > 1),
                  linewidth = 0.5, color = "ivory", alpha = 0.8) +
  theme_classic(base_size = 14) +
  labs(title = "NUPR1 expression")+
  scale_fill_distiller(palette = "RdYlBu", direction = -1)
ggsave("fea_NUPR1_exp.pdf", width = 5, height = 5)

tum@active.ident <- tum$RNA_snn_res.0.5
tum <- RenameIdents(tum,
                    "0" = "Lo_NUPR1",
                    "1" = "Hi_NUPR1",
                    "2" = "Lo_NUPR1",
                    "3" = "Hi_NUPR1",
                    "4" = "Lo_NUPR1",
                    "5" = "Lo_NUPR1",
                    "6" = "Lo_NUPR1",
                    "7" = "Lo_NUPR1",
                    "8" = "Hi_NUPR1")
tum$NUPR1_group <- tum@active.ident

DimPlot(tum, group.by = "NUPR1_group", label = F)
ggsave("umap_NUPR1分组.pdf", width = 5, height = 5)



dir.create("1_差异分析")
setwd("1_差异分析/")

logFCfilter=0.5
adjPvalFilter=0.05
sqy.markers <- FindAllMarkers(object = tum,
                              only.pos = FALSE,
                              min.pct = 0.25,
                              logfc.threshold = logFCfilter,)
sig.markers=sqy.markers[(abs(as.numeric(as.vector(sqy.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(sqy.markers$p_val_adj))<adjPvalFilter),]
write.csv(sig.markers,file="cluster_markers.csv")

top10 <- sqy.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10,file = "cluster_markers_top10.csv")


vol_input <- read.table("volinput.txt", sep = "\t", header = T)
vol_input$y <- -log10(vol_input$p_val_adj) %>% as.numeric()
vol_input$y[vol_input$y == "Inf"] <- max(vol_input$y[vol_input$y != "Inf"] %>% as.numeric())
vol_input <- vol_input %>% subset(Log2FC > 0)

library(ggplot2)
library(dplyr)
library(ggrepel)

# 1. 选择 top20 基因（按 y 值排序）
top20_genes <- vol_input %>%
  arrange(desc(Log2FC)) %>%
  slice(1:20)

# 2. 绘制火山图
ggplot(vol_input, aes(x = Log2FC, y = y)) +
  geom_point(aes(color= Log2FC),alpha = 1, size = 2) +   # 所有基因灰色点
  scale_color_gradient(low = "yellow", high = "red") +
  geom_text_repel(
    data = top20_genes,
    aes(label = ID),
    size = 4,
    box.padding = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf
  ) +
  theme_classic(base_size = 16) +
  xlab("Log2 Fold Change") +
  ylab("-log10(adj P-value)") +
  ggtitle("Up-reg genes", subtitle = "In hi-NUPR1 malignant cells")+
  NoLegend()
ggsave("vol_高nupr1上调基因.pdf", width = 8, height = 8)








# 7 tumor metabolism ####
setwd(basePath)
dir.create("6_肿瘤代谢")
setwd("6_肿瘤代谢/")

rm(list=ls()[!ls() %in% c("tum", "basePath")])

# 计算糖代谢得分
library(clusterProfiler)
gs <-read.gmt("糖代谢.gmt")
gs$term <- gsub('KEGG_','',gs$term)
gs.list <- gs %>% split(.$term) %>% lapply( "[[", 2)
tum <- AddModuleScore(object = tum,  
                              features = gs.list,  
                              name = names(gs.list))

meta <- tum@meta.data

# 假bulk矩阵（通路得分）
me_df <- meta %>% 
  select(orig.ident, 
          GLYCOLYSIS_GLUCONEOGENESIS2,
          OXIDATIVE_PHOSPHORYLATION3,
          PENTOSE_PHOSPHATE_PATHWAY4,
          CITRATE_CYCLE_TCA_CYCLE1,
          NUPR1_group)

library(dplyr)
library(tidyr)
library(ggplot2)

# 1. 计算 pseudo-bulk 平均
pseudo_bulk <- me_df %>%
  group_by(orig.ident, NUPR1_group) %>%
  summarise(
    GLYCOLYSIS_GLUCONEOGENESIS2 = mean(GLYCOLYSIS_GLUCONEOGENESIS2, na.rm = TRUE),
    OXIDATIVE_PHOSPHORYLATION3 = mean(OXIDATIVE_PHOSPHORYLATION3, na.rm = TRUE),
    PENTOSE_PHOSPHATE_PATHWAY4 = mean(PENTOSE_PHOSPHATE_PATHWAY4, na.rm = TRUE),
    CITRATE_CYCLE_TCA_CYCLE1 = mean(CITRATE_CYCLE_TCA_CYCLE1, na.rm = TRUE),
    .groups = 'drop'
  )

# 2. 将宽表转换成长表，方便绘图/比较
pseudo_long <- pseudo_bulk %>%
  pivot_longer(cols = -c(orig.ident, NUPR1_group),
               names_to = "pathway",
               values_to = "score")

# 先转换成长表
pseudo_long <- pseudo_bulk %>%
  pivot_longer(
    cols = -c(orig.ident, NUPR1_group),
    names_to = "pathway",
    values_to = "score"
  )

# 配对 t 检验的比较列表（Hi vs Lo）
comparisons <- list(c("Hi_NUPR1", "Lo_NUPR1"))

# 绘图
ggplot(pseudo_long, aes(x=NUPR1_group, y=score, group=orig.ident)) +
  geom_point(aes(color=orig.ident)) +
  geom_line(aes(color=orig.ident), alpha=0.8) +
  geom_boxplot(aes(group=NUPR1_group), alpha=0.3, outlier.shape = NA, width = .2) +
  facet_wrap(~pathway, scales = "free_y") +   # 四个通路分别画
  stat_compare_means(
    comparisons = comparisons,
    paired = TRUE,
    label = "p"
  ) +
  theme_classic(base_size = 14) +
  ylab("Pathway score") +
  xlab("NUPR1 group") +
  ggtitle("Pseudo-bulk pathway comparison", 
          subtitle = "Hi-NUPR1 vs Lo-NUPR1")
ggsave("糖代谢差异.pdf", width = 6, height = 6)

write.csv(pseudo_long, "psudobulk代谢通路得分.csv")

qsave(tum, "肿瘤代谢.qs")









# 8 自噬 ####
setwd(basePath)
dir.create("7_Autophagy")
setwd("7_Autophagy/")

tum <- qread("E:/SCI/25.8.31 nupr1/6_肿瘤代谢/肿瘤代谢.qs")
gs <-read.gmt("autophagy.gmt")
gs$term <- gsub('GOBP_|GOCC_|','',gs$term)
gs.list <- gs %>% split(.$term) %>% lapply( "[[", 2)
tum <- AddModuleScore(object = tum,  
                      features = gs.list,  
                      name = names(gs.list))

library("KEGGREST") 
listDatabases()  
gs<-keggGet('hsa04140')#kegg autophagy human
gs[[1]]$GENE 
genes<-unlist(lapply(gs[[1]]$GENE,function(x) strsplit(x,';'))) 
pathways <- genes[1:length(genes)%%3 ==2] 
pathways <- data.frame(pathways)  
pathways<-as.list(pathways)
tum <- AddModuleScore(object = tum,
                      features = pathways,
                      name = "AUTOPHAGY")

meta <- tum@meta.data

# 假bulk矩阵（通路得分）
me_df <- meta[,c(1,12,17:24)]

library(dplyr)
library(tidyr)
library(ggplot2)

# 1. 计算 pseudo-bulk 平均
pseudo_bulk <- me_df %>%
  group_by(orig.ident, NUPR1_group) %>%
  summarise(
    AUTOLYSOSOME1 = mean(AUTOLYSOSOME1, na.rm = TRUE),
    AUTOPHAGY1 = mean(AUTOPHAGY1, na.rm = TRUE),
    MICROAUTOPHAGY2 = mean(MICROAUTOPHAGY2, na.rm = TRUE),
    MITOPHAGY3 = mean(MITOPHAGY3, na.rm = TRUE),
    NEGATIVE_REGULATION_OF_AUTOPHAGY4 = mean(NEGATIVE_REGULATION_OF_AUTOPHAGY4, na.rm = TRUE),
    POSITIVE_REGULATION_OF_AUTOPHAGY5 = mean(POSITIVE_REGULATION_OF_AUTOPHAGY5, na.rm = TRUE),
    REGULATION_OF_AUTOPHAGY6 = mean(REGULATION_OF_AUTOPHAGY6, na.rm = TRUE),
    TYPE_2_MITOPHAGY7 = mean(TYPE_2_MITOPHAGY7, na.rm = TRUE),
    .groups = 'drop'
  )

# 2. 将宽表转换成长表，方便绘图/比较
pseudo_long <- pseudo_bulk %>%
  pivot_longer(cols = -c(orig.ident, NUPR1_group),
               names_to = "pathway",
               values_to = "score")

# 先转换成长表
pseudo_long <- pseudo_bulk %>%
  pivot_longer(
    cols = -c(orig.ident, NUPR1_group),
    names_to = "pathway",
    values_to = "score"
  )

# 配对 t 检验的比较列表（Hi vs Lo）
comparisons <- list(c("Hi_NUPR1", "Lo_NUPR1"))

# 绘图
ggplot(pseudo_long, aes(x=NUPR1_group, y=score, group=orig.ident)) +
  geom_point(aes(color=orig.ident)) +
  geom_line(aes(color=orig.ident), alpha=0.8) +
  geom_boxplot(aes(group=NUPR1_group), alpha=0.3, outlier.shape = NA, width = .2) +
  facet_wrap(~pathway, scales = "free_y") +   # 四个通路分别画
  stat_compare_means(
    comparisons = comparisons,
    paired = T,
    label = "p",
    method = "wilcox"
  ) +
  theme_classic(base_size = 14) +
  ylab("Pathway score") +
  xlab("NUPR1 group") +
  ggtitle("Pseudo-bulk pathway comparison", 
          subtitle = "Hi-NUPR1 vs Lo-NUPR1")
ggsave("box_自噬得分.pdf", width = 10, height = 10)

qsave(tum, "计算完自噬得分.qs")
