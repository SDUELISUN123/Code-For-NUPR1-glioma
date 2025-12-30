
library(DoubletFinder)
library(dplyr)


sqy_sc_process <- function(data = dat) {
  
  
  # 1 Seurat ####
  
  sqy <- data
  
  # 质控
  sqy[["percent.mt"]] <- PercentageFeatureSet(object = sqy, pattern = "^MT-",)
  sqy <- subset(sqy, nFeature_RNA > 500 &
                    nCount_RNA > 100 &
                    percent.mt <20)
  
  # 流程
  sqy <- sqy %>%
    NormalizeData(normalization.method = "LogNormalize",
                  scale.factor = 10000) %>%
    FindVariableFeatures(nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA() %>%
    FindNeighbors(dims = 1:20) %>%
    FindClusters(resolution = 1) %>%
    RunUMAP(dims = 1:20)
  
  
  
  
  
  
  # 2 去除双细胞 ####
  library(scCustomize)
  # 5 -> 4
  sqy_V4<- Convert_Assay(seurat_object = sqy, convert_to = "V3")
  
  # 估算双胞比例
  nExp_poi <- round(0.08 * nrow(sqy_V4@meta.data)) 
  # 假设双胞比例为 8%
  
  # 计算同类细胞的双胞比例
  homotypic.prop <- modelHomotypic(sqy_V4$seurat_clusters) # 使用聚类信息
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop)) # 调整后的预估双胞数量
  
  ## pK Identification (no ground-truth)
  sweep.res.list <- paramSweep(sqy_V4, PCs = 1:20, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  
  ## Homotypic Doublet Proportion Estimate
  annotations <- sqy_V4$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations) 
  nExp_poi <- round(0.075*nrow(sqy@meta.data)) 
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  ## Run DoubletFinder with varying classification stringencies
  colnames(sqy_V4@meta.data)[ncol(sqy_V4@meta.data)]<-"pANN"
  sqy_V4 <- doubletFinder(sqy_V4, 
                       PCs = 1:20, 
                       pN = 0.25, 
                       pK = 0.09, 
                       nExp = nExp_poi, 
                       reuse.pANN = "pANN", 
                       sct = FALSE)
  
  ## Filtering
  colnames(sqy_V4@meta.data)[ncol(sqy_V4@meta.data)]<-"DF.classifications"
  sqy_V4 <- sqy_V4[,sqy_V4$DF.classifications%in%'Singlet']
  
  # v4 转换到 V5
  sqy_V5 <- Convert_Assay(seurat_object = sqy_V4, convert_to = "V5")
  
  
  
  # 3 输出 ####
  return(sqy_V5)
}

