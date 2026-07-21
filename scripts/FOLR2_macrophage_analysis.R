######## 1. 设置文件夹路径###############
library(Seurat)
library(SeuratObject)
library(scDblFinder)
library(SingleCellExperiment)
library(harmony)
data_path <- "/home/taurus/OC_singlecell_dataset/datasets"

# 2. 获取所有 rds 文件的完整路径
file_list <- list.files(path = data_path, pattern = "\\.rds$", full.names = TRUE)

# 3. 循环读取并直接赋值到全局环境
for (file_path in file_list) {
  # 提取文件名（去除路径和 .rds 后缀）作为变量名
  var_name <- tools::file_path_sans_ext(basename(file_path))
  
  # 打印进度，方便监控
  message("正在读取: ", var_name)
  
  # 执行读取并赋值
  assign(var_name, readRDS(file_path))
}

# 4. 查看当前环境中的变量
# ls()

# 2. 获取当前环境中所有以 "GSE" 开头的变量名
# 如果你的变量名规律不同，可以修改 pattern 参数
dataset_names <- ls(pattern = "^GSE")

# 3. 开始循环处理
for (name in dataset_names) {
  message(">>> 正在处理: ", name)
  
  # 从变量名获取对象
  obj <- get(name)
  
  # 计算线粒体基因比例
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  # 计算核糖体基因比例 (建议用 ^RP[SL] 更精准，但按你的要求用 ^RP 也可以)
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^RP")
  
  # 执行过滤
  obj <- subset(obj, subset = nCount_RNA > 500 & nCount_RNA < 25000 &
                  nFeature_RNA > 200 & nFeature_RNA < 5000 & 
                  percent.mt < 10 & percent.rb < 40)
  
  # 将处理后的对象覆盖回原变量名
  assign(name, obj)
  
  # 释放临时内存
  rm(obj)
  gc()
}

message("所有数据集质控过滤完成！")

#批量处理双胞##############
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
library(BiocParallel)

data_path <- "/home/taurus/OC_singlecell_dataset/datasets"
file_list <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)
bp_param <- SerialParam() 

for (f_path in file_list) {
  f_name <- basename(f_path)
  message("\n[", Sys.time(), "] 正在处理文件: ", f_name)
  
  # A. 读取数据
  seu <- readRDS(f_path)
  
  # B. 检查样本细胞数
  # 确保 orig.ident 是字符型，方便匹配
  seu$orig.ident <- as.character(seu$orig.ident)
  cell_counts <- table(seu$orig.ident)
  
  # 找出细胞数 > 100 的样本
  keep_samples <- names(cell_counts[cell_counts > 100])
  
  if (length(keep_samples) == 0) {
    message("   ⚠️ 跳过文件: 所有样本细胞数均过少。")
    next
  }
  
  # 使用 %in% 进行过滤，这种方式比 idents = ... 更不容易报错
  if (length(keep_samples) < length(cell_counts)) {
    message("   ℹ️ 剔除过小样本，保留: ", length(keep_samples), " 个样本")
    seu <- subset(seu, subset = orig.ident %in% keep_samples)
  }
  
  # C. 格式转换
  sce <- as.SingleCellExperiment(seu)
  
  # D. 运行 scDblFinder (带错误捕获)
  message("   >>> 正在鉴定双细胞...")
  result <- tryCatch({
    scDblFinder(sce, samples = "orig.ident", BPPARAM = bp_param)
  }, error = function(e) {
    message("   ❌ scDblFinder 在此文件运行失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(result)) {
    rm(seu, sce)
    gc()
    next
  }
  
  # E. 结果写回
  seu$scDblFinder.class <- result$scDblFinder.class
  seu$scDblFinder.score <- result$scDblFinder.score
  
  # 仅保留单细胞
  seu_clean <- subset(seu, subset = scDblFinder.class == "singlet")
  
  # F. 覆盖保存
  message("   >>> 正在覆盖保存至: ", f_path)
  saveRDS(seu_clean, file = f_path)
  
  # G. 清理内存
  rm(seu, sce, seu_clean, result)
  gc()
}

message("\n✅ 流程全部结束。")
#######合并文件##########
#1. 设置路径并获取文件列表
data_path <- "/home/taurus/OC_singlecell_dataset/datasets"
files <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)

# 2. 批量读取为列表
message(">>> 正在读取所有处理后的文件...")
seu_list <- lapply(files, readRDS)

# 3. 使用文件名（如 GSE ID 或 HGSOC_WXP）作为 Cell ID 前缀
# 防止不同样本间的细胞条形码（Barcode）重复
dataset_names <- tools::file_path_sans_ext(basename(files))
names(seu_list) <- dataset_names

# 4. 执行合并
message(">>> 正在合并 ", length(seu_list), " 个数据集...")
combined_seu <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = dataset_names,
  project = "OC_Project"
)

# 5. 保存合并后的大对象
message(">>> 正在保存合并后的对象 (约 200万+ 细胞)...")
saveRDS(combined_seu, file = file.path(data_path, "OC.rds"))

# 清理列表释放内存
rm(seu_list)
gc()

OC<- NormalizeData(OC,normalization.method = "LogNormalize", scale.factor = 10000)
OC<- FindVariableFeatures(OC, selection.method = "vst",nfeatures = 2000)

OC<- ScaleData(OC,vars.to.regress = c("percent.mt", "nCount_RNA"),
               features = VariableFeatures(OC),
               verbose = TRUE)
OC<- RunPCA(OC, features = VariableFeatures(OC), npcs = 50)
ElbowPlot(OC,ndims = 50)
OC<- RunHarmony(OC, 
                group.by.vars = "datasets", 
                max_iter=30,
                dims.use = 1:50)
OC<- FindNeighbors(OC, reduction = "harmony", dims = 1:50)

########Normalize_scale##############
seu<- subset(seu,Treatment=="Untreated")

HGSOC_macro_FOLR2<- subset(HGSOC_macro,celltype_v4=="Mph_03_FOLR2")

Idents(HGSOC_macro) <- "celltype_v3"
HGSOC_macro_implant_downsample_2000<-subset(HGSOC_macro_implant,downsample=2000)
HGSOC_Platinum<- subset(HGSOC,subset = Platinum != "Unknown")
HGSOC_macro_implant_2000<- NormalizeData(HGSOC_macro_implant_2000,
                                         normalization.method = "LogNormalize",
                                         scale.factor = 10000)
HGSOC_macro_implant_2000<- FindVariableFeatures(HGSOC_macro_implant_2000, 
                                                selection.method = "vst",
                                                nfeatures = 2000)
HGSOC_macro_implant_2000<- ScaleData(HGSOC_macro_implant_2000,vars.to.regress = c("percent.mt", "nCount_RNA"),
                                     features = VariableFeatures(HGSOC_macro_implant_2000),
                                     verbose = TRUE)
HGSOC_macro_implant_2000<- RunPCA(HGSOC_macro_implant_2000, 
                                  features = VariableFeatures(HGSOC_macro_implant_2000),
                                  npcs = 50)
ElbowPlot(HGSOC_macro_implant_2000,ndims = 50)
HGSOC_macro_implant_2000<- RunHarmony(HGSOC_macro_implant_2000, 
                                      group.by.vars = "Datasets", 
                                      max_iter=20,
                                      dims.use = 1:40)
HGSOC_macro_implant_2000<- FindNeighbors(HGSOC_macro_implant_2000,
                                         reduction = "harmony",
                                         dims = 1:40)
# library(future)
# plan("multisession", workers = 16)
#HGSOC_CD8<- FindClusters(HGSOC_CD8, resolution = 0.8,algorithm = 4)
#Small_Macro <- subset(Macro_SPP1_Clean, downsample = 5000)
HGSOC_macro_implant_2000<-RunUMAP(HGSOC_macro_implant_2000,
                                  reduction = "harmony",
                                  dims = 1:40)
macro_col<-c("DC_01_CLEC9A"="#7FABD1",
             "DC_02_CD1C"="#F7AC53",
             "DC_03_LAMP3"="#FFE0E0",
             "DC_04_LILRA4"="#C8DEF9",
             "Mono_01_CD14"="#008B8B",
             "Mono_02_CD16"="#BC8F8F",
             "Mph_01_CCL4"="#4D0085",
             "Mph_02_CSTK"="#C77CFF",
             "Mph_03_FOLR2"="#A47DC0",
             "Mph_04_GPNMB"="#EEB6D4",
             "Mph_05_IL1B"="#651222",
             "Mph_06_ISG15"="#B7B7EB",
             "Mph_07_MARCO"="#FF6A98",
             "Mph_08_MKI67"="#629C35",
             "Mph_09_SLC2A1"="#B6B63D",
             "Mph_10_TREM2"="#FFE494"
             
)
DimPlot(HGSOC_myeloid,group.by = "celltype_v4",label = T,cols=macro_col,
        repel = F,alpha = 0.8,
        pt.size = 1.0,label.size = 3,shuffle = FALSE)
#########################Cellratio#####################
library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
library(Seurat)
library(tidyverse)
library(readr)
library(qs)
library(BiocParallel)
register(MulticoreParam(workers = 8, progressbar = TRUE)) 
HGSOC_meyloid<- subset(HGSOC, celltype_v1=="Myeloid cells")
HGSOC_primary_untreated<- subset(HGSOC_primary_untreated,
                                 subset = Metastasis_model != "Lymph_Metastasis")
#HGSOC<- subset(OC,Histological_type=="HGSOC")
Ratio <-HGSOC_myeloid@meta.data %>% 
  dplyr::count(Metastasis_model,celltype_v4) %>% 
  dplyr::group_by(Metastasis_model) %>% 
  dplyr::mutate(Freq = n/sum(n)*100)

Ratio$Histological_type <- factor(Ratio$Histological_type, 
                                  levels = c("Normal", "LGSOC","HGSOC","OCCC","OEC","MMMT"))
Ratio$Type<- factor(Ratio$Type, levels = c("Normal", "Primary","Metastasis","Relapse"))
Ratio$Site_v3<- factor(Ratio$Site_v3, 
                       levels = c("Viscera","Omentum","Peritoneum","Lymph_Node","Adnexa"))
Ratio$Treatment_v2<- factor(Ratio$Treatment_v2, 
                            levels = c("Treatment_naive", "Chemotherapy","PARPi","Chemo_PARPi"))
Ratio$Stage_v2<- factor(Ratio$Stage_v2, 
                        levels = c("Stage_I", "Stage_II","Stage_III","Stage_IV"))
Ratio$BRCA_v2<- factor(Ratio$BRCA_v2, 
                       levels = c("BRCA_WT","BRCA_Mut"))
Ratio$Platinum<- factor(Ratio$Platinum, 
                        levels = c("Sensitive","Resistant"))
Ratio$HRD<- factor(Ratio$HRD, 
                   levels = c("HRD","HRP"))
Ratio$Metastasis_model<- factor(Ratio$Metastasis_model, 
                                levels = c("Primary","Implant_Metastasis","Lymph_Metastasis","Hema_Metastasis"))

Ratio$celltype_v2 <- factor(Ratio$celltype_v2, levels = c(
  "B cells","Plasma cells","CD4+ Tcells","CD8+ Tcells", "NK cells","ILCs",
  "DCs","pDCs","Monocytes","Macrophages", "Mast cells",
  "Endothelial cells", "Fibroblasts", "Pericytes","SMCs","Epithelial cells"))
Ratio$celltype_v1 <- factor(Ratio$celltype_v1, levels = c(
  "B cells","NK/T cells","Myeloid cells", "Mast cells",
  "Endothelial cells", "Stromal cells","Epithelial cells"))

cell_col<-c("B cells"="#B383B9",
            #"Plasma cells"="#6CB8D2",
            "CD4+ Tcells"="#D2EBC8",
            "CD8+ Tcells"="#EE934E",
            "NK cells"="#FCED82",
            "DCs"="#BBDD78",
            "Macrophages"="#AECDE1",
            "Mast cells"="#8C564B",
            "Monocytes"="#651222",
            #"Neutrophils"="#C6307C",
            "Endothelial cells"="#D62728",
            "Fibroblasts"="#CB95BB",
            "Pericytes"="#479D8B",
            #"SMCs"="#8FA4AE",
            "ILCs"="#415284",
            "Epithelial cells"="#9467BD"
            
)

metastasis_col<-c("Implant_Metastasis"="#00A08A",
                  "Primary"="#D51F26",
                  "Hema_Metastasis"="#F98400",
                  "Lymph_Metastasis"="#F2AD00"
)
celltypev1_col<-c(
  "B cells"="#B383B9",
  "NK/T cells"="#1F77B4",
  "Myeloid cells"="#D52728",
  "Mast cells" ="#8C564B",
  "Endothelial cells"="#E377C2",
  "Stromal cells"="#52AADC",
  "Epithelial cells"="#B7B7EB"
)
ggplot(Ratio, aes(x = Freq,y =Metastasis_model, fill = celltype_v4))+
  geom_col()+
  theme_classic()+
  scale_fill_manual(values = c("DC_01_CLEC9A"="#7FABD1",
                               "DC_02_CD1C"="#F7AC53",
                               "DC_03_LAMP3"="#FFE0E0",
                               "DC_04_LILRA4"="#C8DEF9",
                               "Mono_01_CD14"="#008B8B",
                               "Mono_02_CD16"="#BC8F8F",
                               "Mph_01_CCL4"="#4D0085",
                               "Mph_02_CSTK"="#C77CFF",
                               "Mph_03_FOLR2"="#A47DC0",
                               "Mph_04_GPNMB"="#EEB6D4",
                               "Mph_05_IL1B"="#651222",
                               "Mph_06_ISG15"="#B7B7EB",
                               "Mph_07_MARCO"="#FF6A98",
                               "Mph_08_MKI67"="#629C35",
                               "Mph_09_SLC2A1"="#B6B63D",
                               "Mph_10_TREM2"="#FFE494"
                               
  ))+coord_flip()
DimPlot(HGSOC,group.by = "celltype_v1",label = T,cols=celltypev1_col,
        repel = F,alpha = 0.5,
        pt.size = 1,label.size = 3,shuffle = FALSE)

FeaturePlot(HGSOC_CD8,features = c('Cytotoxicity_score_Ucell'),
            pt.size = 1,reduction = "umap",
            cols = c("navy","white","firebrick3"))
Idents(HGSOC) <- "celltype_v2"
markers<-c('CTSC','BLVRB','PLD3','CD163','CSF1R','MRC1','CD86','CD80')
my_levels <- c( "B cells","CD4+ Tcells","CD8+ Tcells", "NK cells",
                "DCs","Monocytes","Macrophages", "Mast cells",
                "Endothelial cells", "Fibroblasts", "Pericytes","SMCs","Epithelial cells")
HGSOC@active.ident <- factor(HGSOC@active.ident, levels = my_levels)
DotPlot(HGSOC, features = markers, cols = "RdYlBu") + 
  coord_flip() +
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  # 因为已经 coord_flip 了，原本的 RotatedAxis() 可能会干扰新的 X 轴，建议在 theme 中手动控制
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", size = 1),
    panel.grid.major.x = element_line(color = "grey90"),
    panel.grid.major.y = element_line(color = "grey90"),
    axis.title = element_blank(),
    # 调整现在的 X 轴（细胞类型）文字
    axis.text.x = element_text(size = 10, color = "black", angle = 45, hjust = 1), 
    # 调整现在的 Y 轴（基因名）文字
    axis.text.y = element_text(size = 10, color = "black")
  )
##########Roe##############
Roe <- calTissueDist(metadata,
                     byPatient = F,
                     colname.cluster = "celltype_v4",
                     #colname.patient = "tumor_type",
                     colname.tissue = "Metastasis_model",
                     method = "chisq", 
                     min.rowSum = 0) 


Roe <- na.omit(Roe)
my_palette<-colorRampPalette(c("#313695", "#4575B4", "#74ADD1", 
                               "#ABD9E9", "#FFFFBF", 
                               "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"))(100)

# 设置以1为中心的对称断点
max_abs_deviation<-max(abs(Roe-1),na.rm =TRUE)
breaks<-seq(1-max_abs_deviation,1+max_abs_deviation,
            length.out =101)

# 定义Ro/e分级标准，生成与Roe同维度的标注矩阵（关键步骤）
# 根据Ro/e值替换为对应符号
anno_matrix<-ifelse(
  Roe>1,"+++",
  ifelse(Roe>0.8&Roe<=1,"++",
         ifelse(Roe>0.2&Roe<=0.8,"+",
                ifelse(Roe>0&Roe<=0.2,"+/−","−")))
)

# 显示加减号的热图：
desired_row_order <- c("B cells","NK/T cells",
                       "Myeloid cells","Mast cells",
                       "Endothelial cells","Stromal cells","Epithelial cells")
desired_row_order <- c("B cells","CD4+ Tcells","CD8+ Tcells","NK cells",
                       "DCs","pDCs","Monocytes","Macrophages","Mast cells",
                       "Endothelial cells","Fibroblasts","Pericytes","SMCs","Epithelial cells")
desired_col_order <- c("Treatment_naive", "Chemotherapy", "PARPi", "Chemo_PARPi") 
Roe_reordered <- Roe[desired_row_order, desired_col_order,drop = FALSE]
pheatmap(Roe,
         cluster_cols = FALSE,
         cluster_rows = FALSE,
         color =my_palette,
         breaks =breaks,legend_breaks =c(-4,-2,0,1,2,4,6),#c(fivenum(Roe),1)
         display_numbers =anno_matrix # 传递标注矩阵，显示符号而非数值 
)


#转成数据框
Roe <- as.data.frame(Roe)
Roe <- na.omit(Roe)
#这是一个长数据，不妨直接使用ggplot2绘制热图
colnames(Roe) <- c('celltype','group','value')
#根据原文，把数值上限定为2
Roe$value = as.numeric(as.character(Roe$value))
Roe$value <- pmin(pmax(Roe$value, 0), 3)
Roe$value[Roe$value ==0] = 0
#保留两位小数
Roe$value = round(Roe$value, 2)
#调整一下顺序
Roe$group <- as.character(Roe$group)
dput(unique(Roe$celltype))
Roe$group <- factor(Roe$group, levels= c("Primary", "Implant_Metastasis", "Lymph_Metastasis", "Hema_Metastasis"))
Roe$celltype <- factor(Roe$celltype, levels= c("Epithelial cells", "SMCs","Pericytes","Fibroblasts", "Endothelial cells",
                                               "Mast cells","Neutrophils","Macrophages","Monocytes","pDCs","DCs","ILCs",
                                               "NK cells","CD8+ Tcells","CD4+ Tcells","Plasma cells","B cells"))
Roe$celltype <- factor(Roe$celltype, levels= c("Epithelial cells", "Stromal cells", "Endothelial cells",
                                               "Mast cells","Myeloid cells","NK/T cells","B cells"))


Roe$celltype <- factor(Roe$celltype, levels= c("Mph_10_TREM2","Mph_09_SLC2A1","Mph_08_MKI67","Mph_07_MARCO",
                                               "Mph_06_ISG15","Mph_05_IL1B","Mph_04_GPNMB","Mph_03_FOLR2",
                                               "Mph_02_CSTK","Mph_01_CCL4", "Mono_02_CD16", "Mono_01_CD14",
                                               "DC_04_LILRA4","DC_03_LAMP3","DC_02_CD1C","DC_01_CLEC9A"))
cc = colorRampPalette((brewer.pal(n = 7,"OrRd")))  
#使用ggplot2绘图
ggplot(Roe, aes(group, celltype)) + 
  geom_tile(aes(fill = value, fill = value),size=0.5,color = 'black') +
  scale_fill_gradient2(low = "white", high = cc(100)[60]) +
  scale_y_discrete(position = "right") +
  geom_text(aes(label=value),col ="black",size = 3) +
  theme(axis.title = element_blank(), 
        axis.ticks = element_blank(),
        axis.text.x = element_text(size = 12,angle = 45, hjust = 1,color = 'black'), 
        axis.text.y = element_text(size = 12,color = 'black')) +
  labs(fill =paste0("Ro/e "))

# 1. 统计细胞数量（假设你的 metadata 已经去除了 "Unknown" 或者你不想让它们参与检验）
# 如果含有 Unknown，建议先过滤： metadata %>% filter(Cytotoxicity_group != "Unknown")
count_df <- metadata %>%
  group_by(Cytotoxicity_group, Metastasis_model) %>%
  summarise(Count = n(), .groups = "drop")

# 2. 转换为宽格式
wide_df <- count_df %>%
  pivot_wider(names_from = Cytotoxicity_group, values_from = Count, values_fill = 0)

# 3. 修复版的 logFC 和 Fisher 检验
wide_df <- wide_df %>%
  mutate(
    Total_High = sum(High),
    Total_Low = sum(Low),
    # 修复：分母改为 Low / Total_Low
    logFC = log2((High / Total_High + 1e-5) / (Low / Total_Low + 1e-5))
  ) %>%
  rowwise() %>%
  mutate(
    p_value = fisher.test(matrix(c(High, Total_High - High,
                                   Low, Total_Low - Low), nrow = 2))$p.value
  ) %>%
  ungroup() %>%
  mutate(adj_p = p.adjust(p_value, method = "BH"))

# 4. 修复版的可视化数据准备：处理 Inf
data <- wide_df %>%
  mutate(
    # 防止 p_value 为绝对的 0 导致 -log10 出现 Inf
    p_value = ifelse(p_value == 0, 1e-300, p_value),
    Neglog10P = -log10(p_value)
  )

# 查看修复后的数据结构
print(head(data))

# 5. 绘制点图 (类似火山图)
p <- ggplot(data, aes(x = logFC, y = Neglog10P, color = Metastasis_model, label = Metastasis_model)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", linewidth = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.5) +
  # 调整了 text 的位置，防止和点重叠
  geom_text(size = 4, vjust = -1.5, check_overlap = TRUE, fontface = "bold") +
  scale_color_manual(values = c("Implant_Metastasis" = "#00A08A",
                                "Primary" = "#D51F26",
                                "Hema_Metastasis" = "#F98400",
                                "Lymph_Metastasis" = "#F2AD00")) +
  # 限制 Y 轴上限，防止极小的 p_value 把图表拉得太长（可选，根据出图效果决定）
  # scale_y_continuous(limits = c(0, 320)) + 
  labs(
    title = "HGSOC CD8 Cytotoxicity High vs Low across Metastasis Models",
    x = "log2 Fold Change (Enrichment of High vs Low)",
    y = "-log10(P-value)",
    color = "Metastasis Model"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right",
    legend.text = element_text(size = 10)
  )

print(p)
########circle plot#############
df_mean<- read.csv('OC_nonepi_celltype_v3_mean.csv',header=T,row.names=1)
#树状聚类
library(dplyr)
library(dendextend)
hc<- as.dist((1- cor(t(df_mean))) /2) %>% # dist(ave_exp)可以直接使用ave_exp，这里用的是先计算得到了相关性矩阵，然后将相关系数转换为距离矩阵。
  hclust(method ="ward.D") %>%
  as.dendrogram() %>%
  set("labels_cex",0.5)
#plot环形聚类树图
circlize_dendrogram(hc,
                    labels_track_height=0.6,
                    dend_track_height=0.2)
prefixes <- gsub("_.*$", "", rownames(df_mean)) 
#映射颜色
cell_color <- c("B"='#B383B9',
                "S"='#9e9ac8',
                "Mast"="#8C564B",
                "Mph"='#96daf7',
                #"Neu"="#C6307C",
                "DC"="#BBDD78",
                "CD4"='#D2EBC8',
                "CD8"='#EE934E',
                "NK"='#35978f',
                "ILC"="#35978f")
cell_colors <- cell_color[prefixes]
cell_colors[is.na(cell_colors)] <-"gray"# 默认颜色
cell_colors <-as.data.frame(cell_colors)

cell_colors$celltypes<- rownames(df_mean)
rownames(cell_colors) <- rownames(df_mean)
cell_colors <- cell_colors[rownames(df_mean)[order.dendrogram(hc)],]
labels_colors(hc) <- cell_colors$cell_colors
#plot环形聚类树图,保存为pdf，设置长宽
pdf("cluster_tree_circle.pdf", width =6, height =6)
circlize_dendrogram(hc,
                    labels_track_height=0.6,#标签（labels）所在圆环的高度
                    dend_track_height=0.2)#聚类树高度
dev.off()








#############NF-kB###############
cd_features<-list(c('ABCA1',	'ACKR3',	'AREG',	'ATF3',	'ATP2B1',	'B4GALT1',	'B4GALT5',	'BCL2A1',	'BCL3',	'BCL6',	'BHLHE40',	'BIRC2',	'BIRC3',	'BMP2',	'BTG1',	'BTG2',	'BTG3',	'CCL2',	'CCL20',	'CCL4',	'CCL5',	'CCN1',	'CCND1',	'CCNL1',	'CCRL2',	'CD44',	'CD69',	'CD80',	'CD83',	'CDKN1A',	'CEBPB',	'CEBPD',	'CFLAR',	'CLCF1',	'CSF1',	'CSF2',	'CXCL1',	'CXCL10',	'CXCL11',	'CXCL2',	'CXCL3',	'CXCL6',	'DDX58',	'DENND5A',	'DNAJB4',	'DRAM1',	'DUSP1',	'DUSP2',	'DUSP4',
                    'DUSP5',	'EDN1',	'EFNA1',	'EGR1',	'EGR2',	'EGR3',	'EHD1',	'EIF1',	'ETS2',	'F2RL1',
                    'F3',	'FJX1',	'FOS',	'FOSB',	'FOSL1',	'FOSL2',	'FUT4',	'G0S2',	'GADD45A',	'GADD45B',	'GCH1',	'GEM',	'GFPT2',	'GPR183',	'HBEGF',	'HES1',	'ICAM1',	'ICOSLG',	'ID2',	'IER2',	'IER3',	'IER5',	'IFIH1',	'IFIT2',	'IFNGR2',	'IL12B',	'IL15RA',	'IL18',	'IL1A',	'IL1B',	'IL23A',	'IL6',	'IL6ST',	'IL7R',	'INHBA',	'IRF1',	'IRS2',	'JAG1',	'JUN',	
                    'JUNB',	'KDM6B',	'KLF10',	'KLF2',	'KLF4',	'KLF6',	'KLF9',	'KYNU',	'LAMB3',	'LDLR',	'LIF',	'LITAF',	'MAFF',	'MAP2K3',	'MAP3K8',	'MARCKS',	'MCL1',	'MSC',	'MXD1',	'MYC',	'NAMPT',	'NFAT5',	'NFE2L2',	'NFIL3',	'NFKB1',	'NFKB2',	'NFKBIA',	
                    'NFKBIE',	'NINJ1',	'NR4A1',	'NR4A2',	'NR4A3',	'OLR1',	'PANX1',	'PDE4B',	'PDLIM5',	'PER1',	'PFKFB3',	'PHLDA1',	'PHLDA2',	'PLAU',	'PLAUR',	'PLEK',	'PLK2',	'PLPP3',	'PMEPA1',	'PNRC1',	'PPP1R15A',	'PTGER4',	'PTGS2',	'PTPRE',	'PTX3',	'RCAN1',	'REL',	'RELA',	'RELB',	'RHOB',	'RIPK2',	
                    'RNF19B',	'SAT1',	'SDC4',	'SERPINB2',	'SERPINB8',	'SERPINE1',	'SGK1',	'SIK1',	'SLC16A6',	'SLC2A3',	'SLC2A6',	'SMAD3',	'SNN',	'SOCS3',	'SOD2',	'SPHK1',	'SPSB1',
                    'SQSTM1',	'STAT5A',	'TANK',	'TAP1',	'TGIF1',	'TIPARP',	'TLR2',	'TNC',	'TNF',	'TNFAIP2',	'TNFAIP3',	'TNFAIP6',	'TNFAIP8',	'TNFRSF9',	'TNFSF9',	'TNIP1',	'TNIP2',	'TRAF1',	
                    'TRIB1',	'TRIP10',	'TSC22D1',	'TUBB2A',	'VEGFA',	'YRDC',	'ZBTB10',	'ZC3H12A',	'ZFP36'
                    
))

HGSOC_macro<- AddModuleScore_UCell(HGSOC_macro, features=cd_features)
colnames(HGSOC_macro@meta.data)
colnames(HGSOC_macro@meta.data)[45] <-"NF_kB_Ucell_Score"

VlnPlot(HGSOC_macro_WCGNA_process,features = 'PI3K_Akt_mTOR_Ucell_Score',cols = cell_col,
        pt.size = 0, adjust = 2,group.by = "celltype_v2")+NoLegend()




###############DEGs#####################
HGSOC_CD8_top25_low25<- subset(HGSOC_CD8_top25_low25,subset = MWS_quartile != "Q3_High")
Idents(HGSOC_CD8_top25_low25)<-"MWS_quartile"
diff <- FindMarkers(HGSOC_CD8_top25_low25, ident.1 = "Q4_Highest", ident.2 = "Q1_Lowest",
                    group.by = "MWS_quartile",
                    logfc.threshold = 0.25,
                    min.pct = 0.25)
all.makers <- FindMarkers(HGSOC_CD8_top25_low25, ident.1 = "Q4_Highest", ident.2 = "Q1_Lowest",
                          group.by = "MWS_quartile",
                          logfc.threshold = 0,
                          min.pct = 0)
Idents(HGSOC_myeloid)<-"celltype_v4"
all.markers  <- FindAllMarkers(HGSOC_myeloid, 
                               only.pos = T, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.25)

#############enrichment in metastasis model################
library(Seurat)
library(clusterProfiler)
library(dplyr)
library(ggplot2)
HGSOC_primary_tumor<- subset(HGSOC_primary,
                             Histological_type_v2=="Malignant")
Idents(HGSOC_primary_tumor)<-"celltype_v2"
all.markers  <- FindAllMarkers(HGSOC_primary_tumor, 
                               only.pos = T, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.25)
#富集分析,我们这里就以KEGG为例子
group <- data.frame(gene=all.markers$gene,group=all.markers$cluster)#分组情况
#gene转化为ID
Gene_ID <- bitr(all.markers$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
#构建文件并分析
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')
diff_BP <- compareCluster(ENTREZID ~ group,
                          data = data,
                          fun = "enrichGO",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05,
                          OrgDb = "org.Hs.eg.db",  # 用引号括起来
                          ont = "BP")

#将gene ID转化为gene symbol
diff_BP= setReadable(diff_BP,OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
#获取富集分析表格文件
diff_BP<- diff_BP@compareClusterResult
########fGSEA##############
library(dplyr)
library(Seurat)
library(clusterProfiler)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(fgsea)
library(msigdbr)
library(circlize) # 用于颜色映射
library(tibble)
library(ComplexHeatmap)
# 1. 重新提取并严格清洗数据
gene_list <- all.markers %>%
  mutate(gene = rownames(all.markers)) %>% 
  filter(is.finite(avg_log2FC)) %>%  # 【关键修复】：只保留有限的实数，自动剔除 NA, Inf, -Inf
  arrange(desc(avg_log2FC))          # 按 Log2FC 降序排列
# 2. 如果存在重复基因名，保留 Log2FC 绝对值最大的那个（保险起见）
gene_list <- gene_list %>% 
  distinct(gene, .keep_all = TRUE)
# 3. 重新构建 ranked_genes 向量
ranked_genes <- gene_list$avg_log2FC
names(ranked_genes) <- gene_list$gene
# 你可以运行 summary(ranked_genes) 检查一下，确认没有 Inf 或 NA 了
summary(ranked_genes)
# 2. 获取人类 (Homo sapiens) 的 Hallmark 基因集 (Category 为 "H")
# 这一步会生成之前报错找不到的 'hallmark_t2g' 对象
hallmark_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)
gobp_t2g <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>% 
  dplyr::select(gs_name, gene_symbol)
kegg_t2g <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>% 
  dplyr::select(gs_name, gene_symbol)
gsea_res <- GSEA(geneList = ranked_genes, 
                 TERM2GENE = kegg_t2g, 
                 pvalueCutoff = 1,
                 pAdjustMethod = "BH",
                 verbose = FALSE)
# 5. 查看结果
head(gsea_res)
gsea_df <- as.data.frame(gsea_reactome_res)
# 2. 按照标准化富集分数 (NES) 排序
# NES > 0 表示在 High 组富集，NES < 0 表示在 Low 组富集
gsea_df <- gsea_df  %>%
  arrange(desc(NES))
#############survival#############
library(survival)
library(survminer)
TCGA<- read.table("survival_analysis.txt",header = T,sep = "\t")
# 假设你的数据已经合并为 survival_data，包含生存信息和4个基因的表达量
genes <- c("CTSC", "BLVRB", "PLD3")
# 构建多因素 Cox 回归模型
res.cox <- coxph(Surv(OS.time, OS) ~ CTSC + BLVRB + PLD3, data = TCGA)
# 提取回归系数 (beta)
coefs <- coefficients(res.cox)
print(coefs) # 这就是每个基因对应的权重
TCGA$risk_score <- as.numeric(predict(res.cox, type = "lp",newdata = TCGA))
# 根据中位数将患者分为高低风险组
median_score <- median(TCGA$risk_score)
TCGA$risk_group <- ifelse(TCGA$risk_score > median_score, "High", "Low")

# 绘制 KM 曲线
survival_data<- read.table("survival_analysis.txt",header = T,sep = "\t")
#########中位数#######
median_score <- median(survival_data$Mph_05_IL1B)
survival_data$risk_group <- ifelse(survival_data$Mph_05_IL1B > median_score, "High", "Low")
############最佳cut off############
# 1. 自动寻找最佳切割点
res.cut <- surv_cutpoint(survival_data, time = "OS.time", 
                         event = "OS",variables = "B05_top100")
# 查看找到的最佳 cutoff 值
summary(res.cut)
# 2. 根据最佳 cutoff 对数据进行分类
res.cat <- surv_categorize(res.cut)
survival_data$risk_group <- res.cat$B05_top100

fit <- survfit(Surv(OS.time, OS) ~ risk_group, data = survival_data)
ggsurvplot(fit, data = survival_data, 
           pval = TRUE,             # 显示 P 值
           conf.int = F,        # 显示置信区间
           risk.table = TRUE,       # 显示风险表  
           palette = c("#E41A1C", "#377EB8"), # 红蓝配色
           title = "GSE140082_OS_CM05_top100_cutoff_analysis")

###############irGSEA###################
library(irGSEA)
library(SeuratData)
library(Seurat)
library(SeuratObject)
library(tidyverse)
library(patchwork)
library(dplyr)
my_gene_sets<-list(Glycolysis=c('ABCB6',	'ADORA2B',	'AGL',	'AGRN',	'AK3',	'AK4',	'AKR1A1',	'ALDH7A1',	'ALDH9A1',	'ALDOA',	'ALDOB',	'ALG1',	'ANG',	'ANGPTL4',	'ANKZF1',	'ARPP19',	'ARTN',	'AURKA',	'B3GALT6',	'B3GAT1',	'B3GAT3',	'B3GNT3',	'B4GALT1',	'B4GALT2',	'B4GALT4',	'B4GALT7',	'BIK',	'BPNT1',	'CACNA1H',	'CAPN5',	'CASP6',	'CD44',	'CDK1',	'CENPA',	'CHPF',	'CHPF2',	'CHST1',	'CHST12',	'CHST2',	'CHST4',	'CHST6',	'CITED2',	'CLDN3',	'CLDN9',	'CLN6',	'COG2',	'COL5A1',	'COPB2',	'CTH',	'CXCR4',	'CYB5A',	'DCN',	'DDIT4',	'DEPDC1',	'DLD',	'DPYSL4',	'DSC2',	
                                'ECD',	'EFNA3',	'EGFR',	'EGLN3',	'ELF3',	'ENO1',	'ENO2',	'ERO1A',	'EXT1',	
                                'EXT2',	'FAM162A',	'FBP2',	'FKBP4',	'FUT8',	'G6PD',	'GAL3ST1',	'GALE',	'GALK1',	'GALK2',	'GAPDHS',	'GCLC',	'GFPT1',	'GFUS',	'GLCE',	'GLRX',	'GMPPA',	'GMPPB',	'GNE',	'GNPDA1',	'GOT1',	'GOT2',	'GPC1',	'GPC3',	'GPC4',	'GPR87',	'GUSB',	'GYS1',	'GYS2',	'HAX1',	'HDLBP',	'HK2',	'HMMR',	'HOMER1',	'HS2ST1',	'HS6ST2',	'HSPA5',	'IDH1',	'IDUA',	'IER3',	'IGFBP3',	
                                'IL13RA1',	'IRS2',	'ISG20',	'KDELR3',	'KIF20A',	'KIF2A',	'LCT',	'LDHA',	'LDHC',	'LHPP',	'LHX9',	'MDH1',	'MDH2',	'ME1',	'ME2',	'MED24',	'MERTK',	'MET',	'MIF',	'MIOX',	'MPI',	'MXI1',	'NANP',	'NASP',	'NDST3',	'NDUFV3',	'NOL3',	'NSDHL',	'NT5E',	'P4HA1',	'P4HA2',	'PAM',	'PAXIP1',
                                'PC',	'PDK3',	'PFKFB1',	'PFKP',	'PGAM1',	'PGAM2',	'PGK1',	'PGLS',	'PGM2',	'PHKA2',	'PKM',	'PKP2',	'PLOD1',	'PLOD2',	'PMM2',	'POLR3K',	'PPFIA4',	'PPIA',	'PPP2CB',	'PRPS1',	'PSMC4',	'PYGB',	'PYGL',	'QSOX1',	'RARS1',	'RBCK1',	'RPE',	'RRAGD',	'SAP30',	'SDC1',	'SDC2',	'SDC3',	'SDHC',	'SLC16A3'),
                   
                   Oxdidative_phosphorylation=c('ABCB7',	'ACAA1',	'ACAA2',	'ACADM',	'ACADSB',	'ACADVL',	'ACAT1',	'ACO2',	'AFG3L2',	'AIFM1',	'ALAS1',	'ALDH6A1',	'ATP1B1',	'ATP5F1A',	'ATP5F1B',	'ATP5F1C',	'ATP5F1D',	'ATP5F1E',	'ATP5MC1',	'ATP5MC2',	'ATP5MC3',	'ATP5ME',	'ATP5MF',	'ATP5MG',	'ATP5PB',	'ATP5PD',	'ATP5PF',	'ATP5PO',	'ATP6AP1',	'ATP6V0B',	'ATP6V0C',	'ATP6V0E1',	'ATP6V1C1',	'ATP6V1D',	'ATP6V1E1',	'ATP6V1F',	'ATP6V1G1',	'ATP6V1H',	'BAX',	'BCKDHA',	'BDH2',	'CASP7',	'COX10',	'COX11',	'COX15',	'COX17',	'COX4I1',	'COX5A',	'COX5B',	'COX6A1',	'COX6B1',	'COX6C',	'COX7A2',	'COX7A2L',	'COX7B',	'COX7C',	'COX8A',	'CPT1A',	'CS',	'CYB5A',	'CYB5R3',	'CYC1',	'CYCS',	'DECR1',	'DLAT',	'DLD',	'DLST',	'ECH1',	'ECHS1',	'ECI1',	'ETFA',	'ETFB',	'ETFDH',	'FDX1',	'FH',
                                                'FXN',	'GLUD1',	'GOT2',	'GPI',	'GPX4',	'GRPEL1',	'HADHA',	'HADHB',	'HCCS',	'HSD17B10',	'HSPA9',	'HTRA2',	'IDH1',	'IDH2',	'IDH3A',	'IDH3B',	'IDH3G',	'IMMT',	'ISCA1',	'ISCU',	'LDHA',	'LDHB',	'LRPPRC',	'MAOB',	'MDH1',	'MDH2',	'MFN2',	'MGST3',	'MPC1',	'MRPL11',	'MRPL15',	'MRPL34',	'MRPL35',	'MRPS11',	'MRPS12',	'MRPS15',	'MRPS22',	'MRPS30',	'MTRF1',	'MTRR',	'MTX2',	'NDUFA1',	'NDUFA2',	'NDUFA3',	'NDUFA4',	'NDUFA5',	'NDUFA6',	
                                                'NDUFA7',	'NDUFA8',	'NDUFA9',	'NDUFAB1',	'NDUFB1',	'NDUFB2',	'NDUFB3',	'NDUFB4',	'NDUFB5',	'NDUFB6',	'NDUFB7',	'NDUFB8',	'NDUFC1',	'NDUFC2',	'NDUFS1',	'NDUFS2',	'NDUFS3',	'NDUFS4',	'NDUFS6',	'NDUFS7',	'NDUFS8',	'NDUFV1',	'NDUFV2',	'NNT',	'NQO2',	'OAT',	'OGDH',	'OPA1',	'OXA1L',	'PDHA1',	'PDHB',	'PDHX',	'PDK4',	'PDP1',	'PHB2',	'PHYH',	'PMPCA',	'POLR2F',	'POR',	'PRDX3',
                                                'RETSAT',	'RHOT1',	'RHOT2',	'SDHA',	'SDHB',	'SDHC',	'SDHD',	'SLC25A11',	'SLC25A12',	'SLC25A20',	'SLC25A3',	'SLC25A4',	'SLC25A5',	'SLC25A6',	'SUCLA2',	'SUCLG1',	'SUPV3L1',	'SURF1',	'TCIRG1',	'TIMM10',	'TIMM13',	'TIMM17A',	'TIMM50',	'TIMM8B',	'TIMM9',	'TOMM22',	'TOMM70',	'UQCR10',	'UQCR11',	'UQCRB',	'UQCRC1',	'UQCRC2',	'UQCRFS1',	'UQCRH',	'UQCRQ',	'VDAC1',	'VDAC2',	'VDAC3'
                   ),
                   Lactate_metabolic_process=c('ACTN3',	'D2HGDH',	'GATD1',	'HAGH',	'HIF1A',	'LDHA',	
                                               'LDHAL6A',	'LDHAL6B',	'LDHB',	'LDHC',	'LDHD',	'MIR210',	'MRS2',	'MTCH2',
                                               'PARK7',	'PER2',	'PFKFB2',	'PNKD',	'TIGAR'
                   ),
                   TCA=c('ACLY',	'ACO1',	'ACO2',	'CS',	'DLAT',	'DLD',	'DLST',	'FH',	'IDH1',	'IDH2',	'IDH3A',	'IDH3B',	'IDH3G',	'MDH1',	'MDH2',	'OGDH',	'OGDHL',	'PC',	'PCK1',	'PCK2',	'PDHA1',	'PDHA2',	'PDHB',	'SDHA',
                         'SDHB',	'SDHC',	'SDHCP5',	'SDHD',	'SUCLA2',	'SUCLG1',	'SUCLG2',	'SUCLG2P2'
                   ),
                   Fatty_acid_biosynthetic_process=c('ABCD1',	'ABCD2',	'ABCD3',	'ABHD1',	'ABHD2',	'ABHD3',	'ACACA',	'ACACB',	'ACADL',	'ACADVL',	'ACLY',	'ACOT4',	'ACOT7',	'ACOT8',	'ACOX1',	'ACSBG1',	'ACSBG2',	'ACSF3',	'ACSL1',	'ACSL4',	'ACSM1',	'ACSM2A',	'ACSM2B',	'ACSM3',	'ACSM4',	'ACSM5',	'ACSM6',	'ACSS1',	'ACSS2',	'AKR1C3',	'ALOX12',	'ALOX12B',	'ALOX15',	'ALOX15B',	'ALOX5',	'ALOXE3',	'ANGPTL4',	'APOA4',	'APOA5',	'APOC1',	'APOC2',	'APOC3',	'ARMC5',	'ASAH2',	'AVP',	'AVPR1A',	'BRCA1',	'CBR1',	'CBR4',	'CD74',	'CEACAM1',	'COP1',	'CTHRC1',	'CYP1A1',	'CYP1A2',	'CYP2C8',	
                                                     'CYP2C9',	'CYP2D6',	'CYP2E1',	'CYP3A4',	'CYP7A1',	'DAGLB',	'DCAF5',	'DECR2',	'DEGS1',	'EDN1',	'EDN2',	'EHHADH',	'EIF6',	'ELOVL1',	'ELOVL2',	'ELOVL3',	'ELOVL4',	'ELOVL5',	'ELOVL6',	'ELOVL7',	'ERLIN1',	'ERLIN2',	'FA2H',	'FABP1',	'FABP5',	'FADS1',	'FADS2',	'FADS2B',	'FADS3',	'FADS6',	'FASN',	'GIP',	'GPIHBP1',	'GPX4',	'GSTM1',	'GSTM2',	'GSTM4',	'GSTP1',	'HACD1',	'HACD2',	'HACD3',	'HACD4',	'HPGDS',	'HSD17B12',	'HSD17B4',	'HSD17B8',	'HTD2',	'IL1B',	
                                                     'INSIG1',	'INSIG2',	'KAT2B',	'KIF12',	'KLHL25',	'LIAS',	'LIPC',	'LIPG',	'LPGAT1',	'LPL',	'LTC4S',	'MCAT',	'MECR',	'MGLL',	'MID1IP1',	'MIF',	'MIR132',	'MIR182',	'MIR185',	'MIR204',	'MIR30C1',	'MIR33A',	'MIR342',	'MIR548P',	'MIR766',	'MIR96',	'MLXIPL',	'MLYCD',	'NDUFAB1',	'NME1',	'NME2',	'NR1H2',	'NR1H3',	'OLAH',	'OXSM',	'PDK4',	'PECR',	'PIBF1',	'PLA2G10',	'PLA2G1B',	'PLA2G3',	'PLA2G4A',	'PLA2G4F',	'PLAA',	'PLP1',	'PNLIP',	'PNLIPRP1',	'PNLIPRP2',	'PNLIPRP3',	'PNPLA8',	'PRKAA1',	
                                                     'PRKAA2',	'PRKAB1',	'PRKAB2',	'PRKAG1',	'PRKAG2',	'PRKAG3',	'PRXL2B',	'PTGDS',	'PTGES',	'PTGES2',	'PTGES3',	'PTGIS',	'PTGS1',	'PTGS2',	'QKI',	'SCAP',	'SCD',	'SCD5',	'SCP2',	'SIGMAR1',	'SIRT1',	'SIRT2',	'SLC45A3',	'TBXAS1',	'TECR',	'TECRL',	'TMEM135',	'TRIB3',	'UBR4',	'WDTC1',	'XBP1'
                   ),
                   Fatty_acid_metabolism=c('ABCC1',	'ABCD1',	'ACAA1',	'ACAA2',	'ACACA',	'ACACB',	'ACAD10',	'ACAD11',	'ACADL',	'ACADM',	'ACADS',	'ACADVL',	'ACBD4',	'ACBD5',	'ACBD6',	'ACBD7',	'ACLY',	'ACOT1',	'ACOT11',	'ACOT12',	'ACOT13',	'ACOT2',	'ACOT4',	'ACOT7',	'ACOT8',	'ACOT9',	'ACOX1',	'ACOX2',	'ACOX3',	'ACOXL',	'ACSBG1',	'ACSBG2',	'ACSF2',	'ACSF3',	'ACSL1',	'ACSL3',	'ACSL4',	'ACSL5',	'ACSL6',	'ACSM3',	'ACSM6',	'AKR1C3',	'ALDH3A2',	'ALOX12',	'ALOX12B',	'ALOX15',	'ALOX15B',	'ALOX5',	'ALOX5AP',	'ALOXE3',	'AMACR',	'AWAT1',	'CBR1',	'CBR4',	'CPT1A',	'CPT1B',	'CPT2',	'CRAT',	'CROT',	'CYP1A1',	'CYP1A2',	'CYP1B1',	'CYP2C19',	'CYP2C8',	'CYP2C9',	'CYP2J2',	'CYP2U1',	'CYP4A11',	'CYP4A22',	'CYP4B1',	'CYP4F11',	'CYP4F2',	'CYP4F22',	'CYP4F3',	'CYP4F8',	'CYP8B1',	'DBI',
                                           'DECR1',	'DECR2',	'DPEP1',	'DPEP2',	'ECHS1',	'ECI1',	'ECI2',	'EHHADH',	'ELOVL1',	'ELOVL2',	'ELOVL3',	'ELOVL4',	'ELOVL5',	'ELOVL6',	'ELOVL7',	'EPHX2',	'FAAH',	'FAAH2',	'FADS1',	'FADS2',	'FASN',	'GGT1',	'GGT5',	'GPX1',	'GPX2',	'GPX4',	'HACD1',	'HACD2',	'HACD3',	'HACD4',	'HACL1',	'HADH',	'HADHA',	'HADHB',	'HAO2',	'HPGD',	'HPGDS',	'HSD17B12',	'HSD17B3',	'HSD17B4',	'HSD17B8',	'HTD2',	'LTA4H',	'LTC4S',	'MAPKAPK2',	'MCAT',	'MCEE',	'MECR',	
                                           'MID1IP1',	'MLYCD',	'MMAA',	'MMUT',	'MORC2',	'NDUFAB1',	'NUDT19',	'NUDT7',	'OLAH',	'PCCA',	'PCCB',	'PCTP',	'PECR',	'PHYH',	'PLA2G4A',	'PON1',	'PON2',	'PON3',	'PPARD',	'PPT1',	'PPT2',	'PRKAA2',	'PRKAB2',	'PRKAG2',	'PRXL2B',	'PTGDS',	'PTGES',	'PTGES2',	'PTGES3',	'PTGIS',	'PTGR1',	'PTGR2',	'PTGS1',	'PTGS2',	'RXRA',	'SCD',	'SCD5',	'SCP2',	'SLC22A5',	'SLC25A17',	'SLC25A20',	'SLC27A1',	'SLC27A2',	'SLC27A3',	'TBXAS1',	'TECR',	'TECRL',	'THEM4',	'THEM5',	'THRSP'
                                           
                   ),
                   Amino_acid_transport=c('ABAT',	'ABCC8',	'ACE2',	'ADORA1',	'ADORA2A',	'APBA1',	'ARL6IP1',	'ARL6IP5',	'ATP1A2',	'AVP',	'AVPR1A',	'BEST1',	'CACNB4',	'CLN3',	'CLN8',	'CLTRN',	'CRH',	'CTNS',	'DTNBP1',	'EPM2A',	'GABBR1',	'GFAP',	'GIPC1',	'GJA1',	'GNAT2',	'GRM1',	'GRM2',	'GRM7',	'ITGB1',	'KCNJ10',	'KCNJ8',	'KCNK1',	'KCNK2',	'KMO',	'LEP',	'LLGL2',	'LRP5',	'LRRC8A',	'LRRC8B',	'LRRC8C',	'LRRC8D',	'LRRC8E',	'MFSD12',	'NF1',	'NFE2L1',
                                          'NHERF1',	'NPY5R',	'NTRK2',	'NTSR1',	'P2RX7',	'PDPN',	'PER2',	'PIANP',	'PNOC',	'PRAF2',	'PSEN1',	'RAB3GAP1',	'RGS2',	'RGS4',	'SEPTIN2',	'SFXN1',	'SFXN2',	'SFXN3',	'SFXN4',	'SFXN5',	'SH3BP4',	'SLC11A1',	'SLC12A2',	'SLC15A4',	'SLC16A10',	'SLC16A2',	'SLC17A5',	'SLC17A6',	'SLC17A7',	'SLC17A8',	'SLC1A1',	'SLC1A2',	'SLC1A3',	'SLC1A4',	'SLC1A5',	'SLC1A6',	'SLC1A7',	'SLC22A15',	'SLC22A2',	'SLC22A4',	'SLC25A12',	'SLC25A13',	'SLC25A15',	'SLC25A18',	'SLC25A2',	'SLC25A22',	'SLC25A26',	'SLC25A29',	'SLC25A38',
                                          'SLC25A44',	'SLC32A1',	'SLC36A1',	'SLC36A2',	'SLC36A3',	'SLC36A4',	'SLC38A1',	'SLC38A10',	'SLC38A11',	'SLC38A2',	'SLC38A3',	'SLC38A4',	'SLC38A5',	'SLC38A6',	'SLC38A7',	'SLC38A8',	'SLC38A9',	'SLC3A1',	'SLC3A2',	'SLC43A1',	'SLC43A2',	'SLC47A1',	'SLC66A1',	'SLC66A1LP',	'SLC6A1',	'SLC6A11',	'SLC6A12',	'SLC6A13',	'SLC6A14',	'SLC6A15',	'SLC6A16',	'SLC6A17',	'SLC6A18',
                                          'SLC6A19',	'SLC6A2',	'SLC6A20',	'SLC6A3',	'SLC6A4',	'SLC6A5',	'SLC6A6',	'SLC6A7',	'SLC6A8',	'SLC6A9',	'SLC7A1',	'SLC7A10',	'SLC7A11',	'SLC7A13',	'SLC7A14',	'SLC7A2',	'SLC7A3',	'SLC7A4',	'SLC7A5',	'SLC7A5P1',	'SLC7A5P2',	'SLC7A6',	'SLC7A7',	'SLC7A8',	'SLC7A9',	'SLCO3A1',	'SNCA',	'STXBP1',	'SYT4',	'TMEM44',	'TNF',	'TRPC4',	'TSPO2',	'TTYH1',	'TTYH2',	'TTYH3',	'UCP2',	'VPS54',	'XK'
                                          
                   ),
                   Glutamine_family_amino_acid_metabolic_process=c('AADAT',	'AGMAT',	'ALDH18A1',	'ALDH4A1',	'ALDH5A1',	'AMDHD1',	'ARG1',	'ARHGAP11B',	'ASL',	'ASS1',	'ATCAY',	'ATP2B4',	'AZIN1',	'AZIN2',	'BLOC1S6',	'CAD',	'CLN3',	'CPS1',	'DAO',	'DDAH1',	'DGLUCY',	'FABP1',	'FAH',	'FOLH1',	'FOLH1B',	'FPGS',	'FTCD',	'GAD1',	'GAD2',	'GCLC',	'GCLM',	'GGT1',	'GLS',	'GLS2',	
                                                                   'GLUD1',	'GLUD2',	'GLUL',	'GLYATL1',	'GLYATL1B',	'GOT1',	'GOT2',	'HAL',	'LGSN',	'MECP2',	'MIR21',	'MTHFS',	'MTTP',	'NAGS',	'NIT2',	'NOS1',	'NOS2',	'NOS3',	'NOXRED1',	'NR1H4',	'OAT',	'ODC1',	'OTC',	'PFAS',	'PHGDH',	'PRODH',	'PRODH2',	'PYCR1',	'PYCR2',	'PYCR3',	'RIMKLA',	'RIMKLB',	'SIRT4',
                                                                   'SLC7A11',	'TAT',	'UCP2',	'UROC1'
                   ),
                   PI3K_Akt_mTOR=c('ACACA',	'ACTR2',	'ACTR3',	'ADCY2',	'AKT1',	'AKT1S1',	'AP2M1',	'ARF1',	'ARHGDIA',	'ARPC3',	'ATF1',	'CAB39',	'CAB39L',	'CALR',	'CAMK4',	'CDK1',	'CDK2',	'CDK4',	'CDKN1A',	'CDKN1B',	'CFL1',	'CLTC',	'CSNK2B',	'CXCR4',	'DAPP1',	'DDIT3',	'DUSP3',	'E2F1',	'ECSIT',	'EGFR',	'EIF4E',	'FASLG',
                                   'FGF17',	'FGF22',	'FGF6',	'GNA14',	'GNGT1',	'GRB2',	'GRK2',	'GSK3B',	'HRAS',	'HSP90B1',	'IL2RG',	'IL4',	'IRAK4',	'ITPR2',	'LCK',	'MAP2K3',	'MAP2K6',	'MAP3K7',	'MAPK1',	'MAPK10',	'MAPK8',	'MAPK9',	'MAPKAP1',	'MKNK1',	'MKNK2',	'MYD88',	'NCK1',	'NFKBIB',	'NGF',	'NOD1',
                                   'PAK4',	'PDK1',	'PFN1',	'PIK3R3',	'PIKFYVE',	'PIN1',	'PITX2',	'PLA2G12A',	'PLCB1',	'PLCG1',	'PPP1CA',	'PPP2R1B',	'PRKAA2',	'PRKAG1',	'PRKAR2A',	'PRKCB',	'PTEN',	'PTPN11',	'RAC1',	'RAF1',	'RALB',	'RIPK1',	'RIT1',	'RPS6KA1',	'RPS6KA3',	'RPTOR',	'SFN',
                                   'SLA',	'SLC2A1',	'SMAD2',	'SQSTM1',	'STAT2',	'TBK1',	'THEM4',	'TIAM1',	'TNFRSF1A',	'TRAF2',	'TRIB3',	'TSC2',	'UBE2D3',	'UBE2N',
                                   'VAV3',	'YWHAB'
                   ),
                   TNFA_NK_kB=c('ABCA1',	'ACKR3',	'AREG',	'ATF3',	'ATP2B1',	'B4GALT1',	'B4GALT5',	'BCL2A1',	'BCL3',	'BCL6',	'BHLHE40',	'BIRC2',	'BIRC3',	'BMP2',	'BTG1',	'BTG2',	'BTG3',	'CCL2',	'CCL20',	'CCL4',	'CCL5',	'CCN1',	'CCND1',	'CCNL1',	'CCRL2',	'CD44',	'CD69',	'CD80',	'CD83',	'CDKN1A',	'CEBPB',	'CEBPD',	'CFLAR',	'CLCF1',	'CSF1',	'CSF2',	'CXCL1',	'CXCL10',	'CXCL11',	'CXCL2',	'CXCL3',	'CXCL6',	'DDX58',	'DENND5A',	'DNAJB4',	'DRAM1',	'DUSP1',	'DUSP2',	'DUSP4',
                                'DUSP5',	'EDN1',	'EFNA1',	'EGR1',	'EGR2',	'EGR3',	'EHD1',	'EIF1',	'ETS2',	'F2RL1',
                                'F3',	'FJX1',	'FOS',	'FOSB',	'FOSL1',	'FOSL2',	'FUT4',	'G0S2',	'GADD45A',	'GADD45B',	'GCH1',	'GEM',	'GFPT2',	'GPR183',	'HBEGF',	'HES1',	'ICAM1',	'ICOSLG',	'ID2',	'IER2',	'IER3',	'IER5',	'IFIH1',	'IFIT2',	'IFNGR2',	'IL12B',	'IL15RA',	'IL18',	'IL1A',	'IL1B',	'IL23A',	'IL6',	'IL6ST',	'IL7R',	'INHBA',	'IRF1',	'IRS2',	'JAG1',	'JUN',	
                                'JUNB',	'KDM6B',	'KLF10',	'KLF2',	'KLF4',	'KLF6',	'KLF9',	'KYNU',	'LAMB3',	'LDLR',	'LIF',	'LITAF',	'MAFF',	'MAP2K3',	'MAP3K8',	'MARCKS',	'MCL1',	'MSC',	'MXD1',	'MYC',	'NAMPT',	'NFAT5',	'NFE2L2',	'NFIL3',	'NFKB1',	'NFKB2',	'NFKBIA',	
                                'NFKBIE',	'NINJ1',	'NR4A1',	'NR4A2',	'NR4A3',	'OLR1',	'PANX1',	'PDE4B',	'PDLIM5',	'PER1',	'PFKFB3',	'PHLDA1',	'PHLDA2',	'PLAU',	'PLAUR',	'PLEK',	'PLK2',	'PLPP3',	'PMEPA1',	'PNRC1',	'PPP1R15A',	'PTGER4',	'PTGS2',	'PTPRE',	'PTX3',	'RCAN1',	'REL',	'RELA',	'RELB',	'RHOB',	'RIPK2',	
                                'RNF19B',	'SAT1',	'SDC4',	'SERPINB2',	'SERPINB8',	'SERPINE1',	'SGK1',	'SIK1',	'SLC16A6',	'SLC2A3',	'SLC2A6',	'SMAD3',	'SNN',	'SOCS3',	'SOD2',	'SPHK1',	'SPSB1',
                                'SQSTM1',	'STAT5A',	'TANK',	'TAP1',	'TGIF1',	'TIPARP',	'TLR2',	'TNC',	'TNF',	'TNFAIP2',	'TNFAIP3',	'TNFAIP6',	'TNFAIP8',	'TNFRSF9',	'TNFSF9',	'TNIP1',	'TNIP2',	'TRAF1',	
                                'TRIB1',	'TRIP10',	'TSC22D1',	'TUBB2A',	'VEGFA',	'YRDC',	'ZBTB10',	'ZC3H12A',	'ZFP36'
                                
                   ),
                   TGF_β=c('ACVR1',	'APC',	'ARID4B',	'BCAR3',	'BMP2',	'BMPR1A',	'BMPR2',	
                           'CDH1',	'CDK9',	'CDKN1C',	'CTNNB1',	'ENG',	'FKBP1A',	'FNTA',	'FURIN',	'HDAC1',	'HIPK2',	'ID1',	'ID2',	'ID3',	'IFNGR2',	'JUNB',	'KLF10',	'LEFTY2',	'LTBP2',	'MAP3K7',	'NCOR2',	'NOG',	'PMEPA1',	'PPM1A',	'PPP1CA',	'PPP1R15A',	'RAB31',
                           'RHOA',	'SERPINE1',	'SKI',	'SKIL',	'SLC20A1',	'SMAD1',	'SMAD3',	'SMAD6',
                           'SMAD7',	'SMURF1',	'SMURF2',	'SPTBN1',	'TGFB1',	'TGFBR1',	'TGIF1',	'THBS1',	'TJP1',	
                           'TRIM33',	'UBE2D3',	'WWTR1',	'XIAP'
                   ),
                   Wnt_β=c('ADAM17',	'AXIN1',	'AXIN2',	'CCND2',	'CSNK1E',	'CTNNB1',	'CUL1',	'DKK1',	'DKK4',	'DLL1',	'DVL2',	'FRAT1',	
                           'FZD1',	'FZD8',	'GNAI1',	'HDAC11',	'HDAC2',	'HDAC5',	'HEY1',	'HEY2',	'JAG1',	'JAG2',	'KAT2A',	'LEF1',	'MAML1',	'MYC',	'NCOR2',	'NCSTN',
                           'NKD1',	'NOTCH1',	'NOTCH4',	'NUMB',	'PPARD',	'PSEN2',	'PTCH1',	'RBPJ',	'SKP2',	'TCF7',	'TP53',	'WNT1',	'WNT5B',	'WNT6'
                   ),
                   EMT=c('ABI3BP',	'ACTA2',	'ADAM12',	'ANPEP',	'APLP1',	'AREG',	'BASP1',	'BDNF',	'BGN',	'BMP1',	'CADM1',	'CALD1',	'CALU',	'CAP2',	'CAPG',	'CCN1',	'CCN2',	'CD44',	'CD59',	'CDH11',	'CDH2',	'CDH6',	'COL11A1',	'COL12A1',	'COL16A1',	'COL1A1',	'COL1A2',	'COL3A1',	'COL4A1',	'COL4A2',	'COL5A1',	'COL5A2',	'COL5A3',	'COL6A2',	'COL6A3',	'COL7A1',	'COL8A2',	'COLGALT1',	'COMP',	'COPA',	'CRLF1',	'CTHRC1',	'CXCL1',	'CXCL12',	'CXCL6',	'CXCL8',	'DAB2',	'DCN',	'DKK1',	'DPYSL3',	'DST',	'ECM1',	'ECM2',	'EDIL3',	'EFEMP2',	'ELN',	'EMP3',	'ENO2',	'FAP',	'FAS',	'FBLN1',	'FBLN2',	'FBLN5',	'FBN1',	'FBN2',	'FERMT2',	'FGF2',	'FLNA',	'FMOD',	'FN1',	'FOXC2',	'FSTL1',	'FSTL3',	'FUCA1',	'FZD8',	'GADD45A',	'GADD45B',	'GAS1',	'GEM',	'GJA1',	'GLIPR1',	'GPC1',	'GPX7',	'GREM1',	'HTRA1',	'ID2',	'IGFBP2',	'IGFBP3',	'IGFBP4',	'IL15',	'IL32',	'IL6',	'INHBA',	'ITGA2',	'ITGA5',	'ITGAV',	'ITGB1',	'ITGB3',	'ITGB5',	'JUN',	'LAMA1',	'LAMA2',	'LAMA3',	'LAMC1',	'LAMC2',	'LGALS1',	'LOX',	'LOXL1',	'LOXL2',	'LRP1',	'LRRC15',	'LUM',	'MAGEE1',	'MATN2',	'MATN3',	'MCM7',	'MEST',	'MFAP5',	'MGP',	'MMP1',	'MMP14',	'MMP2',	'MMP3',
                         'MSX1',	'MXRA5',	'MYL9',	'MYLK',	'NID2',	'NNMT',	'NOTCH2',	'NT5E',	'NTM',	'OXTR',	'P3H1',	'PCOLCE',	'PCOLCE2',	'PDGFRB',	'PDLIM4',	'PFN2',	'PLAUR',	'PLOD1',	'PLOD2',	'PLOD3',	'PMEPA1',	'PMP22',	'POSTN',	'PPIB',	'PRRX1',	'PRSS2',	
                         'PTHLH',	'PTX3',	'PVR',	'QSOX1',	'RGS4',	'RHOB',	'SAT1',	'SCG2',	'SDC1',	'SDC4',
                         'SERPINE1',	'SERPINE2',	'SERPINH1',	'SFRP1',	'SFRP4',	'SGCB',	'SGCD',	'SGCG',	'SLC6A8',	
                         'SLIT2',	'SLIT3',	'SNAI2',	'SNTB1',	'SPARC',	'SPOCK1',	'SPP1',	'TAGLN',	'TFPI2',	'TGFB1',	'TGFBI',	'TGFBR3',	'TGM2',	'THBS1',	'THBS2',	'THY1',	'TIMP1',	'TIMP3',	'TNC',	'TNFAIP3',	'TNFRSF11B',	'TNFRSF12A',	'TPM1',	'TPM2',	
                         'TPM4',	'VCAM1',	'VCAN',	'VEGFA',	'VEGFC',	'VIM',	'WIPF1',	'WNT5A'
                         
                   ),
                   M1=c('IL12',	'IL23',	'TNF',	'IL6',	'CD86',	'MHCII',	'IL1B',	'MARCO',	'iNOS',	'CD64',	'CD80',	'CXCR10',	'CXCL9',	'CXCL10',	'CXCL11',	'IL1A',	'TNFa',	'CCL5',	'IRF5',	'IRF1',	'CD40',	'IDO1',	'KYNU',	'CCR7',	'CD45',	'CD68',	'CD115',	'HLA-DR',	'CD205',	'CD14'
                        
                   ),
                   
                   M2=c('ARG1',	'ARG2',	'IL10',	'CD32',	'CD163',	'CD23',	'CD200R1',	'PD-L2',	'PDL1',	'MARCO',	'CSF1R',	'CD206',	'IL1RN',	'IL1R2',	'IL4R',	'CCL4',	'CCL13',	'CCL20',	'CCL17',	'CCL18',	'CCL22',	'CCL24',	'LYVE1',	'VEGFA',	'VEGFB',
                        'VEGFC',	'VEGFD',	'EGF',	'CTSA',	'CTSB',	'CSTC',	'CTSD',	'TGFB1',	'TGFB2',	'TGFB3',	'MMP14',	'MMP19',	'MMP9',	'CLEC7A',	'WNT7B',	'FASL',	'TNFSF12',	'TNFSF8',	'CD276',	'VTCN1',	'MSR1',	'FN1',	'IRF4',	'CD45',	'CD68',	'CD115',
                        'HLA-DR',	'CD205',	'CD14')
)
my_gene_sets<-list(M1=c('IL12',	'IL23',	'TNF',	'IL6',	'CD86',	'MHCII',	'IL1B',	'MARCO',	'iNOS',	'CD64',	'CD80',	'CXCR10',	'CXCL9',	'CXCL10',	'CXCL11',	'IL1A',	'TNFa',	'CCL5',	'IRF5',	'IRF1',	'CD40',	'IDO1',	'KYNU',	'CCR7',	'CD45',	'CD68',	'CD115',	'HLA-DR',	'CD205',	'CD14'
                        
),

M2=c('ARG1',	'ARG2',	'IL10',	'CD32',	'CD163',	'CD23',	'CD200R1',	'PD-L2',	'PDL1',	'MARCO',	'CSF1R',	'CD206',	'IL1RN',	'IL1R2',	'IL4R',	'CCL4',	'CCL13',	'CCL20',	'CCL17',	'CCL18',	'CCL22',	'CCL24',	'LYVE1',	'VEGFA',	'VEGFB',
     'VEGFC',	'VEGFD',	'EGF',	'CTSA',	'CTSB',	'CSTC',	'CTSD',	'TGFB1',	'TGFB2',	'TGFB3',	'MMP14',	'MMP19',	'MMP9',	'CLEC7A',	'WNT7B',	'FASL',	'TNFSF12',	'TNFSF8',	'CD276',	'VTCN1',	'MSR1',	'FN1',	'IRF4',	'CD45',	'CD68',	'CD115',
     'HLA-DR',	'CD205',	'CD14')
)
HGSOC_macro<- irGSEA.score(object = HGSOC_macro, 
                           assay = "RNA", 
                           slot = "data", 
                           msigdb = F,
                           custom = T,
                           kcdf = "Gaussian",
                           geneset = my_gene_sets, 
                           method = c("AUCell","UCell","singscore","ssGSEA",
                                      "JASMINE")) # 根据你的CPU核心数调整
colnames(HGSOC_CD8@meta.data)
colnames(HGSOC_CD8@meta.data)[32] <-"Cytotoxicity_singscore_Score"
# 假设你的分组列在 HGSOC_normal_primary@meta.data$celltype 中
# 设定你想要的逻辑顺序，例如：
halfvlnplot <- irGSEA.halfvlnplot(object = HGSOC_normal_primary_macro,
                                  method = "JASMINE",
                                  show.geneset = "Lyactylation")
halfvlnplot
library(Seurat)
# 1. 定义你要提取的方法列表
methods_to_extract <- c("AUCell", "UCell", "singscore", "JASMINE")
# 2. 使用循环提取并存入列表
score_list <- lapply(methods_to_extract, function(m) {
  # 提取该 Assay 的 data 矩阵
  # 注意：Seurat 对象中 Assay 的行为基因（行），列为细胞，所以需要转置 t()
  mat <- GetAssayData(HGSOC_macro, assay = m, slot = "data")
  df <- as.data.frame(t(mat))
  
  # 给列名加上方法名前缀，防止不同方法有同名基因集时混淆
  colnames(df) <- paste0(m, "_", colnames(df))
  
  return(df)
})
# 3. 将所有方法的结果横向合并
# do.call(cbind, ...) 会将列表中的所有数据框按列拼接到一起
final_score_df <- do.call(cbind, score_list)
# 4. (可选) 将细胞的元数据（如 celltype）添加进去，方便后续分析
final_score_df$celltype_v3 <- HGSOC_macro$celltype_v3
# 查看结果前几行
head(final_score_df)
#######Wilcox test###########################
data <- data %>%
  mutate(`HGSOC_CD8$Metastasis_model` = factor(`HGSOC_CD8$Metastasis_model`, 
                                               levels = c("Primary", 
                                                          "Lymph_Metastasis", 
                                                          "Implant_Metastasis", 
                                                          "Hema_Metastasis")))
# 2. 预设颜色
my_colors <- c("Implant_Metastasis"="#00A08A",
               "Primary"="#D51F26",
               "Hema_Metastasis"="#F98400",
               "Lymph_Metastasis"="#F2AD00")

# 3. 绘图：重点调整 boxplot.args 的 width
p <- ggbetweenstats(
  data    = data, 
  x       = `HGSOC_CD8$Metastasis_model`, 
  y       = Cytotoxicity, 
  p.adjust.method = "bonferroni",
  pairwise.display = "significant",
  type    = "nonparametric",
  title   = "Cytotoxicity in metastasis model",
  
  # 隐藏散点
  point.args = list(alpha = 0), 
  
  # --- 调整这里：让箱子变宽 ---
  boxplot.args = list(width = 0.4, alpha = 0.8, color = "black"), 
  # 调整小提琴宽度以配合
  violin.args = list(width = 0.8, alpha = 0.5)
) +
  # 映射填充色
  aes(fill = Metastasis_model) +
  
  # 应用自定义颜色
  scale_color_manual(values = my_colors, limits = levels(data$Metastasis_model)) +
  scale_fill_manual(values = my_colors, limits = levels(data$Metastasis_model)) +
  
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
# 4. 保存
ggsave("Cytotoxicity_AUcell_KS_boxplot.pdf", 
       plot = p, width = 7, height = 8, device = cairo_pdf)

# 读取数据
data <- read.delim("FOLR2_metabolism_metastasis_wilcox.txt", header = TRUE, sep = "\t")
# 转换为长格式
# 假设前两列是标识符，后面是所有通路数据
data_long <- data %>%
  pivot_longer(cols = starts_with("JASMINE"), 
               names_to = "Pathway", 
               values_to = "Score")
# 绘图优化：移除 add = "jitter"
p <- ggboxplot(data_long, x = "Pathway", y = "Score",
               fill = "Metastasis_model",
               palette = c("#D51F26", "#00A08A"), # 专业色彩方案
               bxp.errorbar = TRUE,
               width = 0.6,
               outlier.shape = NA) + # 依然建议隐藏离群点，或设置为小圆圈
  stat_compare_means(aes(group = Metastasis_model),
                     method = "wilcox.test",
                     label = "p.signif",
                     hide.ns = TRUE,
                     bracket.size = 0.5,
                     tip.length = 0.02) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5)
  ) +
  labs(y = "Metabolic Activity Score", x = NULL)

print(p)


#######Cor###########################
# 1. 提取 Metastasis_model 为 Lymph_Metastasis 的行
# 假设你的数据框名为 data
lymph_data <- data %>%
  filter(Metastasis_model == "Lymph_Metastasis") %>%
  select(1:8) # 提取前8列
lymph_numeric <- lymph_data %>% select(where(is.numeric))

cor_data <- data[, 2:ncol(data_cor)]
# 2. 计算相关系数矩阵 (r) 和 P值矩阵 (p)
# 使用 Hmisc 包中的 rcorr 函数，它能同时输出 r 和 p
library(Hmisc)
res <- rcorr(as.matrix(lymph_data), type = "spearman")
r_mat <- res$r
p_mat <- res$P
# 3. 可视化 - 使用 corrplot
# 如果没有安装，请运行: install.packages("corrplot")
library(corrplot)
# 1. 打开一个足够大的 PDF 画布
# 1. 定义颜色梯度
# 这里的 200 代表生成 200 个颜色等级，让过渡更丝滑
my_colors <- colorRampPalette(c("#6D9EC1", "white", "#E46726"))(200)
pdf("HGSOC_CD8_lymph_metastasis_cytotoxicity_metabolism_RNA_splice_AUcell.pdf",
    width = 10, height = 10) # 这里的长宽可以根据你的变量数量调大
ggscatterstats(
  data  = data_cor,
  x     = Immunosenescene_UcellScore,
  y     = IRF1,
  type="nonparametric",
)+theme_bw()


# 2. 读取数据
data <- read.table("Macrophage_metabolism_metastasis_cor.txt", header=TRUE, sep="\t", check.names=FALSE)
# 3. 数据清洗与格式转换
# 去掉不需要的 'Metastasis_model' 列
data_clean <- data[, -2]
# 按 celltype 分组计算平均值
data_grouped <- aggregate(. ~ celltype, data = data_clean, FUN = mean)
# 将 celltype 列设置为行名，并转换为矩阵
rownames(data_grouped) <- data_grouped$celltype
data_matrix <- as.matrix(data_grouped[, -1])
# 4. 绘制聚类热图
# scale="none" 或根据需要选择 "row"/"column"
pheatmap(data_matrix, 
         scale = "row",        # 按行进行 Z-score 标准化
         cluster_rows = F, 
         cluster_cols = TRUE, 
         color = colorRampPalette(c("#1F77B4", "white", "#D51F26"))(100),
         breaks = seq(-2, 2, length.out = 100), # 强制将颜色映射限制在 -2 到 2
         main = "Standardized Macrophage Metabolism Heatmap")

###########gene exp##############
Idents(HGSOC_normal_primary_macro) <- "celltype_v4"
markers<-c('KAT5','HDAC1',	'HDAC2',	'HDAC3','SLC16A1','SLC16A3',
           'LDHA','PKM')
markers <- c('CD68','CD80','CD86','CXCL10',#Macrophage1
             'MRC1','CD163','LYVE1','IL10')#Macrophage2
DotPlot(HGSOC_normal_primary_macro, features = markers,cols = c("RdYlBu")) + 
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  RotatedAxis() +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8))
################M1/M2#################
library(ggplot2)
library(ggpubr)
my_colors <- c("Mph_01_CCL4"="#4D0085",
               "Mph_02_CSTK"="#C77CFF",
               "Mph_03_FOLR2"="#A47DC0",
               "Mph_04_GPNMB"="#EEB6D4",
               "Mph_05_IL1B"="#651222",
               "Mph_06_ISG15"="#B7B7EB",
               "Mph_07_MARCO"="#FF6A98",
               "Mph_08_MKI67"="#629C35",
               "Mph_09_SLC2A1"="#B6B63D",
               "Mph_10_TREM2"="#FFE494")
global_mean_M2 <- mean(data_cor$singscore_M2, na.rm = TRUE)
# 2. 绘制小提琴图并添加辅助线
ggplot(data_cor, aes(x = celltype_v4, y =singscore_M2, fill = celltype_v4)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, fill = "white") +
  # 添加水平辅助线：虚线表示全局中位数
  geom_hline(yintercept =global_mean_M2, 
             linetype = "dashed", color = "red", size = 1) +
  # 添加文本标注，说明这条线代表什么
  annotate("text", x = 1, y = global_mean_M2 + 0.02, 
           label = "global_mean_gly_score", color = "red", size = 3) +
  scale_fill_manual(values = my_colors) +
  stat_compare_means(method = "kruskal.test") +
  theme_bw() +
  labs(title = "不同亚群的M2水平（带参考线）", y = "global_mean_M2")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
singscore_Lyactylation_mean_gly <- mean(data_cor$Lactylation_singscore_Score, na.rm = TRUE)


##########单因素筛选##############
df<- read.table("单因素筛选_TCGA.txt",header = T,sep = "\t")
library(survival)
# 1. 准备数据：确保基因数据在列中，提取出所有基因名
gene_names <- colnames(df)[4:ncol(df)]
# 2. 批量循环执行单因素 Cox 分析
uni_cox_results <- lapply(gene_names, function(gene) {
  # 构建公式：Surv(time, status) ~ 基因
  formula <- as.formula(paste("Surv(OS.time, OS) ~", gene))
  
  # 拟合 Cox 模型
  cox_model <- coxph(formula, data = df)
  
  # 提取统计结果
  cox_summary <- summary(cox_model)
  
  # 提取 P 值, HR 值, 及 95% 置信区间
  p_val <- cox_summary$coefficients[, "Pr(>|z|)"]
  hr <- cox_summary$coefficients[, "exp(coef)"]
  lower_ci <- cox_summary$conf.int[, "lower .95"]
  upper_ci <- cox_summary$conf.int[, "upper .95"]
  
  return(data.frame(
    Gene = gene,
    HR = hr,
    Lower_CI = lower_ci,
    Upper_CI = upper_ci,
    P_value = p_val
  ))
})
# 3. 将结果合并为一个数据框
uni_cox_table <- do.call(rbind, uni_cox_results)
# 4. 筛选显著的基因（例如 P < 0.05）
sig_genes <- uni_cox_table[uni_cox_table$P_value < 0.05, ]
# 查看结果
head(sig_genes)






###########反卷积##################
library(Seurat)
library(MuSiC)
library(SingleCellExperiment)
library(Biobase)
Idents(HGSOC) <- "celltype_v5"
HGSOC_down_2000<- subset(HGSOC,
                         downsample=2000)

# 查看采样后的结果
table(HGSOC_down_2000$celltype_v5)
## 步骤二：准备 TCGA Ovarian Cancer Bulk 数据
# ------------------------------------------
# 假设 tcga_bulk_matrix 是你的 TCGA 表达矩阵
# 行名为基因名 (Gene Symbol)，列名为样本名 (TCGA Barcodes)
# TCGA 数据建议使用 Count 数据，如果没有 Count，TPM/FPKM 也可以尝试
rownames(OV_GSE9455) <-OV_GSE9455[,1] # 如果第一列是基因名
OV_GSE9455<-OV_GSE9455[,-1]        # 去掉基因名列
# 2. 构建正确的 FeatureData (基因注释)
fData_df <- data.frame(GeneID = rownames(OV_GSE9455))
rownames(fData_df) <- rownames(OV_GSE9455)
feature_data <- AnnotatedDataFrame(fData_df)
# 3. 构建正确的 PhenoData (样本注释)
pData_df <- data.frame(SampleID = colnames(OV_GSE9455))
rownames(pData_df) <- colnames(OV_GSE9455)
pheno_data <- AnnotatedDataFrame(pData_df)
# 4. 重新构建完整的 ExpressionSet
bulk_eset <- ExpressionSet(assayData = as.matrix(OV_GSE9455),
                           phenoData = pheno_data,
                           featureData = feature_data)
# ------------------------------------------
# 运行反卷积
# clusters: 指定 SCE 对象中代表细胞类型的列名 (Seurat转换过来默认在 'ident')
# samples: 指定 SCE 对象中代表不同患者/样本来源的列名 (例如 'orig.ident' 或 'SampleID')
# 样本来源列很重要，MuSiC 会利用跨样本的方差来加权特征基因
# 自动识别并合并所有样本数 < 100 的数据集
sce <- as.SingleCellExperiment(HGSOC_down_2000, assay = "RNA")
all_counts <- table(sce$Datasets)
small_datasets <- names(all_counts[all_counts < 100])
# 修改样本列
sce$Deconv_Samples <- as.character(sce$Datasets)
sce$Deconv_Samples[sce$Deconv_Samples %in% small_datasets] <- "Other_Datasets"
sce$Deconv_Samples <- as.factor(sce$Deconv_Samples)
colData(sce)$celltype_v2 <- as.factor(colData(sce)$celltype_v2)
colData(sce)$Datasets<- as.factor(colData(sce)$Datasets)
TCGA_OV_MuSiC <- music_prop(bulk.mtx = exprs(bulk_eset), 
                            sc.sce = sce, 
                            clusters = 'celltype_v2', 
                            samples = 'Deconv_Samples', 
                            verbose = TRUE)
est_prop <- TCGA_OV_res_bisque $Est.prop.weighted
############BisqueRNA##########
library(Biobase)
# 1. 提取表达矩阵 (确保是 count 矩阵)
counts_mat <- as.matrix(assay(sce, "counts"))
# 2. 提取表型数据 (确保行名与 counts_mat 的列名一致)
pheno_data <- AnnotatedDataFrame(as.data.frame(colData(sce)))
# 3. 提取特征数据
feature_data <- AnnotatedDataFrame(as.data.frame(rowData(sce)))
# 4. 手动构建 ExpressionSet
sc_eset <- ExpressionSet(assayData = counts_mat,
                         phenoData = pheno_data,
                         featureData = feature_data)

OV_GSE9455_res_bisque <- BisqueRNA::ReferenceBasedDecomposition(
  bulk.eset = bulk_eset,
  cell.types = "celltype_v5",
  subject.names = "Deconv_Samples",
  markers = marker_genes_list,
  sc.eset = sc_eset, # Bisque 需要 ExpressionSet
  use.overlap = FALSE# 没有重叠样本时设为 FALSE
)
# 提取预测比例矩阵
est_prop_bisque <- t(OV_GSE9455_res_bisque$bulk.props)
# 验证比例完整性（每一行的和应该等于 1）
row_sums <- rowSums(est_prop_bisque)
print(head(row_sums))
write.csv(est_prop_bisque,file = "OV_GSE9455_bisque.csv")
###############cellchat################
library(CellChat)
library(patchwork)
library(Seurat)
library(SeuratData)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 30 * 1024^3) 
HGSOC_maligant_FOLR2_Implant<- subset(HGSOC_maligant_FOLR2,
                                      TIL_group=="yes")

Idents(HGSOC_maligant_FOLR2_Implant) <- "celltype_v4"
# OC_singleron_OE_64sample_TIL_NR_downsample<-subset(OC_singleron_OE_64sample_TIL_NR,
#                                                    downsample=800)
data.input <- GetAssayData(HGSOC_maligant_FOLR2_Implant, layer = 'data')
meta.data =HGSOC_maligant_FOLR2_Implant@meta.data
#1.2创Cellchat对象
cellchat <- createCellChat(object = data.input, 
                           meta = meta.data, 
                           group.by = "celltype_v4")


### 1.3 加载CellChat受配体数据库
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)
# use a subset of CellChatDB for cell-cell communication analysis
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
CellChatDB.use <- CellChatDB # simply use the default CellChatDB
cellchat@DB <- CellChatDB.use
### 1.5 对表达数据进行预处理，用于细胞间通讯分析
# subset the expression data of signaling genes for saving computation cost
cellchat<-subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 8) # do parallel
#识别过表达的基因
cellchat <- identifyOverExpressedGenes(cellchat)
#识别过表达的配体受体对
cellchat <- identifyOverExpressedInteractions(cellchat)
#
#Part2:细胞-细胞通讯网络的推断
##Step1.计算通讯概率，推断细胞通讯网络
cellchat <- computeCommunProb(cellchat,population.size = T)
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)
##Step2.all the inferred cell-cell communications at the level of ligands/receptors(提取保存结果)
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "HGSOC_Implant_FOLR2_other_cells_downsample_3000_cellchat.csv")
#access the the inferred communications at the level of signaling pathways
df.net1 <- subsetCommunication(cellchat,slot.name = "netP")
##Step3.计算cell-cell communication
#计算每个信号通路相关的所有配体-受体相互作用的通信结果
cellchat <- computeCommunProb(cellchat, population.size = TRUE)
#计算整合的细胞类型之间通信结果
cellchat<-aggregateNet(cellchat)
cell_col<-c("B cells"="#B383B9",
            "CD4+ Tcells"="#D2EBC8",
            "CD8+ Tcells"="#EE934E",
            "NK cells"="#FCED82",
            "Mast cells"="#8C564B",
            "Endothelial cells"="#D62728",
            "Fibroblasts"="#CB95BB",
            "Pericytes"="#479D8B",
            "Epithelial cells"="#9467BD",
            "DC_01_CLEC9A"="#7FABD1",
            "DC_02_CD1C"="#F7AC53",
            "DC_03_LAMP3"="#FFE0E0",
            "DC_04_LILRA4"="#C8DEF9",
            "Mono_01_CD14"="#008B8B",
            "Mono_02_CD16"="#BC8F8F",
            "Mph_03_FOLR2"="#A47DC0")
# 2. 【关键步骤】根据矩阵的行名，重新排列配色向量
# 这样确保 cell_col[1] 对应的就是 rownames(mat)[1] 的颜色
cell_col_matched <- cell_col[rownames(mat)]
# 3. 检查是否有没匹配上的 (NA)
if(any(is.na(cell_col_matched))) {
  print("注意：部分细胞群名称在配色方案中未找到！")
  print(rownames(mat)[is.na(cell_col_matched)])
}
groupSize <- as.numeric(table(cellchat@idents)) 
mat <- cellchat@net$count
n <- nrow(mat) # 这里应该是 16
# 3. 绘图保存到 PDF (这是避免 "margins too large" 的最稳妥方法)
pdf("CellChat_Individual_Networks.pdf", width = 15, height = 15)
# 设置布局为 4x4，并极大缩小内边距 mar = c(下, 左, 上, 右)
par(mfrow = c(4, 4), mar = c(1, 1, 2, 1), xpd = TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  
  netVisual_circle(mat2, 
                   vertex.weight = groupSize, 
                   weight.scale = T, 
                   edge.weight.max = max(mat), 
                   title.name = rownames(mat)[i],
                   color.use = cell_col_matched) # 使用对齐后的颜色
}
dev.off()

################trajectory#############
#CytoTRACE分析很简单，输入用单细胞count矩阵，数据就用之前我们用过的mouse_data
#mouse_data <- readRDS("hgsoc_.rds")
library(CytoTRACE)
exp1 <- as.matrix(mouse_data@assays$RNA$counts)
exp1 <- exp1[apply(exp1 > 0,1,sum) >= 5,]#筛选一下，表达量太低的也没什么意义，也是缩小数据
#分析很简单，CytoTRACE函数一句话,CytoTRACE函数可多线程
#如果你的数据比较大，那么分析很慢，建议开多线程
results <- CytoTRACE(exp1,ncores = 1)
#meta数据,用于可视化
phenot <- mouse_data$celltype_v3
phenot <- as.character(phenot)
names(phenot) <- rownames(mouse_data@meta.data)
emb <- mouse_data@reductions[["umap"]]@cell.embeddings
p1=plot_cell_trajectory(mouse_monocle,color_by='Pseudotime')
p2=plot_cell_trajectory(mouse_monocle,color_by='celltype_v3')
p1+p2
Macro_cols<-c(             "Mph_01_CCL4"="#4D0085",
                           "Mph_02_CSTK"="#C77CFF",
                           "Mph_03_FOLR2"="#A47DC0",
                           "Mph_04_GPNMB"="#EEB6D4",
                           "Mph_05_IL1B"="#651222",
                           "Mph_06_ISG15"="#B7B7EB",
                           "Mph_07_MARCO"="#FF6A98",
                           "Mph_08_MKI67"="#629C35",
                           "Mph_09_SLC2A1"="#B6B63D",
                           "Mph_10_TREM2"="#FFE494"
                           
)
plotCytoTRACE(results, phenotype = phenot, emb = emb, outputDir = './',colors = Macro_cols)
plotCytoGenes(results, numOfGenes = 30, outputDir = './',colors = Macro_cols)#可视化基因
#本质和前面是一样的，只不过转移到monocle对象上了而已
#分析结果还是用上面的，应为一样，meta用monocle的
monocle_meta <- data.frame(t(mouse_monocle@reducedDimS), 
                           mouse_monocle$Pseudotime, 
                           mouse_monocle$State, 
                           mouse_monocle$celltype_v4)
colnames(monocle_meta) <- c("C1", "C2", "Pseudotime", "State", "celltype_v4")
phenot1 <- monocle_meta$celltype
phenot1 <- as.character(phenot1)
names(phenot1) <- rownames(monocle_meta)
emb_monocle <- monocle_meta[,1:2]
####作图，新建一个monocle文件夹
plotCytoTRACE(results, phenotype = phenot, emb = emb_monocle, outputDir = './monocle/')


##########wilcox test############
library(ggplot2)
library(ggpubr)
library(data.table)
# 1. 数据准备
df <- fread("TCGA_OV_Immune_infiltration.txt")
df_clean <- df[group %in% c("High", "Low")]
measure_cols <- setdiff(names(df_clean), c("celltype", "group"))
df_long <- melt(df_clean, id.vars = c("celltype", "group"), 
                measure.vars = measure_cols, variable.name = "Pathway", value.name = "Score")
# 2. 精简名称与强制因子化 (非常关键，防止坐标轴乱序)
df_long$Pathway <- gsub("JASMINE_", "", df_long$Pathway)
df_long$group <- factor(df_long$group, levels = c("High", "Low"))

# 3. 设置期刊标准颜色与偏移量ss
my_cols <- c("High" = "#D51F26", "Low" = "#1F77B4")
dodge_w <- position_dodge(width = 1) # 统一的防重叠宽度

# 4. 顶级期刊标准绘图
p <- ggplot(df_long, aes(x = Pathway, y = Score, fill = group)) +
  # 小提琴图：优化轮廓线粗细 (linewidth)
  geom_violin(position = dodge_w, alpha = 0.8, scale = "width", linewidth = 0.4, color = "black") +
  # 箱线图：【关键修复】加入 group = interaction 强制对齐！
  geom_boxplot(aes(group = interaction(Pathway, group)), 
               position = dodge_w, width = 0.12, fill = "white", 
               outlier.shape = NA, linewidth = 0.4) +
  # 统计学显著性星号：增大字号，精确对齐
  stat_compare_means(aes(group = group), method = "wilcox.test", 
                     label = "p.signif", size = 5, vjust = 0.5) +
  scale_fill_manual(values = my_cols) +
  # 启用顶级期刊偏爱的经典主题 (无背景网格，仅有 L 型坐标轴)
  theme_classic() +
  labs(x = "Metabolic Pathways", y = "Activity Score") +
  theme(
    # X轴标签：45度斜角完美对齐刻度线
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13, face = "bold", color = "black"),
    axis.line = element_line(linewidth = 0.6, color = "black"), # 加粗坐标轴线
    axis.ticks = element_line(linewidth = 0.6, color = "black"), # 加粗刻度线
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 11)
  )
p
###############State 细胞比例堆叠###############
# 1. 加载库
library(ggplot2)
library(dplyr)
library(tidyr)

# 2. 读取并处理数据
# 假设你的文件是制表符分隔，State 列作为分类变量
df <- read.table("State_cellratio.txt", header = TRUE, sep = "\t")
# 计算每个 State 中不同 celltype 的比例
plot_data <- df %>%
  group_by(State, celltype) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(State) %>%
  mutate(percentage = count / sum(count)) %>%
  ungroup()
# 确保 State 是因子（按数字顺序排列）
plot_data$State <- factor(plot_data$State)
# 3. 颜色配置 (使用你提供的 vector)
macro_col <- c(
  "Mph_01_CCL4"   = "#4D0085",
  "Mph_02_CSTK"   = "#C77CFF",
  "Mph_03_FOLR2"  = "#A47DC0",
  "Mph_04_GPNMB"  = "#EEB6D4",
  "Mph_05_IL1B"   = "#651222",
  "Mph_06_ISG15"  = "#B7B7EB",
  "Mph_07_MARCO"  = "#FF6A98",
  "Mph_08_MKI67"  = "#629C35",
  "Mph_09_SLC2A1" = "#B6B63D",
  "Mph_10_TREM2"  = "#FFE494"
)
# 4. 绘制顶级期刊风格堆叠图
p <- ggplot(plot_data, aes(x = State, y = percentage, fill = celltype)) +
  # 使用 geom_bar 绘制堆叠，width 控制柱子宽度，看起来更高级
  geom_bar(stat = "identity", width = 0.8, color = "white", linewidth = 0.1) + 
  # 应用你的自定义颜色
  scale_fill_manual(values = macro_col) +
  # 调整 Y 轴为百分数，并紧贴 X 轴（expand 参数）
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  labs(x = "Cell State", y = "Percentage of Cells", fill = "Cell Type") +
  # 主题修饰：完全白底，去除不必要的网格
  theme_classic() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.text = element_text(color = "black", size = 10),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.key.size = unit(0.4, "cm"),
    plot.margin = margin(10, 10, 10, 10)
  )

# 预览图表
print(p)
#############FOLR2 metastasis metabolism pseudotime spearman##########
library(ggplot2)
library(dplyr)
library(tidyr)
# 1. 设置专属配色方案
macro_col <- c(
  "Mph_01_CCL4" = "#4D0085", "Mph_02_CSTK" = "#C77CFF",
  "Mph_03_FOLR2" = "#A47DC0", "Mph_04_GPNMB" = "#EEB6D4",
  "Mph_05_IL1B" = "#651222", "Mph_06_ISG15" = "#B7B7EB",
  "Mph_07_MARCO" = "#FF6A98", "Mph_08_MKI67" = "#629C35",
  "Mph_09_SLC2A1" = "#B6B63D", "Mph_10_TREM2" = "#FFE494"
)

# 2. 数据读取与处理
df <- read.table("Macrophage_metastasis_metabolism_pseudotime_spearman.txt", 
                 header = TRUE, sep = "\t", check.names = FALSE)
df_long <- df %>%
  pivot_longer(cols = -c(celltype, Pseudotime), names_to = "Pathway", values_to = "Score") %>%
  mutate(Pathway = gsub("JASMINE_", "", Pathway),
         Pathway = gsub("尾", "beta", Pathway))
# 3. 绘制精细化曲线图
p <- ggplot(df_long, aes(x = Pseudotime, y = Score, color = celltype, group = celltype)) +
  # 隐藏散点，使用较细的线条 (linewidth=0.8)
  geom_smooth(method = "loess", span = 0.9, se = FALSE, linewidth = 0.8) +
  # 应用你的专属配色
  scale_color_manual(values = macro_col) +
  # 分面展示
  facet_wrap(~Pathway, scales = "free_y", ncol = 4) +
  theme_classic() +
  labs(x = "Pseudotime", y = "Pathway Activity", color = "Cell Type") +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8),
    panel.grid.major = element_line(color = "grey95"),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 8)
  )

print(p)


library(ggplot2)
library(dplyr)
library(tidyr)

# 1. 读取并处理数据
df <- read.table("ITGAV_ITGB5_pseudotime_cor.txt", header = TRUE, sep = "\t")
# 只选取数值列并进行 Z-score 标准化
df_scaled <- df %>% 
  select(-celltype) %>% 
  mutate(across(-Pseudotime, scale)) %>% 
  as.data.frame()
# 2. 转换为长格式
df_long <- df_scaled %>%
  pivot_longer(cols = -Pseudotime, 
               names_to = "Feature", 
               values_to = "Scaled_Expression")
# 3. 绘制分面图
ggplot(df_long, aes(x = Pseudotime, y = Scaled_Expression)) +
  # 添加平滑曲线（去掉散点）
  geom_smooth(method = "loess", color = "darkblue", fill = "skyblue", size = 1) +
  # 分面展示，scales="free_y" 让每个分面自动适配自己的 Y 轴范围
  facet_wrap(~Feature, scales = "free_y", ncol = 3) + 
  theme_bw() +
  labs(title = "Feature Trends along Pseudotime",
       x = "Pseudotime", 
       y = "Z-score (Scaled Expression)") +
  theme(strip.text = element_text(size = 10, face = "bold"),
        panel.grid.minor = element_blank())

# 绘图：仅保留平滑曲线
p <- ggplot(data_long, aes(x = Pseudotime, y = Expression, color = Gene, fill = Gene)) +
  # 移除了 geom_point()，保持曲线的纯净度
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              size = 1.5, alpha = 0.2) + # alpha 控制置信区间的透明度
  scale_color_npg() +
  scale_fill_npg() +
  theme_classic() +
  theme(
    text = element_text(size = 12, family = "sans"),
    axis.line = element_line(size = 0.8),
    legend.position = c(0.8, 0.8), # 将图例移至右上角
    legend.title = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(x = "Pseudotime", y = "Normalized Expression")

print(p)

library(ggplot2)
library(ggsci) # 包含高质量配色方案
library(tidyr)
library(dplyr)

# 1. 准备数据
data_long <- read.table("NF-KB_VEGFA_IL10_pseudotime_cor.txt", header = TRUE, sep = "\t") %>%
  pivot_longer(cols = c("TNFA_NF_kB", "IL10", "VEGFA"), names_to = "Gene", values_to = "Expression")
# 绘图：仅保留平滑曲线
p <- ggplot(data_long, aes(x = Pseudotime, y = Expression, color = Gene, fill = Gene)) +
  # 移除了 geom_point()，保持曲线的纯净度
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              size = 1.5, alpha = 0.2) + # alpha 控制置信区间的透明度
  scale_color_npg() +
  scale_fill_npg() +
  theme_classic() +
  theme(
    text = element_text(size = 12, family = "sans"),
    axis.line = element_line(size = 0.8),
    legend.position = c(0.8, 0.8), # 将图例移至右上角
    legend.title = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(x = "Pseudotime", y = "Normalized Expression")

print(p)

########Enrichment pheatmap############
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
# 1. 读取并清洗数据
data <- read.delim("HGSOC_CAF_enrichment.txt", stringsAsFactors = FALSE)
# 去除 "HALLMARK_" 前缀
data$Description <- gsub("HALLMARK_", "", data$Description)
# 计算 -log10(p.adjust)
data$log10p <- -log10(data$p.adjust)
# 2. 转换为宽格式
mat_df <- data %>%
  select(Description, Cluster, log10p) %>%
  pivot_wider(names_from = Cluster, values_from = log10p, values_fill = 0)
# 转为矩阵
mat <- as.matrix(mat_df[,-1])
rownames(mat) <- mat_df$Description
# 3. 标准化 (Z-score)
# 注意：如果某通路在所有组别中数值都为0，scale会报错，建议加一个微小的数值处理
mat_norm <- t(scale(t(mat)))
# 4. 定义红蓝渐进色板 (Red-White-Blue)
# 红色代表高富集度，蓝色代表低富集度
my_palette <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)
# 5. 绘制热图
pheatmap(mat_norm,
         color = my_palette,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         main = "Standardized CAF Enrichment Pathways",
         border_color = NA,
         fontsize_row = 7,  # 适当减小字体以适应名称
         fontsize_col = 8)




#########ROC#########3
# 1. 读取数据
data <- read.table("ROC.txt", header = TRUE, sep = "\t")
library(timeROC)
library(pROC)
library(ggplot2)
library(ggsci)
# 1. 计算 TimeROC
# 注意：你的数据时间单位是天，1年=365.25天
times <- c(365.25, 3*365.25, 5*365.25)
res <- timeROC(T = data$OS.time, delta = data$OS, marker = data$Mph_03_FOLR2, 
               cause = 1, times = times, iid = TRUE)

# 2. 提取数据用于 ggplot
# 获取每个时间点的灵敏度和特异度数据
plot_data <- data.frame()
for(i in 1:length(times)){
  temp <- data.frame(
    FPR = res$FP[,i],
    TPR = res$TP[,i],
    Time = paste0("Year ", c(1, 3, 5)[i], " (AUC=", sprintf("%.3f", res$AUC[i]), ")")
  )
  plot_data <- rbind(plot_data, temp)
}

# 3. 绘制发表级图片
ggplot(plot_data, aes(x = FPR, y = TPR, color = Time)) +
  geom_line(linewidth = 1.2) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
  theme_classic() +
  scale_color_lancet() + # 使用兰克特医学杂志配色，非常适合SCI
  labs(x = "False Positive Rate (1-Specificity)", 
       y = "True Positive Rate (Sensitivity)") +
  theme(legend.position = c(0.75, 0.25),
        legend.background = element_rect(fill = NA),
        axis.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10))


#########TCGA OV immune score ############
raw_data <- read.table("Immune_score.txt", header = TRUE, sep = "\t", 
                       stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE)
data1<-read.table("TCGA_OV_TPM.txt", header = TRUE, sep = "\t", row.names = 1,
                  stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE)
# 2. 将数据框转为 List，去除空的单元格 (NA)
gene_sets <- lapply(raw_data, function(x) {
  # 去除空字符串或 NA 值
  genes <- x[x != "" & !is.na(x)]
  return(genes)
})

library(GSVA)
# 运行 ssGSEA
# data1 必须是矩阵格式 (Matrix)
ssgsea_results <- gsva(as.matrix(data1), 
                       gene_sets, 
                       method = "ssgsea", 
                       kcdf = "Gaussian", # 如果是log后的表达量用Gaussian，若是counts用Poisson
                       verbose = TRUE)


###########TF heatmap##############
# 加载必要的包
library(pheatmap)
library(dplyr)
library(tidyr)
# 1. 读取数据
# 假设你的文件名为 example.txt，分隔符为制表符
df <- read.table("HGSOC_Implant_macro_TF.txt", header = TRUE, 
                 sep = "\t", check.names = FALSE)
# 2. 数据聚合（计算每个 celltype 的平均 AUC）
# 这一步非常重要，因为你的范例中 Mph_08_MKI67 等类型出现了多次
df_avg <- df %>%
  group_by(celltype) %>%
  summarise(across(everything(), mean)) %>%
  as.data.frame()
# 将 celltype 设为行名
rownames(df_avg) <- df_avg$celltype
df_avg <- df_avg[, -1] # 移除第一列
# 3. 筛选高变异转录因子 (例如取标准差前 100 名)
# 这样可以过滤掉在所有巨噬细胞中表达都一样的 TF
tf_sd <- apply(df_avg, 2, sd)
top_tfs <- names(sort(tf_sd, decreasing = TRUE))[1:303]
df_plot <- df_avg[, top_tfs]
df_scaled <- t(scale(df_plot))
#######根据AUC筛选
# 1. 整理数据 (确保 celltype 为列名，其余为数值)
# 先按细胞类型取均值
df_avg <- aggregate(. ~ celltype, data = df, mean)
rownames(df_avg) <- df_avg$celltype
df_mat <- as.matrix(df_avg[, -1])
# 2. 核心：筛选 AUC > 0.2 的转录因子
# 我们寻找在“任何”一种细胞类型中 AUC > 0.2 的 TF
# 或者你可以改为 mean(AUC) > 0.2，取决于你的严苛程度
keep_tfs <- colnames(df_mat)[colMaxs(df_mat) > 0.2] 
df_filtered <- df_mat[, keep_tfs]
# 3. Z-score 标准化 (按行即 TF 进行标准化)
df_scaled <- t(scale(t(df_scaled)))
# 4. Z-score 标准化 (对行进行 scale)
# 2. 绘制热图
library(ComplexHeatmap)
library(circlize)
# 1. 确保你的数据结构正确
# df_plot 应该是：行名为细胞亚群，列名为转录因子
# 如果你的 df_plot 此时是：行是 TF，列是细胞，请先进行转置：
# df_plot <- t(df_plot)
# 2. 对矩阵的每一列（即每一个 TF）进行 Z-score 标准化
# 我们要看的是同一个 TF 在不同细胞类型间的相对变化
# 3. 截断极值 (增加对比度，防止极端值干扰)
df_scaled[df_scaled > 2] <- 2
df_scaled[df_scaled < -2] <- -2
# 4. 绘制热图
ht = Heatmap(t(df_scaled), 
             name = "TF Activity\n(Z-score)",
             col = colorRamp2(c(-2, 0, 2), c("#1F77B4", "white", "#D51F26")),
             # 行聚类（细胞亚群），列固定（TF 不聚类）
             cluster_rows = F, 
             clustering_method_rows = "ward.D2",
             cluster_columns = T, 
             # 标签设置
             row_names_gp = gpar(fontsize = 10),
             column_names_gp = gpar(fontsize = 6),
             column_names_rot = 90, # 旋转 TF 名称
             # 布局优化
             border = TRUE,
             rect_gp = gpar(col = "white", lwd = 0.5),
             column_title = "Transcription Factors",
             row_title = "Macrophage Subtypes")
draw(ht)
##########TF enrichment#########
library(clusterProfiler)
library(org.Hs.eg.db) # 如果是人类数据
library(enrichplot)
# 1. 读取数据
df <- read.table("clusters_enrichment.txt", header = TRUE, sep = "\t", check.names = FALSE)
df$gene <- trimws(df$gene) # 去除可能存在的隐藏空格
# 3. ID 转换
gene_convert <- bitr(df$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
df_final <- merge(df, gene_convert, by.x = "gene", by.y = "SYMBOL")
library(msigdbr)
# 获取 Hallmark 基因集
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, entrez_gene)
# 对所有簇进行 Hallmark 富集
h_res <- compareCluster(ENTREZID ~ cluster, data = df_final, 
                        fun = "enricher", 
                        qvalueCutoff = 1,
                        pvalueCutoff = 1,
                        TERM2GENE = m_t2g)
h_res<-as.data.frame(h_res)
go_res <- compareCluster(ENTREZID ~ cluster, data = df_final, 
                         fun = "enrichGO", 
                         OrgDb = org.Hs.eg.db, 
                         ont = "BP", 
                         pAdjustMethod = "BH", 
                         qvalueCutoff = 0.05,
                         pvalueCutoff = 0.05)
go_res<-as.data.frame(go_res)
# 绘制结果
dotplot(h_res)

# 1. 加载必要的 R 包
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)

# 2. 读取数据 (确保文件在当前工作目录)
data <- read.table("clusters_enrichment.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 3. 指定配色设定
macro_col <- c(
  "Mph_01_CCL4" = "#4D0085", "Mph_02_CSTK" = "#C77CFF",
  "Mph_03_FOLR2" = "#A47DC0", "Mph_04_GPNMB" = "#EEB6D4",
  "Mph_05_IL1B" = "#651222", "Mph_06_ISG15" = "#B7B7EB",
  "Mph_07_MARCO" = "#FF6A98", "Mph_08_MKI67" = "#629C35",
  "Mph_09_SLC2A1" = "#B6B63D", "Mph_10_TREM2" = "#FFE494"
)

# 4. 数据处理：前缀清理、显著性聚合与矩阵转换
plot_data <- data %>%
  # 剔除 HALLMARK_ 前缀
  dplyr::mutate(Description = gsub("HALLMARK_", "", Description)) %>%
  dplyr::group_by(Description, cluster) %>%
  dplyr::summarise(min_padj = min(p.adjust), .groups = 'drop') %>%
  dplyr::mutate(neg_log_padj = -log10(min_padj)) %>%
  dplyr::select(Description, cluster, neg_log_padj) %>%
  tidyr::pivot_wider(names_from = cluster, 
                     values_from = neg_log_padj, 
                     values_fill = list(neg_log_padj = 0)) %>%
  tibble::column_to_rownames(var = "Description")

mat <- as.matrix(plot_data)

# 5. 准备列注释信息
anno_df <- data %>%
  dplyr::select(cluster, celltype) %>%
  dplyr::distinct() %>%
  tibble::column_to_rownames(var = "cluster")

# 统一名称：确保 anno_df 与 macro_col 的 key 完全匹配
anno_df$celltype <- gsub("Mph1_", "Mph_", anno_df$celltype)

# 确保注释行顺序与 mat 列顺序一致
anno_df <- anno_df[colnames(mat), , drop = FALSE]

# 6. 构建热图注释与颜色映射
col_anno <- HeatmapAnnotation(
  CellType = anno_df$celltype,
  col = list(CellType = macro_col), 
  annotation_name_side = "left"
)

col_fun = colorRamp2(c(0, max(mat, na.rm = TRUE)/2, max(mat, na.rm = TRUE)), 
                     c("#F7F7F7", "#DDA7A5", "#A35E60"))

# anno_df 是你之前提取的包含 cluster 和 celltype 的数据框
anno_df_sorted <- anno_df[order(anno_df$celltype), , drop = FALSE]
# 2. 获取排好序的 cluster 顺序
sorted_clusters <- rownames(anno_df_sorted)
# 3. 绘制热图
ht <- Heatmap(mat,
              name = "-log10(P)",
              col = col_fun,
              top_annotation = col_anno,
              cluster_rows = T,
              cluster_columns = FALSE,      # 【关键点】：关闭自动聚类
              column_order = sorted_clusters, # 【关键点】：强制使用我们排好序的 cluster 顺序
              row_names_gp = gpar(fontsize = 9, fontface = "italic"),
              column_names_gp = gpar(fontsize = 10),
              column_title = "Pathway Enrichment by Macrophage Subset",
              border = TRUE,
              rect_gp = gpar(col = "white", lwd = 1)
)

draw(ht, merge_legend = TRUE)



# -----------------------scTenifoldKnk----------------------------------
# 检查老板给的基因到底是哪个
target_gene <-"FOSB"#这个gene要换你自己的
if(!target_gene %in% rownames(filtered_counts)) {
  # 如果没有 目标基因，再检查是不是真的叫 目标基因
  if("FOSB"%in% rownames(filtered_counts)) {
    target_gene <-"FOSB"
  }else{
    stop("警告：目标基因 和 目标基因 都不在过滤后的矩阵中！请检查基因名或降低过滤阈值。")
  }
}
print(paste("锁定敲除靶点：", target_gene))
#检查不存在的内容
# 1. 检查原始矩阵 (epi_matrix) 中到底有没有这个基因？
"FOSB"%in% rownames(counts_matrix)
# 3. 运行虚拟敲除
# 警告：这一步涉及大量的流形网络计算，建议在服务器或内存较大的电脑上运行
# 我们假设敲除核心失能转录因子 EGR2
set.seed(123)
ko_result <- scTenifoldKnk(
  countMatrix = filtered_counts,
  gKO ="gene", # 目标敲除基因
  nc_nNet = 10, # 构建随机网络的数量，默认10
  nc_nCells = 500,# 每次抽样细胞数，如果你的细胞少于500，需调小此值
  td_K = 3 # 张量分解的维度
)
# 4. 提取差异分析结果
diff_regulation <- ko_result_FOSB_20260316$diffRegulation
# 筛选出显著受 目标基因 敲除影响的基因 (FDR < 0.05)
sig_changes <- subset(diff_regulation, p.value < 0.05)
write.csv(sig_changes,"Virtual_KO_Significant_Genes.csv")
library(clusterProfiler)
library(msigdbr)
library(org.Hs.eg.db)
library(dplyr)
library(enrichplot)

# 1. 加载数据
# 假设你的文件名是 HGSOC_FOLR2_Implant_scTenifoldKnk.txt
df <- read.table("F:/HGSOC/single_cell_dataset/FOLR2文章/Macrophage/HGSOC_FOLR2_Implant_scTenifoldKnk.txt", header = TRUE, sep = "\t")

# 2. 预处理：剔除敲除基因 FOSB 并按 Z-score 降序排列
# 注意：一定要剔除敲除基因自身，否则它巨大的 Z-score 会干扰 GSEA 计算
gene_list_df <- df %>%
  filter(gene != "FOSB") %>% 
  arrange(desc(FC))

# 构建 GSEA 专用的命名向量 (Named Vector)
gene_list <- gene_list_df$FC
names(gene_list) <- gene_list_df$gene

# ----------------------------------------------------------------              
# 3. Hallmark 基因集分析
# ----------------------------------------------------------------
# 获取人(Homo sapiens)的 Hallmark 基因集
h_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

gsea_hallmark <- GSEA(gene_list, TERM2GENE = h_t2g, pvalueCutoff = 1)
gsea_hallmark<-as.data.frame(gsea_hallmark)
# ----------------------------------------------------------------
# 4. GO-BP (Biological Process) 分析
# ----------------------------------------------------------------
gsea_go_bp <- gseGO(geneList = gene_list,
                    OrgDb = org.Hs.eg.db,
                    keyType = "SYMBOL",
                    ont = "BP",
                    pvalueCutoff = 0.05)
gsea_go_bp <-as.data.frame(gsea_go_bp )
# ----------------------------------------------------------------
# 5. KEGG 分析 (需要将 Symbol 转换为 Entrez ID)
# ----------------------------------------------------------------
genes_entrez <- bitr(names(gene_list), fromType = "SYMBOL", 
                     toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# 合并 ID 转换结果并保留对应的 Z-score
gene_list_entrez_df <- data.frame(SYMBOL = names(gene_list), Z = gene_list) %>%
  inner_join(genes_entrez, by = "SYMBOL") %>%
  arrange(desc(Z))

gene_list_entrez <- gene_list_entrez_df$Z
names(gene_list_entrez) <- gene_list_entrez_df$ENTREZID

gsea_kegg <- gseKEGG(geneList = gene_list_entrez,
                     organism = 'hsa', # 人类编号为 hsa
                     pvalueCutoff = 0.05)

# ----------------------------------------------------------------
# 6. 结果可视化示例
# ----------------------------------------------------------------

# 气泡图展示 Hallmark 结果
dotplot(gsea_hallmark, showCategory = 15, split = ".sign") + facet_grid(.~.sign)

# 绘制最显著的一条通路图
gseaplot2(gsea_hallmark, 
          geneSetID = 1,
          title = gsea_hallmark$Description[1])

# 保存结果
write.csv(as.data.frame(gsea_hallmark), "GSEA_Hallmark_Results.csv")
write.csv(as.data.frame(gsea_go_bp), "GSEA_GO_BP_Results.csv")
write.csv(as.data.frame(gsea_kegg), "GSEA_KEGG_Results.csv")
###########survival pheatmap##########
library(pheatmap)

# 1. 读取数据
data <- read.table("survival_pheatmap.txt", header = TRUE, sep = "\t", check.names = FALSE)

# 2. 提取数值并标准化 (确保从第 6 列开始)
mat_values <- as.matrix(data[, 6:ncol(data)])
rownames(mat_values) <- data$Sample
mat_scaled <- t(scale(mat_values))
limit <- 2
mat_scaled[mat_scaled > limit] <- limit
mat_scaled[mat_scaled < -limit] <- -limit

# 3. 构造注释数据框 (彻底摒弃自动转换)
# 我们直接手动构建每一列，确保没有任何隐藏的 Factor Level
ann_df <- data.frame(
  Dataset = as.character(data$Dataset),
  Status  = as.character(data$Status),
  Stage   = as.character(data$Stage),
  Grade   = as.character(data$Grade),
  row.names = data$Sample,
  stringsAsFactors = FALSE
)

# 【核心步骤】手动强制清洗所有异常值，确保它们只落在我们定义的范围内
# 这一步会把所有不在你定义列表里的值（比如空格、NA、nan）全部强制变成 "Unknown"
safe_assign <- function(vec, allowed_values) {
  vec <- trimws(as.character(vec))
  vec[!(vec %in% allowed_values)] <- "Unknown"
  return(vec)
}

ann_df$Dataset <- safe_assign(ann_df$Dataset, c("TCGA_OV", "GSE63885", "GSE13876", "GSE26193", "GSE31245"))
ann_df$Status  <- safe_assign(ann_df$Status,  c("Alive", "Dead"))
ann_df$Stage   <- safe_assign(ann_df$Stage,   c("I", "II", "III", "IV"))
ann_df$Grade   <- safe_assign(ann_df$Grade,   c("G1", "G2", "G3", "G4"))

# 4. 定义颜色方案 (必须包含 "Unknown")
ann_colors = list(
  Dataset = c(TCGA_OV = "#FF34B3", GSE63885 = "#BC8F8F", GSE13876 = "#20B2AA", 
              GSE26193 = "#00F5FF", GSE31245 = "#FFA500"),
  Status  = c(Alive = "#377EB8", Dead = "#E41A1C", Unknown = "grey90"),
  Stage   = c("I" = "#DEEBF7", "II" = "#9ECAE1", "III" = "#4292C6", "IV" = "#084594", "Unknown" = "grey90"),
  Grade   = c("G1" = "#FEE0D2", "G2" = "#FC9272", "G3" = "#DE2D26", "G4" = "#A50F15", "Unknown" = "grey90")
)

# 5. 颜色梯度
my_colors <- colorRampPalette(c("#003399", "white", "#990000"))(100)

# 6. 绘图
pheatmap(mat_scaled, 
         annotation_col = ann_df,
         annotation_colors = ann_colors,
         color = my_colors,
         cluster_rows = F, 
         cluster_cols = TRUE,
         show_colnames = FALSE,
         border_color = NA,
         fontsize_row = 9,
         main = "Cell Proportion Heatmap (Final Protection Mode)")

##############################
# 1. 确保原始数据矩阵是：行=样本，列=细胞
# 假设 data 里的 Sample 是样本名，从第 6 列开始是数值
raw_mat <- as.matrix(data[, 6:ncol(data)])
rownames(raw_mat) <- data$Sample

# 2. 按数据集进行内部标准化
# 我们先创建一个空矩阵来存结果
mat_scaled_final <- matrix(NA, nrow = nrow(raw_mat), ncol = ncol(raw_mat),
                           dimnames = list(rownames(raw_mat), colnames(raw_mat)))

datasets <- unique(data$Dataset)

for (ds in datasets) {
  # 提取属于该数据集的行索引
  idx <- which(data$Dataset == ds)
  
  # 对该子集进行标准化
  # 如果子集只有1个样本，scale会失效，这里做个判断
  if (length(idx) > 1) {
    sub_mat <- raw_mat[idx, , drop = FALSE]
    # scale 默认对列进行标准化
    scaled_sub <- scale(sub_mat)
    # 处理因为某列全相等导致的 NaN
    scaled_sub[is.na(scaled_sub)] <- 0
    mat_scaled_final[idx, ] <- scaled_sub
  } else {
    # 只有一个样本的数据集，直接设为 0（平均水平）
    mat_scaled_final[idx, ] <- 0
  }
}

# 3. 此时 mat_scaled_final 是 [样本 x 细胞]
# pheatmap 需要 [细胞 x 样本]，所以这里执行转置
mat_plot <- t(mat_scaled_final)

# 4. 关键检查：现在的维度是多少？
print(paste("最终绘图矩阵行数(细胞):", nrow(mat_plot)))
print(paste("最终绘图矩阵列数(样本):", ncol(mat_plot)))

# 5. 设置截断和绘图
limit <- 1.5
mat_plot[mat_plot > limit] <- limit
mat_plot[mat_plot < -limit] <- -limit

# 确保注释行名一致
ann_df_plot <- ann_df[colnames(mat_plot), , drop = FALSE]

# 6. 绘图
my_colors <- colorRampPalette(c("#003399", "white", "#990000"))(100)
my_breaks <- seq(-limit, limit, length.out = 101)

pheatmap(mat_plot, 
         annotation_col = ann_df_plot,
         annotation_colors = ann_colors,
         color = my_colors,
         breaks = my_breaks,
         cluster_rows = FALSE, 
         cluster_cols = TRUE,
         show_colnames = FALSE,
         border_color = NA,
         fontsize_row = 9,
         main = "Cell Proportion Heatmap (Within-Dataset Normalized)")


########ICI immunotherapy dataset############
# 加载包
library(GSVA)
library(GSEABase)
library(limma)
library(matrixStats)
df <- read.table("TCGA_primary_relapse.txt", sep = "\t", header = TRUE, 
                 quote = "", row.names = 1, check.names = FALSE)
my_geneset <- list(
  "Mph_03_FOLR2" = c('PDK4',	'FUCA1',	'F13A1',	'TFRC',	'ICAM1',	'KLF4',	'MIDN',	
                     'LMNA',	'SLC25A44',	'FGFR1',	'MAN1A1',	'SLCO2B1',	'CFD',	'EPAS1',	'MS4A7',
                     'FCGR2A',	'GPR34',	'FGL2',	'PDGFC',	'GGTA1',	'STAB1',	'MTSS1',	'IGF1',	
                     'LILRB5',	'MAF',	'FOLR2',	'ALDH1A1',	'SGMS1',	'ME1',	'TMEM37',	'PRNP',	
                     'FAM20A',	'FOXO3',	'RASGEF1B',	'KIF1B',	'KLF9',	'MAFB',	'SNX9',	'MCL1',	'SH2B3',	'ABCC5',	'KCNQ1OT1',	
                     'NFIA',	'DDX3X',	'ARL4C',	'CBX3',	'CDKN1A',	'MCOLN1',	'KCTD12',	'EMB',
                     'ATF6',	'GYPC',	'RBM47',	'PCF11',	'TRIB1',	'MYLIP',	'WDR45B',	'ELF1',	'AMD1',
                     'AFF4',	'IL6ST',	'TBC1D14',	'CHKA',	'PLEKHG2',	'EPS15',	'PRKACB',	
                     'LINC-PINT',	'SEMA4A',	'OSBPL1A',	'MGST3',	'TPCN1',	'C3AR1',	'RBMS1',
                     'ATP2A2',	'DYNC1H1',	'KLF7',	'EGR2',	'NEU1',	'ZBTB20',	'STX4',	'DTX3L',
                     'FAM53C',	'MAPK6',	'GATM',	'SLC1A3',	'CLEC7A',	'BHLHE41',	'ORMDL2',	'HAVCR2',	'GAS7',	'PURB',	'NCOA4',
                     'B3GNT5',	'FERMT3',	'PLEKHO2',	'ST3GAL1',	'DNAJC8',	'PDGFB',
                     'HOMER3',	'MKNK1',	'FAM133B',	'DPH3',	'CD84',	'PSMD11',	'LY96',	'CTSZ',
                     'RBPJ',	'TACC1',	'TPT1',	'AKIRIN2',	'CLN8',	'MTMR6',	'SLC11A2',
                     'PLEKHM2',	'ZFR',	'HEXA',	'GADD45G',	'YTHDF3',	'PPP2R3C',	'ITPRIP',	'SLTM',	'SH3BGRL',	'DDX18',
                     'DNAJB6',	'LPXN',	'DDX24',	'WDR33',	'NCF4',	'ARID4B',	'RECQL',	'CLTC',	
                     'MPDU1',	'GTF2F1',	'CD4',	'TET2',	'NKTR',	'ZMYM2',	'UBE2D3',	'USO1',	'SLC8B1',	
                     'OGT',	'ARRDC3',	'HECA',	'FEZ2',	'GNPDA1',	'TRA2B',	'CAPZA2',	'SDSL',	'AHCYL1',	
                     'MTCH1',	'BLOC1S6',	'HNRNPC',	'SH3TC1',	'PPP4R3A',	'RABGEF1',	'MPHOSPH8',	'AHI1',	'LPIN2',	'PARVB',	'TTC3',	'BTG2',	'MKLN1',	'GLA',	'MXD4',	'DHX15',	
                     'ADAM17',	'MGST2',	'DYNLT3',	'LGALS8',	'TM9SF2',	'PEPD',	'PDCD6IP',	'DDIT3',	'AGO2',	'DNAJB14',	'COQ10B',	'CNOT2',	'SNX2',	'YME1L1',	'DCTN4',	'EHD1',	'TAGAP',	'UBE3A',	'PCM1',	'HERC1',
                     'KLF3',	'GLB1',	'TANK',	'GTF2B',	'PYGL'
)
)
# 1. 设置路径与获取文件列表
dir_path <- "F:/Pancancer_bulk_datasets/ICI_Data_Export/ICI_exp" # 请根据实际路径修改
files <- list.files(dir_path, pattern = "\\.csv$", full.names = TRUE)
library(data.table)
# 2. 导入你的基因集 (可以是 .gmt 文件或 list 对象)
# 假设你有一个包含标志性基因集的 list: my_genesets
# my_genesets <- GSEABase::getGmt("your_path/h.all.v2023.1.Hs.symbols.gmt")

# 3. 循环遍历处理
score_list <- list()

for (f in files) {
  dataset_name <- tools::file_path_sans_ext(basename(f))
  message("Processing: ", dataset_name)
  
  # 读取表达矩阵 (假设第一列是 Gene Symbol)
  # 使用 fread 速度最快，适合处理你图中几万 KB 的文件
  exp_mat <- fread(f, data.table = FALSE)
  
  # 数据预处理：去重、转为矩阵
  exp_mat <- exp_mat[!duplicated(exp_mat[[1]]), ]
  rownames(exp_mat) <- exp_mat[[1]]
  exp_mat <- as.matrix(exp_mat[, -1])
  
  # 运行 ssGSEA (GSVA 1.50+ 版本语法)
  # 如果是旧版本，参数名为 method='ssgsea'
  ssgsea_scores <- gsva(
    expr = exp_mat,
    gset.idx.list = my_geneset, 
    method = "ssgsea",
    kcdf = "Gaussian", # 如果是 log2(TPM+1) 使用 Gaussian，如果是 Count 使用 Poisson
    abs.ranking = FALSE,
    parallel.sz = 8    # 开启多线程
  )
  
  # 保存结果到列表
  score_list[[dataset_name]] <- ssgsea_scores
  
  # 可选：立即写出到本地，防止内存溢出
  write.csv(ssgsea_scores, paste0(dataset_name, "_ssGSEA.csv"))
}









