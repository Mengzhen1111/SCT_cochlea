object1_anno <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\E17.5_anno\\E17_SCT_R_anno.Rds")
object2_anno <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\E17.5_anno\\E17_SCT_L_anno.Rds")
object3_anno <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\P8_anno\\P8_SCT_Up_anno.Rds")
object4_anno <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\P8_anno\\P8_SCT_Down_anno.Rds")
object6_anno <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\Adult_anno\\Adult_SCT_Right_anno.Rds")
object3_anno$sample<-"P8_R"
object4_anno$sample<-"P8_L"

object6_anno$sample<-"Adult_R"
object1_anno <- PercentageFeatureSet(object1_anno, "^mt-", col.name = "percent_mito")
object2_anno <- PercentageFeatureSet(object2_anno, "^mt-", col.name = "percent_mito")
object3_anno <- PercentageFeatureSet(object3_anno, "^mt-", col.name = "percent_mito")
object4_anno <- PercentageFeatureSet(object4_anno, "^mt-", col.name = "percent_mito")
object6_anno <- PercentageFeatureSet(object6_anno, "^mt-", col.name = "percent_mito")

##提取medata信息
obj_list <- list(object1_anno, object2_anno, object3_anno, object4_anno, object6_anno)

# 2. 定义要提取的列
cols_to_extract <- c("sample", "nCount_Spatial", "nFeature_Spatial", 
                     "percent_mito", "celltype", "region_annotation")

# 3. 批量提取 metadata
metadata_list <- lapply(obj_list, function(obj) {
  df <- FetchData(obj, vars = cols_to_extract)
  df$barcode <- rownames(df)  # 添加 barcode 列便于追踪来源
  return(df)
})

# 4. 合并所有数据框（按行拼接）
merged_metadata <- do.call(rbind, metadata_list)
write.csv(merged_metadata,"E:\\SCT\\data\\投稿\\CB\\Fix table\\S1 File allbarcode.csv")
