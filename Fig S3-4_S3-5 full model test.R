#Fig3 SGN梯度差异分析
library(monocle)
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyverse)
library(reshape2)
library(cluster)
library(tibble)
library(celldex)
library(patchwork)
library(RColorBrewer)
library(semla)
library(ggforce)
library(ggplot2)
library(cowplot)
library(scRNAtoolVis)
library(COSG)
library(readxl)
library(tidyverse)
library(RColorBrewer)
library(ComplexHeatmap)
library(ggridges)
setwd("E:\\SCT\\data\\投稿\\CB\\补分析\\分区\\pseudotime_score\\只分析三个样本\\limma_results")
########################E17.5 SGN Pseudotime###############################
cds <- readRDS("E:\\SCT\\data\\投稿\\CB\\Fix\\拟时序分析\\SCT_Neu_Pseutime\\SCT_Neu_pseu_new2.Rds")
cell_Pseudotime <- data.frame(pData(cds)$Pseudotime)
rownames(cell_Pseudotime) <- rownames(pData(cds))
plot_cell_trajectory(cds, color_by = "group")+
  tidydr::theme_dr(xlength = 0.2, ylength = 0.2,arrow = arrow(length = unit(0.2, "inches"),type = "closed")) +
  theme(panel.grid = element_blank(),
        axis.title = element_text(face = 2,hjust = 0.03))
old_ids <- rownames(pData(cds))
new_ids <- gsub("^(E17_|P8_|Adult_)", "", old_ids)

rownames(cell_Pseudotime)  <- new_ids

object2 <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\E17.5_anno\\E17_SCT_L_anno.Rds")
object2[['Pseudotime']] <- 0
object2[['Pseudotime']][rownames(cell_Pseudotime),] <- cell_Pseudotime
saveRDS(object2,"E:\\SCT\\data\\投稿\\CB\\补分析\\E17.5_anno\\E17_SCT_L_anno.Rds")

object4 <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\P8_anno\\P8_SCT_Down_anno.Rds")
object4[['Pseudotime']] <- 0
object4[['Pseudotime']][rownames(cell_Pseudotime),] <- cell_Pseudotime
saveRDS(object4,"E:\\SCT\\data\\投稿\\CB\\补分析\\P8_anno\\P8_SCT_Down_anno.Rds")

object6 <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\Adult_anno\\Adult_SCT_Right_anno.Rds")
object6[['Pseudotime']] <- 0
object6[['Pseudotime']][rownames(cell_Pseudotime),] <- cell_Pseudotime
saveRDS(object6,"E:\\SCT\\data\\投稿\\CB\\补分析\\Adult_anno\\Adult_SCT_Right_anno.Rds")


##正式分析
object2 <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\E17.5_anno\\E17_SCT_L_anno.Rds")

object4 <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\P8_anno\\P8_SCT_Down_anno.Rds")

object6 <- readRDS("E:\\SCT\\data\\投稿\\CB\\补分析\\Adult_anno\\Adult_SCT_Right_anno.Rds")
spatial_gene <- read_xlsx("E:\\SCT\\data\\投稿\\CB\\补分析\\分区\\pseudotime_score\\只分析三个样本\\Spatial_genes.xlsx")

##E17.5 data
Idents(object2)<- object2$celltype
Neu <- subset(object2,idents="Neuron")
metadata <- Neu@meta.data
metadata$cell_id <- rownames(metadata)
metadata$region_annotation <- factor(metadata$region_annotation, 
                                     levels = c("Middle_Neuron","Basal_Neuron","Apex_Neuron"))
metadata<- metadata[,c(11,9,10)]
metadata$cell_id<-rownames(metadata)
##提取表达信息
expression_matrix <- GetAssayData(Neu, assay = "Spatial", layer = "data")
expression_df <- as.data.frame(t(as.matrix(expression_matrix)))
genes_to_test <- intersect(spatial_gene$E17.5,colnames(expression_df))
expression_df <- expression_df[, genes_to_test, drop = FALSE]
expression_df$cell_id <- rownames(expression_df)
data <- metadata %>%left_join(expression_df, by = "cell_id")
##可视化 pseudotime分布规律
ggplot(data, aes(x = Pseudotime, y = region_annotation, fill = region_annotation)) +
  geom_density_ridges(alpha = 0.7, scale = 1.2) +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "The Pseudotime score of E17.5",
    x = "Pseudotime"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.background = element_blank(),
    legend.position = "none",
    axis.text = element_text(size = 10),
    axis.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )
ggsave("E17.5_Right_Neuron_pseudotime_region_score_ridge_plot.pdf",width = 5,height = 4)

#完整拟合（Region + Pseudotime_stage）
# ============================================================================

results_full <- data.frame()
results_pseudotime <- data.frame()
results_full_all <- data.frame()

for (gene in genes_to_test) {
  # 检查基因表达量
  if (sum(data[[gene]] > 0, na.rm = TRUE) < 5) {
    cat(paste0("跳过基因 ", gene, " (表达量过低)\n"))
    next
  }
  
  # 单样本：移除 (1 | sample) 随机效应
  formula <- as.formula(paste0("`", gene, "` ~ region_annotation + Pseudotime"))
  
  tryCatch({
    # 使用lm代替lmer（单样本无需混合效应模型）
    model <- lm(formula, data = data)
    
    # 提取所有固定效应
    coef_summary <- summary(model)$coefficients
    coef_df <- as.data.frame(coef_summary)
    coef_df$Term <- rownames(coef_df)
    coef_df$Gene <- gene
    colnames(coef_df) <- c("Estimate", "Std_Error", "t_value", "p_value", "Term", "Gene")
    results_full_all <- rbind(results_full_all, coef_df)
    
    # 提取Region的固定效应
    region_effects <- coef_summary[grep("^region_annotation", rownames(coef_summary)), , drop = FALSE]
    if (nrow(region_effects) > 0) {
      for (i in 1:nrow(region_effects)) {
        temp <- data.frame(
          Gene = gene,
          Effect_Type = "Region",
          Term = rownames(region_effects)[i],
          Estimate = region_effects[i, "Estimate"],
          Std_Error = region_effects[i, "Std. Error"],
          t_value = region_effects[i, "t value"],
          p_value = region_effects[i, "Pr(>|t|)"]
        )
        results_full <- rbind(results_full, temp)
      }
    }
    
    # 提取Pseudotime效应
    pseudo_effects <- coef_summary[grep("^Pseudotime$", rownames(coef_summary)), , drop = FALSE]
    if (nrow(pseudo_effects) > 0) {
      for (i in 1:nrow(pseudo_effects)) {
        temp <- data.frame(
          Gene = gene,
          Effect_Type = "Pseudotime",
          Term = rownames(pseudo_effects)[i],
          Estimate = pseudo_effects[i, "Estimate"],
          Std_Error = pseudo_effects[i, "Std. Error"],
          t_value = pseudo_effects[i, "t value"],
          p_value = pseudo_effects[i, "Pr(>|t|)"]
        )
        results_pseudotime <- rbind(results_pseudotime, temp)
      }
    }
    
  }, error = function(e) {
    cat(paste0("基因 ", gene, " 分析失败: ", e$message, "\n"))
  })
}

# 多重比较校正
results_pseudotime$p_adj <- p.adjust(results_pseudotime$p_value, method = "BH")
results_full <- results_full %>%
  group_by(Term) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

results_full_all <- results_full_all %>%
  group_by(Term) %>%
  mutate(p_adj = if (dplyr::first(Term) == "(Intercept)") NA_real_
         else p.adjust(p_value, method = "BH")) %>%
  ungroup()

region_sig <- unique(results_full[results_full$p_value<0.05,]$Gene)
pseu_sig <- results_pseudotime[results_pseudotime$p_value<0.05,]$Gene
both_sig <- intersect(region_sig,pseu_sig)
region_sig_only <- setdiff(region_sig,pseu_sig)
pseu_sig_only <- setdiff(pseu_sig,region_sig)
neither <- setdiff(results_pseudotime$Gene,union(region_sig,pseu_sig))

results_full_all <- results_full_all %>%
  mutate(
    Classification = case_when(
      Gene %in% both_sig ~ "Both (Region + Pseudo)",
      Gene %in% region_sig_only ~ "Region Only",
      Gene %in% pseu_sig_only ~ "Pseudo Only",
      TRUE ~ "Neither"
    )
  )

write.csv(results_pseudotime,"E17.5_Right_full_Model_pseudotime_effect_Results.csv", row.names = FALSE)
write.csv(results_full,"E17.5_Right_full_Model_spatial_effect_Results.csv", row.names = FALSE)
write.csv(results_full_all,"E17.5_Right_full_Model_Results.csv", row.names = FALSE)


###P8 data
Idents(object4)<- object4$celltype
Neu <- subset(object4,idents="Neuron")
metadata <- Neu@meta.data
metadata$cell_id <- rownames(metadata)
metadata$region_annotation <- factor(metadata$region_annotation, 
                                     levels = c("Middle_Neuron","Basal_Neuron","Apex_Neuron"))
metadata<- metadata[,c(11,9,10)]
metadata$cell_id<-rownames(metadata)
##提取表达信息
expression_matrix <- GetAssayData(Neu, assay = "Spatial", layer = "data")
expression_df <- as.data.frame(t(as.matrix(expression_matrix)))
genes_to_test <- intersect(spatial_gene$P8,colnames(expression_df))
expression_df <- expression_df[, genes_to_test, drop = FALSE]
expression_df$cell_id <- rownames(expression_df)
data <- metadata %>%left_join(expression_df, by = "cell_id")

##可视化 pseudotime分布规律
ggplot(data, aes(x = Pseudotime, y = region_annotation, fill = region_annotation)) +
  geom_density_ridges(alpha = 0.7, scale = 1.2) +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "The Pseudotime score of P8",
    x = "Pseudotime"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.background = element_blank(),
    legend.position = "none",
    axis.text = element_text(size = 10),
    axis.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )
ggsave("P8_Right_Neuron_pseudotime_region_score_ridge_plot.pdf",width = 5,height = 4)

#完整拟合（Region + Pseudotime_stage）
# ============================================================================

results_full <- data.frame()
results_pseudotime <- data.frame()
results_full_all <- data.frame()

for (gene in genes_to_test) {
  # 检查基因表达量
  if (sum(data[[gene]] > 0, na.rm = TRUE) < 5) {
    cat(paste0("跳过基因 ", gene, " (表达量过低)\n"))
    next
  }
  
  # 单样本：移除 (1 | sample) 随机效应
  formula <- as.formula(paste0("`", gene, "` ~ region_annotation + Pseudotime"))
  
  tryCatch({
    # 使用lm代替lmer（单样本无需混合效应模型）
    model <- lm(formula, data = data)
    
    # 提取所有固定效应
    coef_summary <- summary(model)$coefficients
    coef_df <- as.data.frame(coef_summary)
    coef_df$Term <- rownames(coef_df)
    coef_df$Gene <- gene
    colnames(coef_df) <- c("Estimate", "Std_Error", "t_value", "p_value", "Term", "Gene")
    results_full_all <- rbind(results_full_all, coef_df)
    
    # 提取Region的固定效应
    region_effects <- coef_summary[grep("^region_annotation", rownames(coef_summary)), , drop = FALSE]
    if (nrow(region_effects) > 0) {
      for (i in 1:nrow(region_effects)) {
        temp <- data.frame(
          Gene = gene,
          Effect_Type = "Region",
          Term = rownames(region_effects)[i],
          Estimate = region_effects[i, "Estimate"],
          Std_Error = region_effects[i, "Std. Error"],
          t_value = region_effects[i, "t value"],
          p_value = region_effects[i, "Pr(>|t|)"]
        )
        results_full <- rbind(results_full, temp)
      }
    }
    
    # 提取Pseudotime效应
    pseudo_effects <- coef_summary[grep("^Pseudotime$", rownames(coef_summary)), , drop = FALSE]
    if (nrow(pseudo_effects) > 0) {
      for (i in 1:nrow(pseudo_effects)) {
        temp <- data.frame(
          Gene = gene,
          Effect_Type = "Pseudotime",
          Term = rownames(pseudo_effects)[i],
          Estimate = pseudo_effects[i, "Estimate"],
          Std_Error = pseudo_effects[i, "Std. Error"],
          t_value = pseudo_effects[i, "t value"],
          p_value = pseudo_effects[i, "Pr(>|t|)"]
        )
        results_pseudotime <- rbind(results_pseudotime, temp)
      }
    }
    
  }, error = function(e) {
    cat(paste0("基因 ", gene, " 分析失败: ", e$message, "\n"))
  })
}

# 多重比较校正
results_pseudotime$p_adj <- p.adjust(results_pseudotime$p_value, method = "BH")
results_full <- results_full %>%
  group_by(Term) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

results_full_all <- results_full_all %>%
  group_by(Term) %>%
  mutate(p_adj = if (dplyr::first(Term) == "(Intercept)") NA_real_
         else p.adjust(p_value, method = "BH")) %>%
  ungroup()

region_sig <- unique(results_full[results_full$p_value<0.05,]$Gene)
pseu_sig <- results_pseudotime[results_pseudotime$p_value<0.05,]$Gene
both_sig <- intersect(region_sig,pseu_sig)
region_sig_only <- setdiff(region_sig,pseu_sig)
pseu_sig_only <- setdiff(pseu_sig,region_sig)
neither <- setdiff(results_pseudotime$Gene,union(region_sig,pseu_sig))

results_full_all <- results_full_all %>%
  mutate(
    Classification = case_when(
      Gene %in% both_sig ~ "Both (Region + Pseudo)",
      Gene %in% region_sig_only ~ "Region Only",
      Gene %in% pseu_sig_only ~ "Pseudo Only",
      TRUE ~ "Neither"
    )
  )

write.csv(results_pseudotime,"P8_Right_full_Model_pseudotime_effect_Results.csv", row.names = FALSE)
write.csv(results_full,"P8_Right_full_Model_spatial_effect_Results.csv", row.names = FALSE)
write.csv(results_full_all,"P8_Right_full_Model_Results.csv", row.names = FALSE)



##Adult data
Idents(object6)<- object6$celltype
Neu <- subset(object6,idents="Neuron")
metadata <- Neu@meta.data
metadata$cell_id <- rownames(metadata)
metadata$region_annotation <- factor(metadata$region_annotation, 
                                     levels = c("Middle_Neuron","Basal_Neuron","Apex_Neuron"))
metadata<- metadata[,c(11,9,10)]
metadata$cell_id<-rownames(metadata)
##提取表达信息
expression_matrix <- GetAssayData(Neu, assay = "Spatial", layer = "data")
expression_df <- as.data.frame(t(as.matrix(expression_matrix)))
genes_to_test <- intersect(spatial_gene$Adult,colnames(expression_df))
expression_df <- expression_df[, genes_to_test, drop = FALSE]
expression_df$cell_id <- rownames(expression_df)
data <- metadata %>%left_join(expression_df, by = "cell_id")
##可视化 pseudotime分布规律
ggplot(data, aes(x = Pseudotime, y = region_annotation, fill = region_annotation)) +
  geom_density_ridges(alpha = 0.7, scale = 1.2) +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "The Pseudotime score of Adult",
    x = "Pseudotime"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.background = element_blank(),
    legend.position = "none",
    axis.text = element_text(size = 10),
    axis.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )
ggsave("Adult_Right_Neuron_pseudotime_region_score_ridge_plot.pdf",width = 5,height = 4)



#完整拟合（Region + Pseudotime_stage）
# ============================================================================

results_full <- data.frame()
results_pseudotime <- data.frame()
results_full_all <- data.frame()

for (gene in genes_to_test) {
  # 检查基因表达量
  if (sum(data[[gene]] > 0, na.rm = TRUE) < 5) {
    cat(paste0("跳过基因 ", gene, " (表达量过低)\n"))
    next
  }
  
  # 单样本：移除 (1 | sample) 随机效应
  formula <- as.formula(paste0("`", gene, "` ~ region_annotation + Pseudotime"))
  
  tryCatch({
    # 使用lm代替lmer（单样本无需混合效应模型）
    model <- lm(formula, data = data)
    
    # 提取所有固定效应
    coef_summary <- summary(model)$coefficients
    coef_df <- as.data.frame(coef_summary)
    coef_df$Term <- rownames(coef_df)
    coef_df$Gene <- gene
    colnames(coef_df) <- c("Estimate", "Std_Error", "t_value", "p_value", "Term", "Gene")
    results_full_all <- rbind(results_full_all, coef_df)
    
    # 提取Region的固定效应
    region_effects <- coef_summary[grep("^region_annotation", rownames(coef_summary)), , drop = FALSE]
    if (nrow(region_effects) > 0) {
      for (i in 1:nrow(region_effects)) {
        temp <- data.frame(
          Gene = gene,
          Effect_Type = "Region",
          Term = rownames(region_effects)[i],
          Estimate = region_effects[i, "Estimate"],
          Std_Error = region_effects[i, "Std. Error"],
          t_value = region_effects[i, "t value"],
          p_value = region_effects[i, "Pr(>|t|)"]
        )
        results_full <- rbind(results_full, temp)
      }
    }
    
    # 提取Pseudotime效应
    pseudo_effects <- coef_summary[grep("^Pseudotime$", rownames(coef_summary)), , drop = FALSE]
    if (nrow(pseudo_effects) > 0) {
      for (i in 1:nrow(pseudo_effects)) {
        temp <- data.frame(
          Gene = gene,
          Effect_Type = "Pseudotime",
          Term = rownames(pseudo_effects)[i],
          Estimate = pseudo_effects[i, "Estimate"],
          Std_Error = pseudo_effects[i, "Std. Error"],
          t_value = pseudo_effects[i, "t value"],
          p_value = pseudo_effects[i, "Pr(>|t|)"]
        )
        results_pseudotime <- rbind(results_pseudotime, temp)
      }
    }
    
  }, error = function(e) {
    cat(paste0("基因 ", gene, " 分析失败: ", e$message, "\n"))
  })
}

# 多重比较校正
results_pseudotime$p_adj <- p.adjust(results_pseudotime$p_value, method = "BH")
results_full <- results_full %>%
  group_by(Term) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

results_full_all <- results_full_all %>%
  group_by(Term) %>%
  mutate(p_adj = if (dplyr::first(Term) == "(Intercept)") NA_real_
         else p.adjust(p_value, method = "BH")) %>%
  ungroup()

region_sig <- unique(results_full[results_full$p_value<0.05,]$Gene)
pseu_sig <- results_pseudotime[results_pseudotime$p_value<0.05,]$Gene
both_sig <- intersect(region_sig,pseu_sig)
region_sig_only <- setdiff(region_sig,pseu_sig)
pseu_sig_only <- setdiff(pseu_sig,region_sig)
neither <- setdiff(results_pseudotime$Gene,union(region_sig,pseu_sig))

results_full_all <- results_full_all %>%
  mutate(
    Classification = case_when(
      Gene %in% both_sig ~ "Both (Region + Pseudo)",
      Gene %in% region_sig_only ~ "Region Only",
      Gene %in% pseu_sig_only ~ "Pseudo Only",
      TRUE ~ "Neither"
    )
  )

write.csv(results_pseudotime,"Adult_Right_full_Model_pseudotime_effect_Results.csv", row.names = FALSE)
write.csv(results_full,"Adult_Right_full_Model_spatial_effect_Results.csv", row.names = FALSE)
write.csv(results_full_all,"Adult_Right_full_Model_Results.csv", row.names = FALSE)
