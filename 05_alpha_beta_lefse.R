
### lefse分析
### 无腺瘤，CRC和CTR
library(microeco)
library(ggplot2)
library(tidyr)
library(magrittr)
otu <- read.csv("06_no_adenoma_abundance_filter/bac+fun_species_relative_abundance_filter_no_adenoma.csv", row.names = 1)
sample <- read.csv("02_no_adenoma_abundance/all.batch.metadata.deleteNA_no_adenoma.txt",sep = "\t")
tax <- read.csv('06_no_adenoma_abundance_filter/bac+fun_tax_table.csv',row.names = 1)
#### 如何根据注释结果得到tax文件
#df <- read.table("06_no_adenoma_abundance_filter/tax_p2s.txt",sep = "\t",header = FALSE)
# 初始化目标列
#df$phylum <- NA
#df$class <- NA
#df$order <- NA
#df$family <- NA
#df$genus <- NA
#df$species <- NA

# 定义一个函数来提取特定模式的值
#extract_values <- function(row, pattern, target_column) {
  match <- row[grep(pattern, row)]
  if (length(match) > 0) {
    return(match[1]) # 返回第一个匹配项
  } else {
    return(NA) # 如果没有匹配项，返回 NA
  }
#}

# 遍历每一行，提取对应的值
#df$phylum <- apply(df, 1, function(row) extract_values(row, "p__", "phylum"))
#df$class <- apply(df, 1, function(row) extract_values(row, "c__", "class"))
#df$order <- apply(df, 1, function(row) extract_values(row, "o__", "order"))
#df$family <- apply(df, 1, function(row) extract_values(row, "f__", "family"))
#df$genus <- apply(df, 1, function(row) extract_values(row, "g__", "genus"))
#df$species <- apply(df, 1, function(row) extract_values(row, "s__", "species"))
#write.csv(df,file = "06_no_adenoma_abundance_filter/tax.csv",row.names = FALSE,quote = FALSE)
  
#统一分类信息
tax %<>% tidy_taxonomy

## 构造microtable
df <- microtable$new(sample_table = sample,
                     otu_table = otu,
                     tax_table = tax,
                     auto_tidy = F)
df
# 执行LEfSe分析
lefse <- trans_diff$new(dataset = df, 
                        method = "lefse", 
                        group = "Group", 
                        lda_score = 0.0)

head(lefse$res_diff)
write.csv(lefse$res_diff,file = "05_composition_alpha_beta_lefse/diff_species_lefse.csv",quote = FALSE)

# we show 20 taxa with the highest LDA (log10)
lefse$plot_diff_bar(use_number = 1:30, 
                    width = 0.8, 
                    group_order = c("CRC", "CTR"))

# clade_label_level 5 represent phylum level in this analysis
# require ggtree package
l1 <-lefse$plot_diff_cladogram(use_taxa_num = 200, 
                          use_feature_num = 50, 
                          clade_label_level = 5, 
                          group_order = c("CRC", "CTR"))
ggsave(l1,filename = "05_composition_alpha_beta_lefse/diff_species_cladogram.pdf")


library(vegan)
df <- read.csv("04_filter_abundance_data(include_adenoma)/bac+fun_species_relative_abundance_filter.csv",row.names = 1)
df=t(df)
bray_dist<-vegdist(df,method = "bray")
library(ape)
df.pcoa<-pcoa(bray_dist,correction = "cailliez")
df.plot<-data.frame(df.pcoa$vectors)
head(df.plot)
site <- read.table("01_batch_abundance/all.batch.metadata.delete0.txt",sep = "\t",header = T)
df.plot <- data.frame(df.plot, site)
head(df.plot)
library(ggplot2)
x_label<-round(df.pcoa$values$Rel_corr_eig[1]*100,2)
y_label<-round(df.pcoa$values$Rel_corr_eig[2]*100,2)
xlab <- paste0("PCoA1 ",x_label,"%")
ylab <- paste0("PCoA2 ",y_label,"%")
p1 <- ggplot(data=df.plot,aes(x=Axis.1,y=Axis.2,color=Group))+
  geom_point()+
  theme_bw()+
  theme(panel.grid = element_blank())+
  geom_vline(xintercept = 0,lty="dashed")+
  geom_hline(yintercept = 0,lty="dashed")+
  labs(x=xlab,y=ylab,color="")+
  stat_ellipse(aes(fill=Group),
                 type = "norm", 
                 geom ="polygon",
                 alpha=0.2,color=NA)+
  guides(fill=F)+
  scale_fill_manual(values = c("#FFFF33","#FF7F00","#984EA3"))+#,"#A65628"
  scale_colour_manual(values = c("#FFFF33","#FF7F00","#984EA3"))#,"#A65628"
p1
ggsave('05_composition_alpha_beta_lefse/3bac_fun_PCOA.pdf',width = 7,height = 7)

# β-多样性检验，ANOSIM：
df <- read.csv("04_filter_abundance_data(include_adenoma)/bac+fun_species_relative_abundance_filter.csv",row.names = 1)
df <- t(df)
grp <- read.table("01_batch_abundance/all.batch.metadata.delete0.txt",sep = "\t",header = T)
library(vegan)
distance.bray<-vegdist(df,method = 'bray')
anosim.result<-anosim(distance.bray,grp$Group,permutations = 999)
summary(anosim.result)
anosim.result $dis.rank
anosim.result $class.vec
pdf("source.anosim.pdf")
plot(anosim.result)
dev.off()



###————————————————————————————————————————###
######所有队列整合在一起，去批次后做alpha、beta多样性######
###————————————————————————————————————————###
setwd("D:/crc/")

# 过滤后的物种相对丰度表
bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204.csv", row.names = 1)
# 样本metadata
metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025.csv",check.names = FALSE)

# 加载必要的包
library(gghalves)    # 半小提琴图
library(ggrain)    # 云雨图专用包
library(tidyr)    # 数据重塑
library(ggpubr)    # 统计检验与美化
library(ggplot2)   # 基础绘图

# 2. 数据预处理
# 转置丰度表（使样本为行，物种为列）
bac_fun_t <- t(bac_fun)

# 筛选CRC和CTR样本
metadata_filtered <- metadata %>%
  filter(Study.condition %in% c("CRC", "CTR"))

# 保留crc和ctr组的样本
common_samples <- intersect(rownames(bac_fun_t), metadata_filtered$SampleID)
abundance_filtered <- bac_fun_t[common_samples, ]
metadata_filtered <- metadata_filtered[match(common_samples, metadata_filtered$SampleID), ]

write.csv(metadata_filtered,file = "01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv",row.names = FALSE)

# 3. 计算Alpha多样性
# Shannon指数
shannon <- diversity(abundance_filtered, index = "shannon")

# Simpson指数
simpson <- diversity(abundance_filtered, index = "simpson")

# 物种丰富度（Observed species）
richness <- specnumber(abundance_filtered)

# 整合alpha多样性数据
alpha_div <- data.frame(
  SampleID = common_samples,
  Shannon = shannon,
  Simpson = simpson,
  Richness = richness,
  Group = metadata_filtered$Study.condition
)

# 4. Alpha多样性云雨图（Raincloud plot）
# Shannon指数云雨图
p_alpha_shannon <- ggplot(alpha_div, aes(x = 1, y = Shannon, fill = Group, color = Group)) +
  geom_rain(alpha = .5,
            rain.side = 'l', # 雨点位置：左
            boxplot.args = list(color = "black", outlier.shape = NA),
            boxplot.args.pos = list(position = ggpp::position_dodgenudge(x = .1, width = 0.1), width = 0.1)) +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))+
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  stat_compare_means(method = "wilcox.test", label = "p.signif")+
  labs(title = "Shannon Diversity Index",
       x = "Group",
       y = "Shannon Index") 

# Simpson指数云雨图
p_alpha_simpson <- ggplot(alpha_div, aes(x = 1, y = Simpson, fill = Group, color = Group)) +
  geom_rain(alpha = .5,
            rain.side = 'l', # 雨点位置：左
            boxplot.args = list(color = "black", outlier.shape = NA),
            boxplot.args.pos = list(position = ggpp::position_dodgenudge(x = .1, width = 0.1), width = 0.1)) +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))+
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  stat_compare_means(method = "wilcox.test", label = "p.signif")+
  labs(title = "Simpson Diversity Index",
       x = "Group",
       y = "Simpson Index") 

# Richness云雨图
p_alpha_richness <- ggplot(alpha_div, aes(x = 1, y = Richness, fill = Group, color = Group)) +
  geom_rain(alpha = .5,
            rain.side = 'l', # 雨点位置：左
            boxplot.args = list(color = "black", outlier.shape = NA),
            boxplot.args.pos = list(position = ggpp::position_dodgenudge(x = .1, width = 0.1), width = 0.1)) +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))+
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  stat_compare_means(method = "wilcox.test", label = "p.signif")+
  labs(title = "Species Richness",
       x = "Group",
       y = "Number of Species") 

# 保存云雨图
ggsave("05_composition_alpha_beta_lefse/all_cohort_alpha_diversity_shannon_raincloud.pdf", p_alpha_shannon, width = 6, height = 5)
ggsave("05_composition_alpha_beta_lefse/all_cohort_alpha_diversity_simpson_raincloud.pdf", p_alpha_simpson, width = 6, height = 5)
ggsave("05_composition_alpha_beta_lefse/all_cohort_alpha_diversity_richness_raincloud.pdf", p_alpha_richness, width = 6, height = 5)


# 5. 计算Beta多样性
# Bray-Curtis距离
bray_dist <- vegdist(abundance_filtered, method = "bray")

# 6. PCA分析
pca_result <- prcomp(abundance_filtered, scale. = TRUE)
pca_data <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Group = metadata_filtered$Study.condition
)

# 计算方差解释率
variance_explained <- summary(pca_result)$importance[2, ] * 100

# PCA图
p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = 2,linewidth = 2) +
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  labs(title = "PCA of Species Abundance",
       x = paste0("PC1 (", round(variance_explained[1], 2), "%)"),
       y = paste0("PC2 (", round(variance_explained[2], 2), "%)")) +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20, color = "black"))

ggsave("05_composition_alpha_beta_lefse/all_cohort_beta_diversity_PCA.pdf", p_pca, width = 7, height = 6)


# 7. PCoA分析（基于Bray-Curtis距离）
pcoa_result <- cmdscale(bray_dist, k = 2, eig = TRUE)
pcoa_data <- data.frame(
  PCoA1 = pcoa_result$points[, 1],
  PCoA2 = pcoa_result$points[, 2],
  Group = metadata_filtered$Study.condition
)

# 计算方差解释率
variance_explained_pcoa <- pcoa_result$eig[1:2] / sum(pcoa_result$eig) * 100

# PCoA图
p_pcoa <- ggplot(pcoa_data, aes(x = PCoA1, y = PCoA2, color = Group)) +
  geom_point(size = 3, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 2) +
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  labs(title = "PCoA based on Bray-Curtis Distance",
       x = paste0("PCoA1 (", round(variance_explained_pcoa[1], 2), "%)"),
       y = paste0("PCoA2 (", round(variance_explained_pcoa[2], 2), "%)")) +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20, color = "black"))

ggsave("05_composition_alpha_beta_lefse/all_cohort_beta_diversity_PCoA.pdf", p_pcoa, width = 7, height = 6)


# 8. PERMANOVA检验（检验组间差异显著性）
permanova_result <- adonis2(abundance_filtered ~ Study.condition, 
                            data = metadata_filtered, 
                            permutations = 999, 
                            method = "bray")
print(permanova_result)

# 9. 输出结果汇总
cat("\n=== Alpha Diversity Summary ===\n")
print(alpha_div %>% 
        group_by(Group) %>% 
        summarise(
          Shannon_mean = mean(Shannon),
          Shannon_sd = sd(Shannon),
          Simpson_mean = mean(Simpson),
          Simpson_sd = sd(Simpson),
          Richness_mean = mean(Richness),
          Richness_sd = sd(Richness)
        ))

# 保存结果
write.csv(alpha_div, "05_composition_alpha_beta_lefse/all_cohort_alpha_diversity_results.csv",row.names = FALSE)
write.csv(pca_data, "05_composition_alpha_beta_lefse/all_cohort_PCA_coordinates.csv")
write.csv(pcoa_data, "05_composition_alpha_beta_lefse/all_cohort_PCoA_coordinates.csv")



###————————————————————————————————————————###
######分大洲做alpha、beta多样性######
###————————————————————————————————————————###
# 加载必要的包
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggdist)
library(gghalves)
library(patchwork)

# 导入crc组和ctr组的物种相对丰度表
crc_ctr_bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204_CRC_CTR.csv", row.names = 1)
# 导入crc组和ctr组的metadata
crc_ctr_metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv")

# 获取所有大洲
continents <- unique(crc_ctr_metadata$continent)
continents <- continents[!is.na(continents)]  # 去除NA值

cat("\n开始按大洲分析...\n")
cat("发现的大洲:", paste(continents, collapse = ", "), "\n\n")

# 创建结果存储列表
alpha_results_by_continent <- list()
beta_results_by_continent <- list()

# 循环处理每个大洲
for (cont in continents) {
  
  cat("==========================================\n")
  cat("正在处理:", cont, "\n")
  cat("==========================================\n")
  
  # 筛选当前大洲的metadata
  metadata_cont <- crc_ctr_metadata %>%
    filter(continent == cont)
  
  # 提取对应的样本
  samples_cont <- metadata_cont$SampleID
  
  # 筛选丰度数据（假设crc_ctr_bac_fun列名是样本ID）
  abundance_cont <- crc_ctr_bac_fun[, samples_cont]
  
  # 转置（样本为行，物种为列）
  abundance_cont_t <- t(abundance_cont)
  
  # 检查样本数
  n_samples <- nrow(abundance_cont_t)
  n_crc <- sum(metadata_cont$Study.condition == "CRC")
  n_ctr <- sum(metadata_cont$Study.condition == "CTR")
  
  cat("样本数:", n_samples, "(CRC:", n_crc, ", CTR:", n_ctr, ")\n")
  
  # 如果样本数太少，跳过
  if (n_samples < 6 | n_crc < 3 | n_ctr < 3) {
    cat("警告: 样本数不足，跳过该大洲\n\n")
    next
  }
  
  #——————————Alpha多样性分析——————————
  cat("计算Alpha多样性...\n")
  
  # 计算多样性指数
  shannon_cont <- diversity(abundance_cont_t, index = "shannon")
  simpson_cont <- diversity(abundance_cont_t, index = "simpson")
  richness_cont <- specnumber(abundance_cont_t)
  
  # 整合数据
  alpha_div_cont <- data.frame(
    SampleID = samples_cont,
    Shannon = shannon_cont,
    Simpson = simpson_cont,
    Richness = richness_cont,
    Group = metadata_cont$Study.condition
  )
  
  # 统计检验
  wilcox_shannon <- wilcox.test(Shannon ~ Group, data = alpha_div_cont)
  wilcox_simpson <- wilcox.test(Simpson ~ Group, data = alpha_div_cont)
  wilcox_richness <- wilcox.test(Richness ~ Group, data = alpha_div_cont)
  
  cat("Shannon p-value:", wilcox_shannon$p.value, "\n")
  cat("Simpson p-value:", wilcox_simpson$p.value, "\n")
  cat("Richness p-value:", wilcox_richness$p.value, "\n")
  
  # 保存alpha结果
  alpha_results_by_continent[[cont]] <- alpha_div_cont
  
  # Shannon云雨图
  p_shannon_cont <- ggplot(alpha_div_cont, aes(x = 1, y = Shannon, fill = Group, color = Group)) +
    geom_rain(alpha = .5,
              rain.side = 'l',
              boxplot.args = list(color = "black", outlier.shape = NA),
              boxplot.args.pos = list(position = ggpp::position_dodgenudge(x = .1, width = 0.1), width = 0.1)) +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20,color = "black"))+
    scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    stat_compare_means(method = "wilcox.test", label = "p.signif")+
    labs(title = paste("Shannon Diversity Index -", cont),
         x = "Group",
         y = "Shannon Index")
  
  # Simpson云雨图
  p_simpson_cont <- ggplot(alpha_div_cont, aes(x = 1, y = Simpson, fill = Group, color = Group)) +
    geom_rain(alpha = .5,
              rain.side = 'l',
              boxplot.args = list(color = "black", outlier.shape = NA),
              boxplot.args.pos = list(position = ggpp::position_dodgenudge(x = .1, width = 0.1), width = 0.1)) +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20,color = "black"))+
    scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    stat_compare_means(method = "wilcox.test", label = "p.signif")+
    labs(title = paste("Simpson Diversity Index -", cont),
         x = "Group",
         y = "Simpson Index")
  
  # Richness云雨图
  p_richness_cont <- ggplot(alpha_div_cont, aes(x = 1, y = Richness, fill = Group, color = Group)) +
    geom_rain(alpha = .5,
              rain.side = 'l',
              boxplot.args = list(color = "black", outlier.shape = NA),
              boxplot.args.pos = list(position = ggpp::position_dodgenudge(x = .1, width = 0.1), width = 0.1)) +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20,color = "black"))+
    scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    stat_compare_means(method = "wilcox.test", label = "p.signif")+
    labs(title = paste("Species Richness -", cont),
         x = "Group",
         y = "Number of Species")
  
  # 保存alpha多样性图
  # 处理大洲名称中的空格
  cont_name <- gsub(" ", "_", cont)
  
  write.csv(alpha_div_cont, file = paste0("05_composition_alpha_beta_lefse/", cont_name, "_alpha_diversity_results.csv"), row.names = FALSE)
  ggsave(paste0("05_composition_alpha_beta_lefse/", cont_name, "_alpha_diversity_shannon_raincloud.pdf"), 
         p_shannon_cont, width = 6, height = 5)
  ggsave(paste0("05_composition_alpha_beta_lefse/", cont_name, "_alpha_diversity_simpson_raincloud.pdf"), 
         p_simpson_cont, width = 6, height = 5)
  ggsave(paste0("05_composition_alpha_beta_lefse/", cont_name, "_alpha_diversity_richness_raincloud.pdf"), 
         p_richness_cont, width = 6, height = 5)
  
  cat("Alpha多样性图已保存\n")
  
  #——————————Beta多样性分析——————————
  cat("计算Beta多样性...\n")
  
  # Bray-Curtis距离
  bray_dist_cont <- vegdist(abundance_cont_t, method = "bray")
  
  # PERMANOVA检验
  set.seed(123)
  permanova_cont <- adonis2(bray_dist_cont ~ Study.condition, 
                            data = metadata_cont, 
                            permutations = 999,
                            method = "bray")
  
  cat("PERMANOVA结果:\n")
  print(permanova_cont)
  
  # 保存beta结果
  beta_results_by_continent[[cont]] <- list(
    permanova = permanova_cont,
    distance = bray_dist_cont
  )
  
  # PCA分析
  pca_cont <- prcomp(abundance_cont_t, scale. = TRUE)
  pca_data_cont <- data.frame(
    PC1 = pca_cont$x[, 1],
    PC2 = pca_cont$x[, 2],
    Group = metadata_cont$Study.condition
  )
  
  variance_explained_cont <- summary(pca_cont)$importance[2, ] * 100
  
  p_pca_cont <- ggplot(pca_data_cont, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 3, alpha = 0.7) +
    stat_ellipse(level = 0.95, linetype = 2, linewidth = 2) +
    scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    labs(title = paste("PCA of Species Abundance -", cont),
         subtitle = paste0("PERMANOVA p = ", round(permanova_cont$`Pr(>F)`[1], 4)),
         x = paste0("PC1 (", round(variance_explained_cont[1], 2), "%)"),
         y = paste0("PC2 (", round(variance_explained_cont[2], 2), "%)")) +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20, color = "black"))
  
  ggsave(paste0("05_composition_alpha_beta_lefse/", cont_name, "_beta_diversity_PCA.pdf"), 
         p_pca_cont, width = 7, height = 6)
  
  # PCoA分析
  pcoa_cont <- cmdscale(bray_dist_cont, k = 2, eig = TRUE)
  pcoa_data_cont <- data.frame(
    PCoA1 = pcoa_cont$points[, 1],
    PCoA2 = pcoa_cont$points[, 2],
    Group = metadata_cont$Study.condition
  )
  
  variance_explained_pcoa_cont <- pcoa_cont$eig[1:2] / sum(pcoa_cont$eig) * 100
  
  p_pcoa_cont <- ggplot(pcoa_data_cont, aes(x = PCoA1, y = PCoA2, color = Group)) +
    geom_point(size = 3, alpha = 0.7) +
    stat_ellipse(level = 0.95, linetype = 2, linewidth = 2) +
    scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    labs(title = paste("PCoA based on Bray-Curtis Distance -", cont),
         subtitle = paste0("PERMANOVA p = ", round(permanova_cont$`Pr(>F)`[1], 4)),
         x = paste0("PCoA1 (", round(variance_explained_pcoa_cont[1], 2), "%)"),
         y = paste0("PCoA2 (", round(variance_explained_pcoa_cont[2], 2), "%)")) +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20, color = "black"))
  
  ggsave(paste0("05_composition_alpha_beta_lefse/", cont_name, "_beta_diversity_PCoA.pdf"), 
         p_pcoa_cont, width = 7, height = 6)
  write.csv(pca_data_cont, file = paste0("05_composition_alpha_beta_lefse/", cont_name, "_PCA_coordinates.csv"))
  write.csv(pcoa_data_cont, file = paste0("05_composition_alpha_beta_lefse/", cont_name, "_PCoA_coordinates.csv") )
  
  
  
  cat("Beta多样性图已保存\n\n")
}

# 3. 汇总统计结果

cat("\n==========================================\n")
cat("汇总所有大洲的统计结果\n")
cat("==========================================\n")

# 汇总Alpha多样性统计
alpha_stats_summary <- data.frame()

for (cont in names(alpha_results_by_continent)) {
  alpha_data <- alpha_results_by_continent[[cont]]
  
  wilcox_shannon <- wilcox.test(Shannon ~ Group, data = alpha_data)
  wilcox_simpson <- wilcox.test(Simpson ~ Group, data = alpha_data)
  wilcox_richness <- wilcox.test(Richness ~ Group, data = alpha_data)
  
  temp_stats <- data.frame(
    Continent = cont,
    Index = c("Shannon", "Simpson", "Richness"),
    P_value = c(wilcox_shannon$p.value, 
                wilcox_simpson$p.value, 
                wilcox_richness$p.value),
    Significant = c(wilcox_shannon$p.value < 0.05,
                    wilcox_simpson$p.value < 0.05,
                    wilcox_richness$p.value < 0.05)
  )
  
  alpha_stats_summary <- rbind(alpha_stats_summary, temp_stats)
}

write.csv(alpha_stats_summary, 
          "05_composition_alpha_beta_lefse/alpha_diversity_by_continent_statistics.csv", 
          row.names = FALSE)

print("Alpha多样性统计汇总:")
print(alpha_stats_summary)

# 汇总Beta多样性PERMANOVA结果
beta_stats_summary <- data.frame()

for (cont in names(beta_results_by_continent)) {
  permanova_res <- beta_results_by_continent[[cont]]$permanova
  
  temp_stats <- data.frame(
    Continent = cont,
    R2 = permanova_res$R2[1],
    F_statistic = permanova_res$F[1],
    P_value = permanova_res$`Pr(>F)`[1],
    Significant = permanova_res$`Pr(>F)`[1] < 0.05
  )
  
  beta_stats_summary <- rbind(beta_stats_summary, temp_stats)
}

write.csv(beta_stats_summary, 
          "05_composition_alpha_beta_lefse/beta_diversity_by_continent_permanova.csv", 
          row.names = FALSE)

print("\nBeta多样性PERMANOVA汇总:")
print(beta_stats_summary)

cat("\n所有分析完成！\n")



###————————————————————————————————————————###
######分大洲和all_cohort的alpha、beta多样性结果做森林图######
###————————————————————————————————————————###
setwd("D:/crc/")

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

all_cohort_alpha <- read.csv("05_composition_alpha_beta_lefse/all_cohort_alpha_diversity_results.csv")
asia_alpha <- read.csv("05_composition_alpha_beta_lefse/Asia_alpha_diversity_results.csv")
north_america_alpha <- read.csv("05_composition_alpha_beta_lefse/North_America_alpha_diversity_results.csv")
europe_alpha <- read.csv("05_composition_alpha_beta_lefse/Europe_alpha_diversity_results.csv")
oceania_alpha <- read.csv("05_composition_alpha_beta_lefse/Oceania_alpha_diversity_results.csv")

# 1. 计算单个队列的效应量函数
calculate_cohort_effects <- function(df, cohort_name) {
  metrics <- c("Shannon", "Simpson", "Richness")
  results <- list()
  
  for (metric in metrics) {
    crc_values <- df[[metric]][df$Group == "CRC"]
    ctr_values <- df[[metric]][df$Group == "CTR"]
    
    # 均值
    mean_crc <- mean(crc_values, na.rm = TRUE)
    mean_ctr <- mean(ctr_values, na.rm = TRUE)
    
    # 效应量
    effect <- mean_crc - mean_ctr
    
    # 标准误
    n_crc <- sum(!is.na(crc_values))
    n_ctr <- sum(!is.na(ctr_values))
    sd_crc <- sd(crc_values, na.rm = TRUE)
    sd_ctr <- sd(ctr_values, na.rm = TRUE)
    se <- sqrt((sd_crc^2 / n_crc) + (sd_ctr^2 / n_ctr))
    
    # 95%置信区间
    ci_lower <- effect - 1.96 * se
    ci_upper <- effect + 1.96 * se
    
    # Wilcoxon检验
    test <- wilcox.test(crc_values, ctr_values)
    p_value <- test$p.value
    
    results[[metric]] <- data.frame(
      Cohort = cohort_name,
      Metric = metric,
      Effect = effect,
      SE = se,
      CI_lower = ci_lower,
      CI_upper = ci_upper,
      P_value = p_value,
      N_CRC = n_crc,
      N_CTR = n_ctr
    )
  }
  
  bind_rows(results)
}

# 2. 为所有队列计算效应量
all_effects <- bind_rows(
  calculate_cohort_effects(asia_alpha, "Asia"),
  calculate_cohort_effects(europe_alpha, "Europe"),
  calculate_cohort_effects(north_america_alpha, "North America"),
  calculate_cohort_effects(oceania_alpha, "Oceania"),
  calculate_cohort_effects(all_cohort_alpha, "All Cohorts")
)

# 3. 设置队列顺序（从上到下）
cohort_order <- c("All Cohorts", "Asia", "Europe", "North America", "Oceania")
all_effects$Cohort <- factor(all_effects$Cohort, levels = rev(cohort_order))

# 4. 添加显著性标记
all_effects$Significance <- ifelse(all_effects$P_value < 0.001, "***",
                                   ifelse(all_effects$P_value < 0.01, "**",
                                          ifelse(all_effects$P_value < 0.05, "*", "ns")))

# 查看数据
print(all_effects)

# 创建更紧凑的森林图
create_compact_forest <- function(data, metric_name, x_label, color) {
  plot_data <- data %>% filter(Metric == metric_name)
  
  ggplot(plot_data, aes(x = Effect, y = Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
    
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), 
                   height = 0.2, 
                   color = color, 
                   linewidth = 0.8) +
    
    geom_point(aes(fill = P_value < 0.05), 
               size = 3.5, 
               shape = 15,
               color = color,
               stroke = 1) +
    
    scale_fill_manual(values = c("TRUE" = color, "FALSE" = "white"),
                      guide = "none") +
    
    labs(title = x_label, x = "Effect Size", y = NULL) +
    
    theme_bw() +
    theme(
      plot.margin = margin(5, 10, 5, 5),
      legend.position = "right",
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 20, face = "bold", color = "black"),
      axis.text = element_text(size = 20, color = "black")
    )
}

# 创建紧凑版本
p1_compact <- create_compact_forest(all_effects, "Shannon", "Shannon", "#2E86AB")
p2_compact <- create_compact_forest(all_effects, "Simpson", "Simpson", "#A23B72")
p3_compact <- create_compact_forest(all_effects, "Richness", "Richness", "#F18F01")

compact_plot <- (p1_compact | p2_compact | p3_compact) +
  plot_annotation(
    title = "Alpha Diversity: CRC vs CTR",
    caption = "Filled points: P < 0.05",
    theme = theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.caption = element_text(size = 8, hjust = 1)
    )
  )

print(compact_plot)
ggsave("05_composition_alpha_beta_lefse/alpha_diversity_compact_forest_plot.pdf", compact_plot, width = 15, height = 5)

# 9. 保存统计结果表格
write.csv(all_effects, "05_composition_alpha_beta_lefse/alpha_diversity_effects.csv", row.names = FALSE)



###————————————————————————————————————————###
######大洲之间的异质性检验######
###————————————————————————————————————————###
# [上接森林图代码，直到生成 all_effects，转到本层代码]
# 新增：Meta分析和异质性检验
library(meta) 

# 1. 准备meta分析函数
perform_meta_analysis <- function(data, metric_name) {
  # 筛选特定指标和排除"All Cohorts"
  meta_data <- data %>% 
    filter(Metric == metric_name, Cohort != "All Cohorts")
  
  # 使用metagen进行meta分析（基于效应量和标准误）
  meta_result <- metagen(
    TE = Effect,           # 效应量
    seTE = SE,             # 标准误
    studlab = Cohort,      # 研究标签
    data = meta_data,
    sm = "MD",             # 均数差
    common = TRUE,          # 固定效应模型
    random = TRUE,         # 随机效应模型
    method.tau = "DL",     # DerSimonian-Laird方法估计tau^2
    method.random.ci = FALSE,          # 是否使用Hartung-Knapp调整
    title = paste("Meta-analysis of", metric_name)
  )
  
  return(meta_result)
}

# 2. 对三个指标分别进行meta分析
meta_shannon <- perform_meta_analysis(all_effects, "Shannon")
meta_simpson <- perform_meta_analysis(all_effects, "Simpson")
meta_richness <- perform_meta_analysis(all_effects, "Richness")

# 3. 查看meta分析结果
cat("\n========== Shannon Diversity ==========\n")
print(meta_shannon)
cat("\nHeterogeneity Statistics:\n")
cat("Q = ", meta_shannon$Q, ", p = ", meta_shannon$pval.Q, "\n")
cat("I² = ", meta_shannon$I2, "%\n")
cat("τ² = ", meta_shannon$tau2, "\n")

cat("\n========== Simpson Diversity ==========\n")
print(meta_simpson)
cat("\nHeterogeneity Statistics:\n")
cat("Q = ", meta_simpson$Q, ", p = ", meta_simpson$pval.Q, "\n")
cat("I² = ", meta_simpson$I2, "%\n")
cat("τ² = ", meta_simpson$tau2, "\n")

cat("\n========== Richness ==========\n")
print(meta_richness)
cat("\nHeterogeneity Statistics:\n")
cat("Q = ", meta_richness$Q, ", p = ", meta_richness$pval.Q, "\n")
cat("I² = ", meta_richness$I2, "%\n")
cat("τ² = ", meta_richness$tau2, "\n")

# 5. 整理meta分析结果表格
meta_summary <- data.frame(
  Metric = c("Shannon", "Simpson", "Richness"),
  
  # 固定效应模型
  Fixed_Effect = c(meta_shannon$TE.fixed, 
                   meta_simpson$TE.fixed, 
                   meta_richness$TE.fixed),
  Fixed_SE = c(meta_shannon$seTE.fixed, 
               meta_simpson$seTE.fixed, 
               meta_richness$seTE.fixed),
  Fixed_CI_lower = c(meta_shannon$lower.fixed, 
                     meta_simpson$lower.fixed, 
                     meta_richness$lower.fixed),
  Fixed_CI_upper = c(meta_shannon$upper.fixed, 
                     meta_simpson$upper.fixed, 
                     meta_richness$upper.fixed),
  Fixed_P = c(meta_shannon$pval.fixed, 
              meta_simpson$pval.fixed, 
              meta_richness$pval.fixed),
  
  # 随机效应模型
  Random_Effect = c(meta_shannon$TE.random, 
                    meta_simpson$TE.random, 
                    meta_richness$TE.random),
  Random_SE = c(meta_shannon$seTE.random, 
                meta_simpson$seTE.random, 
                meta_richness$seTE.random),
  Random_CI_lower = c(meta_shannon$lower.random, 
                      meta_simpson$lower.random, 
                      meta_richness$lower.random),
  Random_CI_upper = c(meta_shannon$upper.random, 
                      meta_simpson$upper.random, 
                      meta_richness$upper.random),
  Random_P = c(meta_shannon$pval.random, 
               meta_simpson$pval.random, 
               meta_richness$pval.random),
  
  # 异质性统计
  Q = c(meta_shannon$Q, meta_simpson$Q, meta_richness$Q),
  Q_p = c(meta_shannon$pval.Q, meta_simpson$pval.Q, meta_richness$pval.Q),
  I2 = c(meta_shannon$I2, meta_simpson$I2, meta_richness$I2),
  tau2 = c(meta_shannon$tau2, meta_simpson$tau2, meta_richness$tau2),
  
  # 样本量
  k = c(meta_shannon$k, meta_simpson$k, meta_richness$k)
)

# 保存meta分析结果
write.csv(meta_summary, 
          "05_composition_alpha_beta_lefse/Alpha_diversity_meta_analysis_summary.csv", 
          row.names = FALSE)

# 7. 发表偏倚检验（如果队列数>=10时更可靠）
if(meta_shannon$k >= 3) {
  cat("\n========== Publication Bias Test ==========\n")
  
  # Egger's test
  cat("\nShannon - Egger's test:\n")
  print(metabias(meta_shannon, method = "linreg"))
  
  cat("\nSimpson - Egger's test:\n")
  print(metabias(meta_simpson, method = "linreg"))
  
  cat("\nRichness - Egger's test:\n")
  print(metabias(meta_richness, method = "linreg"))
  
  # 漏斗图
  pdf("05_composition_alpha_beta_lefse/funnel_plots.pdf", width = 12, height = 4)
  par(mfrow = c(1, 3))
  
  funnel(meta_shannon, main = "Shannon Diversity")
  funnel(meta_simpson, main = "Simpson Diversity")
  funnel(meta_richness, main = "Richness")
  
  dev.off()
}



###————————————————————————————————————————###
######all_cohort做lefse，找CRC和CTR之间的差异物种######
###————————————————————————————————————————###
# 加载必要的包
library(microeco)
library(magrittr)

# 导入crc组和ctr组的物种相对丰度表
crc_ctr_bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204_CRC_CTR.csv", row.names = 1)
# 导入crc组和ctr组的metadata
crc_ctr_metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv")

# 1. 准备数据
# 确保样本信息中的 SampleID 与丰度表的列名一致
rownames(crc_ctr_metadata) <- crc_ctr_metadata$SampleID

# 确保样本顺序一致
crc_ctr_metadata <- crc_ctr_metadata[colnames(crc_ctr_bac_fun), ]

# 2.导入1204个物种的taxonomy文件

bac_fun_tax <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_taxonomy_expanded.csv",row.names = 1)

# 2. 创建 microtable 对象
dataset <- microtable$new(
  sample_table = crc_ctr_metadata,
  otu_table = crc_ctr_bac_fun,
  tax_table = bac_fun_tax
)

# 查看数据概况
print(dataset)

# 3. 创建 trans_diff 对象进行差异分析
t1 <- trans_diff$new(
  dataset = dataset, 
  method = "lefse",
  group = "Study.condition",  # 分组变量
  alpha = 0.05,               # 显著性水平
  lefse_subgroup = NULL       # 如果有亚组可以设置
)

# 4. 查看 LEfSe 结果
# 查看显著差异的物种
print(t1$res_diff)

# 5. 提取显著差异物种
sig_species <- t1$res_diff[t1$res_diff$Significance != "", ]
print(sig_species)

write.csv(sig_species, "05_composition_alpha_beta_lefse/all_cohort_LEfSe_significant_species.csv", row.names = FALSE)

# 6. 可视化 - LEfSe 柱状图，先不画图
# 基础柱状图
p1 <- t1$plot_diff_bar(threshold = 4)  # threshold 是 LDA score 阈值
print(p1)

# 自定义柱状图
p2 <- t1$plot_diff_bar(
  threshold = 2,           # LDA score 阈值
  width = 0.8,
  group_order = c("CRC", "CTR"),  # 指定分组顺序
  select_group = c("CRC", "CTR")  # 选择要展示的组
)
print(p2)

# 7. 可视化 - 进化分支图（如果有分类信息），先不画图
p3 <- t1$plot_diff_cladogram(
  use_taxa_num = 200,      # 使用的分类单元数量
  use_feature_num = 50,    # 使用的特征数量
  clade_label_level = 5    # 标签层级
)
print(p3)

# 10. 提取特定组的富集物种
CRC_enriched <- sig_species[sig_species$Group == "CRC", ]
CTR_enriched <- sig_species[sig_species$Group == "CTR", ]

write.csv(CRC_enriched, "05_composition_alpha_beta_lefse/all_cohort_LEfSe_CRC_significant_species.csv", row.names = FALSE)
write.csv(CTR_enriched, "05_composition_alpha_beta_lefse/all_cohort_LEfSe_CTR_significant_species.csv", row.names = FALSE)



###————————————————————————————————————————###
######分大洲做lefse，找CRC和CTR之间的差异物种######
###————————————————————————————————————————###
# 加载必要的包
library(microeco)
library(magrittr)
library(dplyr)
library(ggplot2)

# 导入crc组和ctr组的物种相对丰度表
crc_ctr_bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204_CRC_CTR.csv", row.names = 1)
# 导入crc组和ctr组的metadata
crc_ctr_metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv")

# 2.导入1204个物种的taxonomy文件

bac_fun_tax <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_taxonomy_expanded.csv",row.names = 1)

# 1. 准备数据
# 确保样本信息中的 SampleID 与丰度表的列名一致
rownames(crc_ctr_metadata) <- crc_ctr_metadata$SampleID

# 确保样本顺序一致
crc_ctr_metadata <- crc_ctr_metadata[colnames(crc_ctr_bac_fun), ]

# 2. 获取所有大洲信息
continents <- unique(crc_ctr_metadata$continent)
print(paste("分析的大洲:", paste(continents, collapse = ", ")))

# 3. 创建结果存储列表
lefse_results <- list()
lefse_plots <- list()
sig_species_list <- list()

# 4. 对每个大洲分别进行 LEfSe 分析
for (cont in continents) {
  
  cat("\n========================================\n")
  cat("正在分析大洲:", cont, "\n")
  cat("========================================\n")
  
  # 筛选当前大洲的样本
  samples_continent <- crc_ctr_metadata$SampleID[crc_ctr_metadata$continent == cont]
  
  # 检查样本数量
  cat("样本总数:", length(samples_continent), "\n")
  
  # 检查每组样本数
  group_counts <- table(crc_ctr_metadata[samples_continent, "Study.condition"])
  print(group_counts)
  
  # 如果某组样本数太少，跳过
  if (any(group_counts < 3)) {
    cat("警告: ", cont, " 某组样本数少于3，跳过分析\n")
    next
  }
  
  # 提取当前大洲的数据
  metadata_subset <- crc_ctr_metadata[samples_continent, ]
  abundance_subset <- crc_ctr_bac_fun[, samples_continent]
  
  cat("物种数:", nrow(abundance_subset), "\n")
  
  # 创建 microtable 对象
  dataset <- microtable$new(
    sample_table = metadata_subset,
    otu_table = abundance_subset,
    tax_table = bac_fun_tax
  )
  
  # 创建 trans_diff 对象进行 LEfSe 分析
  tryCatch({
    t1 <- trans_diff$new(
      dataset = dataset, 
      method = "lefse",
      group = "Study.condition",
      alpha = 0.05,
      lefse_subgroup = NULL
    )
    
    # 保存结果
    lefse_results[[cont]] <- t1$res_diff
    
    # 提取显著差异物种
    sig_species <- t1$res_diff[t1$res_diff$Significance != "", ]
    sig_species_list[[cont]] <- sig_species
    
    cat("显著差异物种数:", nrow(sig_species), "\n")
    if (nrow(sig_species) > 0) {
      print(table(sig_species$Enrichment))
    }
    
    # 生成柱状图
    if (nrow(sig_species) > 0) {
      p <- t1$plot_diff_bar(
        threshold = 2,
        width = 0.8,
        group_order = c("CRC", "CTR")
      ) + 
        ggtitle(paste("LEfSe Analysis -", cont)) +
        theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
      
      lefse_plots[[cont]] <- p
    }
    
  }, error = function(e) {
    cat("错误: 在分析", cont, "时出错:", e$message, "\n")
  })
}

# 5. 保存所有结果
# 创建结果目录
dir.create("05_composition_alpha_beta_lefse/LEfSe_results_by_continent", showWarnings = FALSE)

# 保存每个大洲的结果
for (cont in names(lefse_results)) {

  # 保存显著差异物种
  if (nrow(sig_species_list[[cont]]) > 0) {
    write.csv(sig_species_list[[cont]], 
              file.path("05_composition_alpha_beta_lefse/LEfSe_results_by_continent", 
                        paste0(cont, "_LEfSe_significant_species.csv")),
              row.names = FALSE)
  }
  
  # 保存图片
  if (!is.null(lefse_plots[[cont]])) {
    ggsave(file.path("05_composition_alpha_beta_lefse/LEfSe_results_by_continent", 
                     paste0(cont, "_LEfSe_barplot.pdf")),
           lefse_plots[[cont]], 
           width = 10, height = 8)
  }
}

# 6. 生成汇总报告
summary_data <- data.frame(
  Continent = character(),
  Total_samples = integer(),
  CRC_samples = integer(),
  CTR_samples = integer(),
  Sig_species = integer(),
  CRC_enriched = integer(),
  CTR_enriched = integer(),
  stringsAsFactors = FALSE
)

for (cont in names(sig_species_list)) {
  samples_continent <- crc_ctr_metadata$SampleID[crc_ctr_metadata$continent == cont]
  metadata_subset <- crc_ctr_metadata[samples_continent, ]
  
  group_counts <- table(metadata_subset$Study.condition)
  
  enrichment_counts <- table(sig_species_list[[cont]]$Group)
  
  summary_data <- rbind(summary_data, data.frame(
    Continent = cont,
    Total_samples = length(samples_continent),
    CRC_samples = ifelse("CRC" %in% names(group_counts), group_counts["CRC"], 0),
    CTR_samples = ifelse("CTR" %in% names(group_counts), group_counts["CTR"], 0),
    Sig_species = nrow(sig_species_list[[cont]]),
    CRC_enriched = ifelse("CRC" %in% names(enrichment_counts), enrichment_counts["CRC"], 0),
    CTR_enriched = ifelse("CTR" %in% names(enrichment_counts), enrichment_counts["CTR"], 0)
  ))
}

print(summary_data)
write.csv(summary_data, 
          file.path("05_composition_alpha_beta_lefse/LEfSe_results_by_continent", "Summary_by_4continent.csv"),
          row.names = FALSE)

# 7. 可视化汇总结果
summary_data <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Summary_by_4continent.csv")
summary_data <- rbind(summary_data, c("all_cohort", 2208, 1152, 1056, 766, 324, 442))

library(reshape2)

# 显著物种数柱状图，不画柱状图画雷达图
library(dplyr)
library(tidyr)
library(ggradar)
library(ggplot2)

# 1) 整理成雷达图需要的格式：每一行=一个组，每一列=一个大洲(轴)
radar_df <- summary_data %>%
  select(Continent, CRC_enriched, CTR_enriched) %>%
  mutate(
    CRC_enriched = as.numeric(CRC_enriched),
    CTR_enriched = as.numeric(CTR_enriched)
  ) %>%
  pivot_longer(cols = c(CRC_enriched, CTR_enriched),
               names_to = "Group", values_to = "Count") %>%
  mutate(Group = recode(Group,
                        CRC_enriched = "CRC enriched",
                        CTR_enriched = "CTR enriched")) %>%
  pivot_wider(names_from = Continent, values_from = Count) %>%
  as.data.frame()

# 2) 计算坐标轴最大值（统一量纲）
max_val <- max(radar_df[ , -1], na.rm = TRUE)

# 3) 画雷达图
p_radar <- ggradar(
  radar_df,
  grid.min = 0,
  grid.mid = max_val / 2,
  grid.max = max_val,
  group.colours = c("CRC enriched" = "#f6b5c6",
                    "CTR enriched" = "#A8D5BA"),
  # 图形比例
  plot.extent.x.sf = 1,           # X轴方向缩放因子（1为原始大小）
  plot.extent.y.sf = 1.2,         # Y轴方向缩放因子（>1增加顶部空间）
  label.centre.y = FALSE,         # 是否在中心点显示Y标签
  # 网格线样式
  grid.line.width = 0.5,            # 网格线粗细
  gridline.min.linetype = "longdash",  # 最小值网格线类型
  gridline.mid.linetype = "longdash",  # 中间值网格线类型
  gridline.max.linetype = "longdash",  # 最大值网格线类型
  gridline.min.colour = "grey",   # 最小值网格线颜色
  gridline.mid.colour = "grey",# 中间值网格线颜色（突出显示）
  gridline.max.colour = "grey",   # 最大值网格线颜色
  grid.label.size = 6,            # 网格标签字体大小
  # 网格标签显示
  label.gridline.min = FALSE,     # 是否显示最小值标签
  label.gridline.mid = FALSE,     # 是否显示中间值标签
  label.gridline.max = FALSE,     # 是否显示最大值标签
  # 数据组样式
  group.line.width = 1.5,         # 各组连线的粗细
  group.point.size = 3,
  # 填充设置
  fill = TRUE,                    # 是否填充多边形区域
  fill.alpha = 0.3,               # 填充透明度（0-1）
  # 背景样式
  background.circle.colour = "#F5F5F4", # 背景圆颜色
  background.circle.transparency = 0.2,   # 背景圆透明度（0-1）
  # 轴标签样式
  axis.label.offset = 1.15,       # 轴标签距离中心的偏移量（>1向外）
  axis.line.colour = "grey",      # 轴线颜色
  axis.label.size = 6,            # 轴标签字体大小
  # 图例设置
  legend.title = "",              # 图例标题（空字符串表示隐藏）
  legend.text.size = 14,          # 图例文本大小
  legend.position = "right",      # 图例位置（"right", "left", "top", "bottom"）
  # 标题设置
  plot.title = "Number of Significantly Enriched Species by Continent"    # 主标题（空字符串表示隐藏）
) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )
print(p_radar)

ggsave(file.path("05_composition_alpha_beta_lefse", "lefse_Summary_radar.pdf"),
       p_radar, width = 8, height = 6)


p_summary <- 
  
  ggplot(summary_data, aes(x = Continent)) +
  geom_bar(aes(y = as.numeric(CRC_enriched), fill = "CRC enriched"), 
           stat = "identity", position = "dodge",width=0.6,alpha=0.7) +
  geom_bar(aes(y = -as.numeric(CTR_enriched), fill = "CTR enriched"), 
           stat = "identity", position = "dodge",width=0.6,alpha=0.7) +
  scale_fill_manual(values = c("CRC enriched" = "#f6b5c6", "CTR enriched" = "#A8D5BA"))+
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Number of Significantly Enriched Species by Continent",
       x = "Continent", 
       y = "Number of Species",
       fill = "Group") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20, color = "black"))
print(p_summary)

ggsave(file.path("05_composition_alpha_beta_lefse", "lefse_Summary_barplot.pdf"),
       p_summary, width = 6, height = 6)








# 8. 找出所有大洲共同的差异物种
if (length(sig_species_list) > 1) {
  # 提取每个大洲的显著物种名
  species_by_continent <- lapply(sig_species_list, function(x) {
    if (nrow(x) > 0) x$Taxa else character(0)
  })
  
  # 找出共同物种
  common_species <- Reduce(intersect, species_by_continent)
  
  cat("\n所有大洲共同的差异物种数:", length(common_species), "\n")
  if (length(common_species) > 0) {
    print(common_species)
    
    # 保存共同物种信息
    common_df <- data.frame(Common_Species = common_species)
    write.csv(common_df, 
              file.path("05_composition_alpha_beta_lefse/LEfSe_results_by_continent", "4continent_Common_significant_species.csv"),
              row.names = FALSE)
  }
}



###————————————————————————————————————————###
######分大洲和all_cohort的CRC和CTR组lefse差异物种的upset图######
###————————————————————————————————————————###
# 安装和加载必要的包
library(ComplexUpset)
library(ggplot2)


all_cohort_sig <- read.csv("05_composition_alpha_beta_lefse/all_cohort_LEfSe_significant_species.csv")
asia_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Asia_LEfSe_significant_species.csv")
europe_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Europe_LEfSe_significant_species.csv")
north_america_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/North America_LEfSe_significant_species.csv")
oceania_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Oceania_LEfSe_significant_species.csv")

# 步骤1: 提取每个队列的Taxa列表
all_cohort_taxa <- all_cohort_sig$Taxa
asia_taxa <- asia_sig$Taxa
europe_taxa <- europe_sig$Taxa
north_america_taxa <- north_america_sig$Taxa
oceania_taxa <- oceania_sig$Taxa

# 步骤2: 创建所有唯一物种的列表
all_unique_taxa <- unique(c(all_cohort_taxa, asia_taxa, europe_taxa, 
                            north_america_taxa, oceania_taxa))

# 步骤3: 创建用于UpSet图的数据框
upset_data <- data.frame(
  Taxa = all_unique_taxa,
  All_Cohort = all_unique_taxa %in% all_cohort_taxa,
  Asia = all_unique_taxa %in% asia_taxa,
  Europe = all_unique_taxa %in% europe_taxa,
  North_America = all_unique_taxa %in% north_america_taxa,
  Oceania = all_unique_taxa %in% oceania_taxa
)

# 更美观的UpSet图
upset_plot_enhanced <- upset(
  upset_data,
  intersect = c("All_Cohort", "Asia", "Europe", "North_America", "Oceania"),
  name = "Differential Taxa Across Cohorts",
  width_ratio = 0.3,
  min_size = 0,
  
  # 自定义集合大小条形图
  set_sizes = (
    upset_set_size(
      geom = geom_bar(
        aes(fill = group),
        width = 0.6
      )
    )
    + geom_text(
      aes(label = ..count..), 
      hjust = 1.2, 
      stat = 'count',
      size = 3.5
    )
    + scale_fill_manual(
      values = c(
        "All_Cohort" = "#E64B35",
        "Asia" = "#4DBBD5",
        "Europe" = "#00A087",
        "North_America" = "#3C5488",
        "Oceania" = "#F39B7F"
      )
    )
    + theme(legend.position = "none")
  ),
  
  # 自定义交集大小条形图
  base_annotations = list(
    'Intersection size' = intersection_size(
      counts = TRUE,
      text = list(size = 3.5, vjust = -0.5),
      bar_number_threshold = 1
    ) + scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
  ),
  
  # 排序方式
  sort_sets = FALSE,  # 或 'ascending', 'descending'
  sort_intersections = 'descending',  # 按交集大小降序排列
  
  # 主题设置
  themes = upset_modify_themes(
    list(
      'intersections_matrix' = theme(
        text = element_text(size = 20),
        panel.grid = element_blank()
      ),
      'overall' = theme(
        text = element_text(size = 20, family = "Arial")
      )
    )
  )
)

print(upset_plot_enhanced)

ggsave("05_composition_alpha_beta_lefse/lefse_sig_taxo_upset_plot.pdf", upset_plot_enhanced,
       width = 9.96, height = 6.92)



###————————————————————————————————————————###
######taxa在所有continent和all_cohort中，在CRC富集还是在CTR富集还是不富集热图######
###————————————————————————————————————————###
library(dplyr)

all_cohort_sig <- read.csv("05_composition_alpha_beta_lefse/all_cohort_LEfSe_significant_species.csv")
asia_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Asia_LEfSe_significant_species.csv")
europe_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Europe_LEfSe_significant_species.csv")
north_america_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/North America_LEfSe_significant_species.csv")
oceania_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Oceania_LEfSe_significant_species.csv")

# 1. 为每个数据框添加队列名称和富集信息
process_df <- function(df, cohort_name) {
  if(nrow(df) == 0) {
    return(data.frame(Taxa = character(), 
                      cohort = character(), 
                      enrichment = character()))
  }
  df %>%
    mutate(cohort = cohort_name,
           enrichment = ifelse(Group == "CRC", "CRC", "CTR")) %>%
    select(Taxa, cohort, enrichment)
}

# 2. 处理所有数据框并合并
combined <- bind_rows(
  process_df(all_cohort_sig, "all_cohort"),
  process_df(asia_sig, "asia"),
  process_df(europe_sig, "europe"),
  process_df(north_america_sig, "north_america"),
  process_df(oceania_sig, "oceania")
)

# 3. 转换为宽格式
library(tidyr)

result <- combined %>%
  pivot_wider(names_from = cohort, 
              values_from = enrichment,
              values_fill = "NS") %>%
  select(Taxa, all_cohort, asia, europe, north_america, oceania)

# 统计每个物种在多少个队列中显著
result$n_significant <- rowSums(result[, -1] != "NS")
# 按显著队列数排序
result <- result[order(-result$n_significant), ]

# 可视化（热图）
library(pheatmap)
library(ggplot2)

# 准备热图数据（将CRC=1, CTR=-1, NS=0）
heatmap_data <- result[, 2:6]
rownames(heatmap_data) <- result$Taxa

heatmap_matrix <- apply(heatmap_data, 2, function(x) {
  ifelse(x == "CRC", 1, ifelse(x == "CTR", -1, 0))
})


# 绘制热图
p1 <- pheatmap(heatmap_matrix,
         color = colorRampPalette(c("#f6b5c6", "grey90", "#A8D5BA"))(3),
         breaks = c(-1.5, -0.5, 0.5, 1.5),
         cluster_cols = FALSE,
         cluster_rows = TRUE,
         show_rownames = FALSE,
         cutree_rows = 5,
         fontsize_col = 20,
         main = "Taxa Enrichment Across Cohorts",
         angle_col = 45,   # ✅ X轴列标签倾斜45度
         show_legend = FALSE)
         
p1

ggsave(filename = "05_composition_alpha_beta_lefse/taxa_lefse_enriched_pheatmap.pdf",
       p1, width = 3,height = 7)




###————————————————————————————————————————###
######Asia、Europe、North_america、Oceania4个大洲CRC组和CTR组的物种显著的频数分布直方图加核密度图######
###————————————————————————————————————————###
setwd("D:/crc/")

# 加载必要的包
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)  # 用于组合图形

asia_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Asia_LEfSe_significant_species.csv")
europe_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Europe_LEfSe_significant_species.csv")
north_america_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/North America_LEfSe_significant_species.csv")
oceania_sig <- read.csv("05_composition_alpha_beta_lefse/LEfSe_results_by_continent/Oceania_LEfSe_significant_species.csv")

# 1. 准备数据
# 假设你的数据框已经加载为：asia_sig, europe_sig, north_america_sig, oceania_sig

# 为每个数据框添加队列标识
asia_sig$cohort <- "Asia"
europe_sig$cohort <- "Europe"
north_america_sig$cohort <- "North_America"
oceania_sig$cohort <- "Oceania"

# 合并所有数据框
all_sig <- bind_rows(asia_sig, europe_sig, north_america_sig, oceania_sig)

# 2. 统计每个taxa在不同队列中出现的次数
# 分别统计CRC和CTR组
taxa_count_CRC <- all_sig %>%
  filter(Group == "CRC") %>%
  group_by(Taxa) %>%  # 假设taxa列名为"taxa"，请根据实际情况修改
  summarise(n_cohorts = n_distinct(cohort)) %>%
  ungroup()

taxa_count_CTR <- all_sig %>%
  filter(Group == "CTR") %>%
  group_by(Taxa) %>%
  summarise(n_cohorts = n_distinct(cohort)) %>%
  ungroup()

# 3. 查看统计结果
table(taxa_count_CRC$n_cohorts)
table(taxa_count_CTR$n_cohorts)

# 4. 绘制CRC组的频数分布直方图+核密度图
p1 <- ggplot(taxa_count_CRC, aes(x = n_cohorts)) +
  geom_histogram(aes(y = after_stat(density)), 
                 binwidth = 1, 
                 fill = "#f6b5c6", 
                 color = "#f6b5c6", 
                 alpha = 0.5,
                 boundary = 0.5) +
  geom_density(alpha = 0.3, fill = NA, 
               color = "#f6b5c6", linewidth = 1,
               bw = "nrd0", adjust = 2) +
  scale_x_continuous(breaks = 1:4, limits = c(0.5, 4.5)) +
  scale_y_continuous(expand = c(0,0))+
  labs(title = "Significant differences in the distribution of taxa among the CRC groups",
       x = "The number of cohorts with differences",
       y = "Density") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))

# 5. 绘制CTR组的频数分布直方图+核密度图
p2 <- ggplot(taxa_count_CTR, aes(x = n_cohorts)) +
  geom_histogram(aes(y = after_stat(density)), 
                 binwidth = 1, 
                 fill = "#A8D5BA", 
                 color = "#A8D5BA", 
                 alpha = 0.5,
                 boundary = 0.5) +
  geom_density(alpha = 0.3, fill = NA, 
               color = "#A8D5BA", linewidth = 1,
               bw = "nrd0", adjust = 2) +
  scale_x_continuous(breaks = 1:4, limits = c(0.5, 4.5)) +
  scale_y_continuous(expand = c(0,0))+
  labs(title = "Significant differences in the distribution of taxa among the CTR groups",
       x = "The number of cohorts with differences",
       y = "Density") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))

# 6. 组合两个图形
combined_plot <- p1 / p2
print(combined_plot)

# 保存图形
ggsave("05_composition_alpha_beta_lefse/CRC_CTR_cohort_sigtaxa_distribution.pdf", 
       combined_plot,
       width = 2.5,
       height = 6)



###————————————————————————————————————————###
######做多因素方差分析，看大洲对微生物组的影响######
###————————————————————————————————————————###
setwd("D:/crc/")

# 导入crc组和ctr组的物种相对丰度表
crc_ctr_bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204_CRC_CTR.csv", row.names = 1)
# 导入crc组和ctr组的metadata
crc_ctr_metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv")


library(vegan)
library(dplyr)
library(tibble)

## 1. 对齐样本
common_samples <- intersect(colnames(crc_ctr_bac_fun), crc_ctr_metadata$SampleID)

abun <- crc_ctr_bac_fun[, common_samples, drop = FALSE]  # 物种x样本
meta <- crc_ctr_metadata %>%
  filter(SampleID %in% common_samples) %>%
  column_to_rownames("SampleID")

# 按丰度表的样本顺序重排metadata
meta <- meta[common_samples, , drop = FALSE]

## 2. 变量类型处理（分类变量转factor，连续变量保留numeric）
meta <- meta %>%
  mutate(
    continent = factor(continent),
    Cohort = factor(Cohort),
    country = factor(country),
    `Study.condition` = factor(`Study.condition`),
    Sex = factor(Sex),
    Age = as.numeric(Age),
    BMI = as.numeric(BMI)
  )

## 3. 丰度矩阵：样本x物种 + 变换（常用 Hellinger 或 log1p）
X <- t(abun)                       # 样本x物种


## 4. 距离矩阵（Bray-Curtis）
d <- vegdist(X, method = "bray")

## 5. 多因素 PERMANOVA
# 注意 Study.condition 有点号，公式里用反引号 `...`
fit <- adonis2(
  d ~ continent+`Study.condition`,
  data = meta,
  permutations = 999,
  by = "margin"   # 给出每个变量在控制其他变量后的边际效应
)

fit

bd <- betadisper(d, meta$continent)
permutest(bd, permutations = 999)

library(ggplot2)

## 可视化
# PCoA分析
pcoa <- cmdscale(d, eig = TRUE, k = 2)

# 提取坐标和解释度
pcoa_df <- data.frame(
  PCoA1 = pcoa$points[,1],
  PCoA2 = pcoa$points[,2],
  Continent = meta$continent
)

var_exp <- pcoa$eig / sum(pcoa$eig) * 100

# 绘图
continent_pcoa <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = Continent)) +
  geom_point(size = 3, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 2) + # 添加置信椭圆
  scale_color_manual(values = c("Oceania"="#B5AED5",
                                "North America"="#B2E6FD",
                                "Europe"="#B8D2CC",
                                "Asia"="#E8B2A7")) + 
  labs(x = paste0("PCoA1 (", round(var_exp[1], 2), "%)"),
       y = paste0("PCoA2 (", round(var_exp[2], 2), "%)"),
       subtitle = "P=0.001 R2=0.027") +
  theme_bw() +
  ggtitle("PCoA of Community Composition by Continent") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20, color = "black"))
print(continent_pcoa)

ggsave(filename = "05_composition_alpha_beta_lefse/4continent_PCOA.pdf",
       continent_pcoa, width = 7,height = 6)



  

  























