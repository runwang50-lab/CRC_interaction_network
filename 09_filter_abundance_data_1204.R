######重新过滤包含腺瘤样本的数据######
###——————尽量一共留下1000个物种——————###
######基于流行率和丰度均值筛选细菌物种######
origin_bac <- read.csv("01_batch_abundance/batch_bac.species.relative.abundance.txt",sep = "\t",row.names = 1)

#计算每个物种的流行率（丰度大于0.0001）
bac_prevalence <- apply(origin_bac, 1, function(x) sum(x > 0.0001) / ncol(origin_bac))

# 计算每个物种的平均丰度
bac_mean_abundance <- rowMeans(origin_bac)

# 筛选流行率大于10%且平均丰度大于0.0002的物种
bac_filtered_species <- rownames(origin_bac)[bac_prevalence > 0.1 & bac_mean_abundance > 0.0002]

# 提取这些物种的丰度表
filtered_bac <- origin_bac[bac_filtered_species, ]

#导出筛选后的细菌丰度表
write.csv(filtered_bac,file = "09_filter_abundance_data(include_adenoma)_1204/bac_species_relative_abundance_filter_539.csv",row.names = TRUE,quote = FALSE)

######基于流行率和丰度均值筛选真菌物种######
origin_fun <- read.csv("01_batch_abundance/batch_fun.species.relative.abundance.txt",sep = "\t",row.names = 1)

# 计算每个物种的流行率（丰度大于0.0001）
fun_prevalence <- apply(origin_fun, 1, function(x) sum(x > 0.0001) / ncol(origin_fun))

# 计算每个物种的平均丰度
fun_mean_abundance <- rowMeans(origin_fun)

# 筛选流行率大于10%且平均丰度大于0.0002的物种
fun_filtered_species <- rownames(origin_fun)[fun_prevalence > 0.1 & fun_mean_abundance > 0.0002]

# 提取这些物种的丰度表
filtered_fun <- origin_fun[fun_filtered_species, ]

#导出筛选后的真菌丰度表
write.csv(filtered_fun,file = "09_filter_abundance_data(include_adenoma)_1204/fun_species_relative_abundance_filter_665.csv",row.names = TRUE,quote = FALSE)



######过滤后的细菌加真菌相对丰度表合并######
filtered_bac <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac_species_relative_abundance_filter_539.csv")
filtered_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/fun_species_relative_abundance_filter_665.csv")

filtered_bac_fun <- rbind(filtered_bac,filtered_fun)

write.csv(filtered_bac_fun,file = "09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204.csv",row.names = FALSE,quote = FALSE)


######将过滤后的真菌和细菌丰度表挑出CRC组、CTR组、腺瘤组的样本分别保存######
filtered_bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204.csv")
metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025.csv")

# 获取所有分组的唯一值
groups <- unique(metadata$Study.condition)

# 遍历每个分组，保存对应的样本数据
for (group in groups) {
  # 提取当前分组的样本编号
  samples_in_group <- metadata$SampleID[metadata$Study.condition == group]
  
  # 筛选出当前分组的样本列
  group_abundance <- filtered_bac_fun[, c("X", samples_in_group)]
  
  # 保存到文件
  file_name <- paste0("bac+fun_species_relative_abundance_filter_1204_", group, ".csv")
  write.csv(group_abundance, file_name, row.names = FALSE)
  
  # 打印保存信息
  cat("Saved data for group", group, "to", file_name, "\n")
}
# 将上述文件放到09_filter_abundance_data(include_adenoma)_1204文件里



######画散点图，展示物种的过滤######
setwd("D:/crc")

library(ggplot2)
library(dplyr)

origin_bac <- read.csv("01_batch_abundance/batch_bac.species.relative.abundance.txt",sep = "\t",row.names = 1)
origin_fun <- read.csv("01_batch_abundance/batch_fun.species.relative.abundance.txt",sep = "\t",row.names = 1)

# 计算流行率和平均相对丰度的函数
calculate_prevalence_abundance <- function(abundance_table, type, presence_threshold = 0.0001) {
  # 计算每个物种的流行率
  # 丰度 > 0.0001 认为物种存在
  prevalence <- rowSums(abundance_table > presence_threshold) / ncol(abundance_table)
  
  # 计算每个物种的平均相对丰度
  mean_abundance <- rowMeans(abundance_table)
  
  # 组合成数据框
  data.frame(
    species = rownames(abundance_table),
    prevalence = prevalence,
    mean_abundance = mean_abundance,
    type = type,
    stringsAsFactors = FALSE
  )
}

# 分别计算细菌和真菌的数据
bacteria_data <- calculate_prevalence_abundance(origin_bac, "Bacteria")
fungi_data <- calculate_prevalence_abundance(origin_fun, "Fungi")

# 合并数据
combined_data <- rbind(bacteria_data, fungi_data)

# 设置阈值
prevalence_threshold <- 0.10  # 10%
abundance_threshold <- 0.0002

# 添加颜色分组列
combined_data <- combined_data %>%
  mutate(
    color_group = case_when(
      prevalence < prevalence_threshold | mean_abundance < abundance_threshold ~ "Below threshold",
      type == "Bacteria" ~ "Bacteria (above threshold)",
      type == "Fungi" ~ "Fungi (above threshold)"
    )
  )

# 绘制散点图
# 对数坐标版本 - 更适合微生物组数据
p_dot <- ggplot(combined_data, aes(x = prevalence, y = mean_abundance, color = color_group)) +
  geom_point(alpha = 0.5, size = 2) +
  scale_color_manual(
    values = c(
      "Below threshold" = "grey70",
      "Bacteria (above threshold)" = "#0072B2",
      "Fungi (above threshold)" = "#D55E00"
    ),
    name = "Category"
  ) +
  geom_hline(yintercept = abundance_threshold, linetype = "dashed", color = "black", alpha = 0.5) +
  geom_vline(xintercept = prevalence_threshold, linetype = "dashed", color = "black", alpha = 0.5) +
  labs(
    x = "Prevalence (%)",
    y = "Mean Relative Abundance (log10)",
    title = "Prevalence vs Mean Relative Abundance"
  ) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_log10(
    labels = scales::scientific,
    breaks = scales::trans_breaks("log10", function(x) 10^x)
  ) +
  annotation_logticks(sides = "l") +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 5, face = "bold", color = "black"),
    axis.text = element_text(size = 5,color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 5, face = "bold"),
    legend.text = element_text(size = 5),
    # 坐标轴线条（x/y轴主线）宽度 0.5pt
    axis.line = element_line(linewidth = 0.5),
    # 刻度线（tick）宽度 0.5pt
    axis.ticks = element_line(linewidth = 0.5)
  )

p_dot

ggsave(filename = "09_filter_abundance_data(include_adenoma)_1204/prevalence_mean_abundance_filter.pdf", 
       p_dot,width = 8.5, height = 7)

# 统计各类别的数量
summary_stats <- combined_data %>%
  group_by(color_group, type) %>%
  summarise(count = n(), .groups = "drop")
print(summary_stats)



######画瀑布图，展示过滤后的细菌和真菌的门水平丰度分布######
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggalluvial)

filtered_bac <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac_species_relative_abundance_filter_539.csv", row.names = 1)

# 转换数据为长格式
df_bac_long <- filtered_bac %>%
  tibble::rownames_to_column("Species") %>%
  pivot_longer(-Species, names_to = "Sample", values_to = "Abundance")

library(stringr)

# 使用正则表达式：(?<=p__) 匹配p__之后，[^|]+ 匹配非|的字符
df_bac_long$phylum <- str_extract(df_bac_long$Species, "(?<=p__)[^|]+")

# 按门汇总
df_bac_phylum <- df_bac_long %>%
  group_by(Sample, phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = 'drop')

# 计算门的总丰度，用于排序
bac_phylum_order <- df_bac_phylum %>%
  group_by(phylum) %>%
  summarise(Total = sum(Abundance)) %>%
  arrange(desc(Total)) %>%
  pull(phylum)

# 只保留TOP5"Firmicutes","Bacteroidetes","Proteobacteria","Actinobacteria","Verrucomicrobia"属，剩下的属为others
keep_phylum <- c("Firmicutes","Bacteroidetes","Proteobacteria","Actinobacteria","Verrucomicrobia")

df_bac_phylum <- df_bac_phylum %>%
  mutate(phylum = if_else(phylum %in% keep_phylum, phylum, "others"))


# 设置门的顺序（从高到低）
df_bac_phylum$phylum <- factor(df_bac_phylum$phylum, 
                               levels = c("Firmicutes",
                                          "Bacteroidetes",
                                          "Proteobacteria",
                                          "Actinobacteria",
                                          "Verrucomicrobia",
                                          "others"))

my_colors <- c(
  "Firmicutes" = "#b3e2cd",
  "Bacteroidetes" = "#fdcdac",
  "Proteobacteria" = "#cbd5e8",
  "Actinobacteria" = "#f4cae4",
  "Verrucomicrobia" = "#e6f5c9",
  "others" = "#D9D9D9"
)

# 设置横坐标Sample的顺序，按照Firmicutes门丰度从低到高排序
# 计算每个样本中Firmicutes的丰度，并按丰度排序样本
sample_order <- df_bac_phylum %>%
  filter(phylum == "Firmicutes") %>%
  arrange(desc(Abundance)) %>%  # 从低到高排序
  pull(Sample)

# 将Sample设置为factor，并指定顺序
df_bac_phylum$Sample <- factor(df_bac_phylum$Sample, levels = sample_order)

p_bac <- ggplot(df_bac_phylum, aes(x = Sample, y = Abundance, fill = phylum, group = phylum)) +
  geom_col(position = "fill", linewidth =0.2, width = 1, alpha =0.5) +
  labs(title = "Phylum-level Abundance Distribution Across Samples",
       x = "Sample",
       y = "Abundance",
       fill = "Phylum") +
  theme_bw() +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(expand = c(0, 0))+
  theme(
    axis.ticks.x = element_blank(),  # 去掉横坐标刻度线
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_blank(),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10)
  )
p_bac

ggsave(filename = "09_filter_abundance_data(include_adenoma)_1204/filtered_bac_phylum_distribution.pdf", 
       p_bac, width = 9.5, height = 7)


filtered_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/fun_species_relative_abundance_filter_665.csv",row.names = 1)

# 转换数据为长格式
df_fun_long <- filtered_fun %>%
  tibble::rownames_to_column("Species") %>%
  pivot_longer(-Species, names_to = "Sample", values_to = "Abundance")

library(stringr)

# 使用正则表达式：(?<=p__) 匹配p__之后，[^|]+ 匹配非|的字符
df_fun_long$phylum <- str_extract(df_fun_long$Species, "(?<=p__)[^|]+")

# 按门汇总
df_fun_phylum <- df_fun_long %>%
  group_by(Sample, phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = 'drop')

# 计算门的总丰度，用于排序
fun_phylum_order <- df_fun_phylum %>%
  group_by(phylum) %>%
  summarise(Total = sum(Abundance)) %>%
  arrange(desc(Total)) %>%
  pull(phylum)

# 只保留TOP5"Ascomycota","Basidiomycota","Mucoromycota","Chytridiomycota","Zoopagomycota"5个属，剩下的为others
keep_fun_phylum <- c("Ascomycota","Basidiomycota","Mucoromycota","Chytridiomycota","Zoopagomycota")

df_fun_phylum <- df_fun_phylum %>%
  mutate(phylum = if_else(phylum %in% keep_fun_phylum, phylum, "others"))

# 设置门的顺序（从高到低）
df_fun_phylum$phylum <- factor(df_fun_phylum$phylum, 
                               levels = c("Ascomycota",
                                          "Basidiomycota",
                                          "Mucoromycota",
                                          "Chytridiomycota",
                                          "Zoopagomycota",
                                          "others"))

my_fun_colors <- c(
  "Ascomycota" = "#7fc97f",
  "Basidiomycota" = "#beaed4",
  "Mucoromycota" = "#fdc086",
  "Chytridiomycota" = "#ffff99",
  "Zoopagomycota" = "#386cb0",
  "others" = "#D9D9D9"
)

# 设置横坐标Sample的顺序，按照Ascomycota门丰度从低到高排序
# 计算每个样本中Ascomycota的丰度，并按丰度排序样本
fun_sample_order <- df_fun_phylum %>%
  filter(phylum == "Ascomycota") %>%
  arrange(desc(Abundance)) %>%  # 从低到高排序
  pull(Sample)

# 将Sample设置为factor，并指定顺序
df_fun_phylum$Sample <- factor(df_fun_phylum$Sample, levels = fun_sample_order)

p_fun <- ggplot(df_fun_phylum, aes(x = Sample, y = Abundance, fill = phylum, group = phylum)) +
  geom_col(position = "fill", linewidth =0.2, width = 1, alpha =0.5) +
  labs(title = "Phylum-level Abundance Distribution Across Samples",
       x = "Sample",
       y = "Abundance",
       fill = "Phylum") +
  scale_y_continuous(expand = c(0,0))+# 调整y轴属性，使柱子与X轴坐标接触
  theme_bw() +
  scale_fill_manual(values = my_fun_colors) +
  theme(
    axis.ticks.x = element_blank(),  # 去掉横坐标刻度线
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_blank(),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10)
  )
p_fun

ggsave(filename = "09_filter_abundance_data(include_adenoma)_1204/filtered_fun_phylum_distribution.pdf", 
       p_fun, width = 9.5, height = 7)



######将过滤后的真菌和细菌丰度表挑出CRC组、CTR组的样本一起保存######

filtered_bac_fun <- read.csv("09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204.csv", row.names = 1)

metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025.csv",check.names = FALSE)

# 筛选metadata
crc_ctr_metadata <- metadata[metadata$Study.condition %in% c("CRC", "CTR"), ]

# 提取对应样本（确保样本存在于数据框中）
common_samples <- intersect(colnames(filtered_bac_fun), crc_ctr_metadata$SampleID)
crc_ctr_filtered_bac_fun <- filtered_bac_fun[, common_samples]

write.csv(crc_ctr_filtered_bac_fun, file = "09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_relative_abundance_filter_1204_CRC_CTR.csv")



