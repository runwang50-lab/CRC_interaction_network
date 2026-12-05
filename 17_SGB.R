
###—————————————————————————————————###
######根据SGB的checkm结果，画出SGB质量分布散点图，标出IB和FN######
###—————————————————————————————————###
setwd("D:/crc/")

# 读入所有行
#lines <- readLines("17_SGB_gtdbtk_annotation/all_sgb_checkm/checkm_result.txt")

# 去掉横线
#lines <- lines[!grepl("^-+", lines)]

# 写入临时文件
#writeLines(lines, "17_SGB_gtdbtk_annotation/all_sgb_checkm/checkm_result_clean.txt")

# 再读取，15列
sgb_checkm <- read.table("17_SGB_gtdbtk_annotation/all_sgb_checkm/checkm_result_clean.txt",
                     header = TRUE,
                     sep = "",
                     strip.white = TRUE,
                     fill = TRUE,
                     check.names = FALSE)

library(ggplot2)
library(dplyr)

# 创建颜色分组
sgb_checkm$color_group <- ifelse(sgb_checkm$BinId %in% c("SRR6915207.87.re", "SRR6915223.52.re"), "#79CAC3",
                                 ifelse(sgb_checkm$BinId == "ERR1018241.55.re", "#bf99cc", "grey85"))

level_order <- c("grey85", "#bf99cc", "#79CAC3")
sgb_checkm <- sgb_checkm %>%
  mutate(color_group = factor(color_group, levels = level_order)) %>%
  arrange(color_group)

# 绘图
sgbs <-  ggplot(sgb_checkm, aes(x = Completeness, y = Contamination)) +
  # 添加高质量区域的背景色（Completeness > 90, Contamination < 5）
  annotate("rect", 
           xmin = 90, xmax = Inf, 
           ymin = -Inf, ymax = 5, 
           fill = "#EFCEAB", alpha = 0.4) +
  # 添加阈值线
  geom_vline(xintercept = 90, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "black", linewidth = 0.8) +
  # 添加散点
  geom_point(aes(color = color_group), size = 2) +
  # 设置颜色
  scale_color_identity() +
  # 设置主题和标签
  labs(x = "Completeness (%)", 
       y = "Contamination (%)",
       title = "CheckM Quality Assessment") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))+ 

# 如果需要添加图例说明特定点
# 可以使用以下代码添加文本标签
  geom_text(data = subset(sgb_checkm, BinId %in% c("SRR6915207.87.re", "SRR6915223.52.re", "ERR1018241.55.re")),
             aes(label = BinId), hjust = -0.1, vjust = 0.5, size = 3)
print(sgbs)

ggsave(filename = "17_SGB_gtdbtk_annotation/sgb_checkm_quality.pdf",
       sgbs, width = 5,height = 5)



###—————————————————————————————————###
######SGB的gtdbtk注释结果和样本metadata合并######
###—————————————————————————————————###
setwd("D:/crc/")

gtdbtk <- read.table("17_SGB_gtdbtk_annotation/gtdbtk.tsv", sep = "\t")





###—————————————————————————————————###
######SGB的系统发育树######
###—————————————————————————————————###
setwd("D:/crc/")

# 加载包，ggtree一定要用github版本
#remotes::install_github("YuLab-SMU/ggtree")
library(ggtree)
library(ggplot2)
library(treeio)
library(ggtreeExtra)
library(tidyverse)
library(ggnewscale)

# 读取树文件
tree <- read.tree("17_SGB_gtdbtk_annotation/all_sgb_mashtree.dnd")

sgb_checkm <- read.table("17_SGB_gtdbtk_annotation/all_sgb_checkm/checkm_result_clean.txt",
                         header = TRUE,
                         sep = "",
                         strip.white = TRUE,
                         fill = TRUE,
                         check.names = FALSE)

## sgb_checkm 按tip顺序重排
idx_checkm <- match(tree$tip.label, sgb_checkm$BinId)
sgb_checkm <- sgb_checkm[idx_checkm, ]


sgb_metadata <- read.csv("17_SGB_gtdbtk_annotation/gtdbtk_study_condition.csv")

sgb_metadata$continent <- case_when(
  sgb_metadata$country %in% c("JAP", "CHN") ~ "Asia",
  sgb_metadata$country %in% c("USA", "Canada") ~ "North_America",
  sgb_metadata$country %in% c("GER", "FRA", "ITA") ~ "Europe",
  sgb_metadata$country == "AUS" ~ "Oceania",
  TRUE ~ NA_character_   # 其他/缺失赋值NA
)

sgb_metadata$user_genome <- paste0(sgb_metadata$user_genome, ".re")
sgb_metadata$phylum <- sub(".*p__(.*?);c__.*", "\\1", sgb_metadata$classification)
sgb_metadata$phylum <- sub("_.*", "", sgb_metadata$phylum)

## sgb_metadata 按tip顺序重排
idx_meta <- match(tree$tip.label, sgb_metadata$user_genome)
sgb_metadata <- sgb_metadata[idx_meta, ]


retain_phylum <- c("Firmicutes","Bacteroidota","Proteobacteria","Actinobacteriota","Verrucomicrobiota")
sgb_metadata$phylum <- ifelse(sgb_metadata$phylum %in% retain_phylum, 
                              sgb_metadata$phylum, 
                              "others")

sgb_metadata$Age[sgb_metadata$Age == "unknown"] <- NA
# 转为数值型
sgb_metadata$Age <- as.numeric(sgb_metadata$Age)



group_info <- data.frame(
  taxa = tree$tip.label
)

# 3. 创建tip.label与phylum的映射
# 确保metadata中的user_genome列与tree$tip.label匹配
# 4. 创建注释数据框 - 关键：使用match()按照tree$tip.label的顺序匹配
annotation_df <- data.frame(
  label = tree$tip.label,
  phylum = sgb_metadata$phylum[match(tree$tip.label, sgb_metadata$user_genome)]
)


# 基础绘图
p <- ggtree(tree, layout = "circular") %<+% annotation_df +
  layout_fan(angle = 90) +  # 设置扇形布局，角度为90度
  
  # 添加系统发育树的线条，按门级分类着色
  geom_aline(aes(color = phylum), linetype = "solid", linewidth = 0.5,alpha = 0.7) + 
  # 设置系统发育树线条颜色（门级分类）
  scale_color_manual(name = "I: Taxonomy",
                     values = c("Firmicutes" = "#b3e2cd",
                       "Bacteroidota" = "#fdcdac",
                       "Proteobacteria" = "#cbd5e8",
                       "Actinobacteriota" = "#f4cae4",
                       "Verrucomicrobiota" = "#e6f5c9",
                       "others" = "#D9D9D9"),
                     guide = guide_legend(order = 1)) +

  # 加sgb来自的样本的Study.condition情况注释
  geom_fruit(data = sgb_metadata %>% select(user_genome, Study.condition),
             geom = geom_bar,
             stat = "identity",
             aes(y = user_genome, x = 1, fill = Study.condition),  # x=1表示固定宽度条形
             pwidth = 0.1,    # 环形宽度比例
             offset = 0.01,    # 与树的偏移距离
             alpha = 0.7
             ) +
  scale_fill_manual(name = "II: Study condition",
                    values = c("CRC" = "#f6b5c6",
                               "CTR" = "#A8D5BA",
                               "Adenoma" = "#FFE66D"),
                    guide = guide_legend(order = 2)) +
  
  # 开启新的填充颜色标度
  new_scale_fill() +
  # 加sgb来自的样本的continent情况注释
  geom_fruit(data = sgb_metadata %>% select(user_genome, continent),
             geom = geom_bar,
             stat = "identity",
             aes(y = user_genome, x = 1, fill = continent),  # x=1表示固定宽度条形
             pwidth = 0.1,    # 环形宽度比例
             offset = 0.01,    # 与树的偏移距离
             alpha = 0.7
  ) +
  scale_fill_manual(name = "III: Continent",
                    values = c("Oceania"="#B5AED5",
                               "North_America"="#B2E6FD",
                               "Europe"="#B8D2CC",
                               "Asia"="#E8B2A7"),
                    guide = guide_legend(order = 3)) +
  
  # 开启新的填充颜色标度
  new_scale_fill() +
  # 加sgb来自的样本的gender情况注释
  geom_fruit(data = sgb_metadata %>% select(user_genome, Sex),
             geom = geom_bar,
             stat = "identity",
             aes(y = user_genome, x = 1, fill = Sex),  # x=1表示固定宽度条形
             pwidth = 0.1,    # 环形宽度比例
             offset = 0.01,    # 与树的偏移距离
             alpha = 0.7
  ) +
  scale_fill_manual(name = "IV: Gender",
                    values = c("female"='#F2300F',
                               "male"='#E1BD6D',
                               'unknown'='grey70'),
                    guide = guide_legend(order = 4)) +
  
  # 开启新的填充颜色标度，用于下一个图层
  new_scale_fill() +
  # 第二组fruit图层：Age
  geom_fruit(data = sgb_metadata %>% select(user_genome, Age),
             geom = geom_bar,
             stat = "identity",
             aes(y = user_genome, x = 1, fill = Age),  # Prop表示PGP功能比
             pwidth = 0.1,    # 环形宽度
             offset = 0.01,     # 偏移量
             alpha = 0.7
             ) +
  # 设置Age的连续颜色梯度
  scale_fill_gradientn(name = "V: Age",
                       colours = colorRampPalette(c("white", "#edaa53", "#388E3C"))(100),
                       guide = guide_colorbar(
                         order = 5,                    # 图例顺序3
                         direction = "horizontal",     # 水平方向
                         title.position = "top",       # 标题在顶部
                         barwidth = unit(3, "cm"),     # 颜色条宽度
                         barheight = unit(0.3, "cm"),  # 颜色条高度
                         label.position = "bottom"     # 标签在底部
                         )) +
  
  # 开启新的填充颜色标度，用于下一个图层
  new_scale_fill() +
  # SGB的Completeness
  geom_fruit(data = sgb_checkm %>% select(BinId, Completeness),  # 添加固定标签
             geom = geom_bar,
             aes(y = BinId, x = Completeness),  # SUM为GCF总数
             fill = "#4198ac",
             stat = "identity",
             width = 0.8,      # 条形宽度
             pwidth = 0.25,     # 环形宽度
             offset = 0.01,     # 偏移量
             alpha = 0.7
             ) +
  
  # 开启新的填充颜色标度，用于下一个图层
  new_scale_fill() +
  # SGB的Completeness
  geom_fruit(data = sgb_checkm %>% select(BinId, Contamination),  # 添加固定标签
             geom = geom_bar,
             aes(y = BinId, x = Contamination),  # SUM为GCF总数
             fill = "#AB4823",
             stat = "identity",
             width = 0.8,      # 条形宽度
             pwidth = 0.25,     # 环形宽度
             offset = 0.01,     # 偏移量
             alpha = 0.7
  ) +
  geom_point2(
    aes(subset = (label == "ERR1018241.55.re" | label == "SRR6915223.52.re")),
    shape = 8,      # 星形
    size = 5,
    color = "red",
    stroke = 1.5
  )
print(p)

ggsave(filename = "17_SGB_gtdbtk_annotation/SGB_Phylogenetic_tree.pdf",
       p,width = 10,height = 10)






