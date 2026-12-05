###—————————————————————————————————###
######共享通路影响力评分_SPIS结果######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(tidyverse)

fn_SPIS <- read.csv("SPIS_Fusobacterium_nucleatum.csv")

fn_SPIS <- fn_SPIS %>%
  mutate(SPIS_log = log10(SPIS),
         mean_w_si_log = log10(mean_w_si))

#age散点箱线图和前面的bmi一样的操作
SPIS_log <- fn_SPIS$SPIS_log #获取age数据
SPIS_log_label <- data.frame("x" = rep('class',3),
                        "y" = c(median(na.omit(SPIS_log)),
                                quantile(na.omit(SPIS_log), 0.25),
                                quantile(na.omit(SPIS_log), 0.75)))
plot_SPIS_log <-
  fn_SPIS$SPIS_log %>% #提取数据构建数据框plot
  data.frame(class = "class", value = .) %>%
  ggplot(aes(x = class, y = value)) +
  geom_boxplot(outlier.shape = NA, width = 0.4) + #箱线图
  geom_dotplot(binaxis = "y",color = "#b6b3d6",
               fill = "#b6b3d6",binwidth = 0.18,
               stackdir = "center",dotsize = 1,
               alpha = 1) + #plot散点
  theme_bw() +
  labs(x = "", y = "", title = "SPIS") +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))+
  geom_label(data = SPIS_log_label, aes(x=x,y=y,label=sprintf("%.1f", y)),
             label.size=NA,
             colour = "white",fill=alpha('grey80',0.8),size=4)
plot_SPIS_log

#age散点箱线图和前面的bmi一样的操作
mean_w_si_log <- fn_SPIS$mean_w_si_log #获取age数据
mean_w_si_log_label <- data.frame("x" = rep('class',3),
                             "y" = c(median(na.omit(mean_w_si_log)),
                                     quantile(na.omit(mean_w_si_log), 0.25),
                                     quantile(na.omit(mean_w_si_log), 0.75)))
plot_mean_w_si_log <-
  fn_SPIS$mean_w_si_log %>% #提取数据构建数据框plot
  data.frame(class = "class", value = .) %>%
  ggplot(aes(x = class, y = value)) +
  geom_boxplot(outlier.shape = NA, width = 0.4) + #箱线图
  geom_dotplot(binaxis = "y",color = "#F1837A",
               fill = "#F1837A",binwidth = 0.1,
               stackdir = "center",dotsize = 1,
               alpha = 1) + #plot散点
  theme_bw() +
  labs(x = "", y = "", title = "mean_weight") +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))+
  geom_label(data = mean_w_si_log_label, aes(x=x,y=y,label=sprintf("%.1f", y)),
             label.size=NA,
             colour = "white",fill=alpha('grey80',0.8),size=4)
plot_mean_w_si_log


#age散点箱线图和前面的bmi一样的操作
n_pathways <- fn_SPIS$n_shared_pathways #获取age数据
n_pathways_label <- data.frame("x" = rep('class',3),
                                  "y" = c(median(na.omit(n_pathways)),
                                          quantile(na.omit(n_pathways), 0.25),
                                          quantile(na.omit(n_pathways), 0.75)))
plot_n_pathways <-
  fn_SPIS$n_shared_pathways %>% #提取数据构建数据框plot
  data.frame(class = "class", value = .) %>%
  ggplot(aes(x = class, y = value)) +
  geom_boxplot(outlier.shape = NA, width = 0.4) + #箱线图
  geom_dotplot(binaxis = "y",color = "#FDCD94",
               fill = "#FDCD94",binwidth = 0.18,
               stackdir = "center",dotsize = 2,
               alpha = 1) + #plot散点
  theme_bw() +
  labs(x = "", y = "", title = "pathways number") +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))+
  geom_label(data = n_pathways_label, aes(x=x,y=y,label=sprintf("%.1f", y)),
             label.size=NA,
             colour = "white",fill=alpha('grey80',0.8),size=4)
plot_n_pathways

library(patchwork)

p_all <- plot_SPIS_log+plot_mean_w_si_log+plot_n_pathways
print(p_all)

ggsave(filename = "SPIS_results_distribution_boxplot.pdf",
       p_all, width = 9, height = 7)

library(circlize)

# 画多轨道环形图
fn_SPIS <- data.frame(factors = fn_SPIS$rank,x = 1,y = 1,fn_SPIS,stringsAsFactors = TRUE) %>%
  dplyr::arrange(desc(SPIS)) %>%
  dplyr::mutate(factors = factor(factors, levels = factors))

# 1. 打开 PDF 设备
pdf("SPIS_results_distribution_V2.pdf", width = 8, height = 8)

#circle 布局
circos.clear()
circos.par("track.height" = 0.25,
start.degree = 90,
clock.wise = TRUE,
gap.after = c(rep(0, nrow(fn_SPIS) - 1), 90),
cell.padding = c(0, 0, 0, 0),
circle.margin = c(0.1, 0.1, 0.1, 0.1))

#初始化Circos 图
circos.initialize(factors = fn_SPIS$rank,
                  x =fn_SPIS$x,
                  xlim = c(0.5, 1.5))

temp_value <- fn_SPIS$SPIS_log

circos.track(
  factors = fn_SPIS$factors,
  x = fn_SPIS$x,
  y = temp_value,
  ylim = c(-8,0),
  bg.border = NA,
  track.height = 0.25,
  
  #前面内容都是对轨道的
  
  panel.fun = function(x, y) {
    
    name = get.cell.meta.data("sector.index")
    i = get.cell.meta.data("sector.numeric.index")
    xlim = get.cell.meta.data("xlim")
    ylim = get.cell.meta.data("ylim")
    
    # 只画底边：y = ylim[1] 处的圆弧
    # 用较多的点让圆弧平滑
    xx = seq(xlim[1], xlim[2], length.out = 100)
    circos.lines(
      x = xx,
      y = rep(ylim[1], length(xx)),
      col = "black",
      lwd = 1
    )
    
    circos.yaxis(
      side = "left",
      at = c(-8,-6,-4,-2,0),
      sector.index = get.all.sector.index()[1],
      labels.cex = 0.4,
      labels.niceFacing = FALSE)
    
    circos.lines(
      x = mean(xlim, na.rm = TRUE),
      y =  temp_value[i],
      pch = 16,
      cex = 8,
      type = "h",
      col = "#b6b3d6",
      lwd = 2)
    
    circos.points(#绘制点
      x = mean(xlim),
      y =  temp_value[i],
      pch = 16,
      cex = 0.8,
      col = "#b6b3d6"
    )
  })

temp_value <- fn_SPIS$mean_w_si_log

circos.track(
  factors = fn_SPIS$factors,
  x = fn_SPIS$x,
  y = temp_value,
  ylim = c(-4,0),
  bg.border = NA,
  # bg.col = NA,
  track.height = 0.25,
  panel.fun = function(x, y) {
    name = get.cell.meta.data("sector.index")
    i = get.cell.meta.data("sector.numeric.index")
    xlim = get.cell.meta.data("xlim")
    ylim = get.cell.meta.data("ylim")
    
    # 只画底边：y = ylim[1] 处的圆弧
    # 用较多的点让圆弧平滑
    xx = seq(xlim[1], xlim[2], length.out = 100)
    circos.lines(
      x = xx,
      y = rep(ylim[1], length(xx)),
      col = "black",
      lwd = 1
    )
    
    circos.yaxis(
      side = "left",
      at = c(-4,-2,0),
      sector.index = get.all.sector.index()[1],
      labels.cex = 0.4,
      labels.niceFacing = FALSE)
    
    circos.lines(
      x = mean(xlim, na.rm = TRUE),
      y = temp_value[i],
      pch = 16,
      cex = 8,
      type = "h",
      col = "#F1837A",
      lwd = 2
      )
    
    circos.points(
      x = mean(xlim),
      y = temp_value[i],
      pch = 16,
      cex = 0.8,
      col = "#F1837A"
      )
    })

# 假设你要展示的连续型变量是 df$ContinuousVar
temp_value <- fn_SPIS$n_shared_pathways

# 创建颜色映射函数
# 方法1: 使用 colorRamp2 (推荐)
library(circlize)
col_fun <- colorRamp2(
  breaks = c(min(temp_value, na.rm = TRUE), 
             median(temp_value, na.rm = TRUE), 
             max(temp_value, na.rm = TRUE)),
  colors = c("#0000FF", "#FFFFFF", "#FF0000")  # 蓝-白-红
)

# 方法3: 使用 RColorBrewer
#library(RColorBrewer)
#col_fun <- colorRamp2(
#  breaks = seq(min(temp_value), max(temp_value), length.out = 9),
#  colors = brewer.pal(9, "YlOrRd")
#)

circos.track(
  factors = fn_SPIS$factors,
  x = fn_SPIS$x,
  y = fn_SPIS$y,
  ylim = c(0, 1),
  bg.border = "black",
  track.height = 0.1,
  
  panel.fun = function(x, y) {
    name = get.cell.meta.data("sector.index")
    i = get.cell.meta.data("sector.numeric.index")
    xlim = get.cell.meta.data("xlim")
    ylim = get.cell.meta.data("ylim")
    
    # 根据数值获取对应颜色
    fill_color <- col_fun(temp_value[i])
    
    # 统一设置alpha=0.7
    fill_color <- adjustcolor(fill_color, alpha.f = 0.7)
    
    # 绘制矩形
    circos.rect(
      xleft = xlim[1],
      ybottom = ylim[1],
      xright = xlim[2],
      ytop = ylim[2],
      col = fill_color,
      border = "black",
      lwd = 0.5
    )
  }
)

# 3. 关闭设备，保存文件
dev.off()



###—————————————————————————————————###
######路径权重累积，综合间接影响力得分######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(dplyr)

indirect_influence <- read.csv("indirect_influence_to_Fn_fast.csv")

#mediators <- read.csv("key_mediators_to_Fn_fast.csv")

#influence_mediators <- merge(indirect_influence, mediators, by.x = "source", by.y = "mediator")

# species_influence_mediators <- influence_mediators[influence_mediators$type.x == "species", ]

# 按 total_influence 从大到小排序
# species_influence_mediators <- species_influence_mediators %>% 
#   arrange(desc(total_influence))  # desc = 降序

species_indirect_influence <- indirect_influence[indirect_influence$type == "species", ]

# 按6个区间分类，结果直接存入 category 列
species_indirect_influence$category <- cut(
  species_indirect_influence$total_influence,
  breaks = c(0.001, 0.01, 0.1, 1, 10, 100, Inf),  # 6个区间边界
  labels = c("0.001-0.01", "0.01-0.1", "0.1-1", "1-10", "10-100", ">100"),  # 对应标签
  include.lowest = TRUE,  # 包含最小值
  right = FALSE           # 左闭右开，符合你的区间定义
)

library(ggraph)
library(igraph)
library(tidyr)

# 1. 找出需要显示的物种
top10_species <- species_indirect_influence %>%
  arrange(desc(total_influence)) %>%
  head(10) %>%
  pull(source)

special_species <- "s__Intestinimonas_butyriciproducens"

# 需要显示标签的物种列表
species_to_label <- unique(c(top10_species, special_species))

# 创建层级结构
# 添加根节点
edges <- species_indirect_influence %>%
  select(from = category, to = source)

# 添加根到category的边
root_edges <- data.frame(
  from = "root",
  to = unique(species_indirect_influence$category)
)

edges <- rbind(root_edges, edges)

# 创建节点数据
vertices <- data.frame(
  name = c("root", 
           ">100","10-100","1-10","0.1-1","0.01-0.1","0.001-0.01",
           species_indirect_influence$source),
  value = c(0,
            rep(0, length(unique(species_indirect_influence$category))),
            species_indirect_influence$total_influence),
  category = c("root",
               unique(species_indirect_influence$category),
               species_indirect_influence$category)
)

# 添加标签列（只有需要显示的物种才有标签）
vertices$label <- ifelse(vertices$name %in% species_to_label, 
                         vertices$name, 
                         "")

# 创建图对象
graph <- graph_from_data_frame(edges, vertices = vertices)

# 5. 绘制圆形打包图
circlepack <- ggraph(graph, layout = 'circlepack', weight = value) + 
  geom_node_circle(aes(fill = category, color = "black"), 
                   size = 0.5, 
                   alpha = 0.5) +
  geom_node_text(aes(label = label),
                 size = 2.5,
                 color = "black",
                 fontface = "bold") +
  theme_void() +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
  labs(title = "Species Indirect Influence - Circle Packing")
circlepack

ggsave(filename = "species_indirect_influence_circlepack.pdf",
       circlepack, width = 8, height = 7)



###—————————————————————————————————###
######路径权重累积，permutation随机网络检验结果作图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

permutation_result <- read.csv("Path_weight_accumulation_permutation/random_networks_metrics.csv")

real_result <- read.csv("Path_weight_accumulation_permutation/permutation_test_results.csv",row.names = 1)

library(ggplot2)
library(tidyr)
library(dplyr)

# 需要绘制的列名
metrics <- c("mean_influence", "median_influence", "max_influence", 
             "total_influence", "std_influence","q75_influence", 
              "q95_influence", "sum_top10", "sum_top20")

# 方法3：使用facet_wrap（所有图在一个画布上）
# 先将数据转换为长格式
permutation_long <- permutation_result %>%
  select(all_of(metrics)) %>%
  pivot_longer(cols = everything(), 
               names_to = "metric", 
               values_to = "value")

# 准备真实值数据
real_long <- data.frame(
  metric = rownames(real_result),
  real_value = real_result$real_value
) %>%
  filter(metric %in% metrics)

# 绘制
p <- ggplot(permutation_long, aes(x = "", y = value)) +
  geom_boxplot(fill = "#F2D5B9", color = "black", alpha = 0.7) +
  geom_point(data = real_long, 
             aes(x = "", y = real_value),
             shape = 8, color = "gold", size = 3, stroke = 1.5) +
  facet_wrap(~ metric, scales = "free_y", ncol = 9) +
  labs(x = "", y = "Value") +
  theme_bw() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = 10, face = "bold"),
        panel.grid = element_blank())
print(p)

ggsave(filename = "Path_weight_accumulation_permutation/permutation_real_comparison.boxplot.pdf",
       p,width = 10, height = 3)



###—————————————————————————————————###
######重启随机游走(RWR)算法######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

# 画RWR分数的物种和通路的小提琴图
rwr <- read.csv("rwr_scores_full.csv")

rwr$rwr_log <- log10(rwr$rwr_score)


# 加载必要的包
library(ggplot2)
library(ggpubr)  # 用于添加显著性标记

library(ggplot2)

pviolin <- ggplot(rwr ,aes(x =node_type, y = rwr_log)) +
  geom_violin(trim = TRUE,           # 修剪尾部
              scale = "width",         # 宽度标准化
              alpha = 0.7,
              fill = "#F2D5B9",
              color = "#F2D5B9") +
  geom_boxplot(width = 0.2, 
               fill = "#E1B290", 
               color = "#F2D5B9",
               outlier.shape = NA,
               alpha = 0.7) +
  #scale_fill_manual(values = c("#E69F00", "#56B4E9")) +
  stat_compare_means(method = "wilcox.test",  # 或 "t.test"
                     label = "p.signif") +  # 显示显著性符号 *, **, ***
  theme_bw() +
  labs(title = "RWR Score Distribution by Node Type",
       x = "Node Type", 
       y = "RWR Score") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
pviolin


ggsave(filename = "rwr_species_pathway_violin.pdf", pviolin)


# 突出小提琴图中rwr较高且离群的物种，曼哈顿图

rwr <- read.csv("rwr_scores_full.csv")

rwr_species <- rwr[rwr$node_type == "species", ]

taxonomy <- read.csv("../09_filter_abundance_data(include_adenoma)_1204/bac+fun_species_filter_1204.csv") 

library(tidyverse)

# 假设你的数据框叫 df，列名是 X.OTU.ID
taxonomy <- taxonomy %>%
  mutate(
    # 提取门水平 p__xxx
    phylum = str_extract(X.OTU.ID, "p__([^|]+)"),
    #phylum = str_remove(phylum, "p__"),  # 去掉前缀
    
    # 提取种水平 s__xxx
    species = str_extract(X.OTU.ID, "s__([^|]+)"),
    #species = str_remove(species, "s__")
  )

rwr_species_phylum <- merge(rwr_species, taxonomy,by.x = "node",by.y = "species")

library(ggplot2)
library(dplyr)
library(ggrepel)  # 用于更好的标签显示

# 只保留p__Ascomycota、p__Bacteroidetes、p__Basidiomycota、p__Firmicutes、p__Proteobacteria五个门作为横坐标，剩下的门rwr显著的高的物种数小于等于2，直接将他们合并为others

keep_phyla <- c("p__Ascomycota",
                "p__Bacteroidetes",
                "p__Basidiomycota",
                "p__Firmicutes",
                "p__Proteobacteria")

rwr_species_phylum$phylum[!rwr_species_phylum$phylum %in% keep_phyla] <- "others"


# 设置每个点的颜色
rwr_species_phylum <- rwr_species_phylum %>%
  arrange(desc(phylum)) %>%
  mutate(
    phylum_num = as.numeric(factor(phylum)),
    color_group = ifelse(rwr_score > 0.0005, phylum, "Below threshold"),
    # 标记目标点
    is_target = node == "s__Intestinimonas_butyriciproducens"
  )

# 计算每个phylum的中心位置
phylum_info <- rwr_species_phylum %>%
  group_by(phylum) %>%
  summarise(
    center = mean(phylum_num),
    min_pos = min(phylum_num),
    max_pos = max(phylum_num)
  ) %>%
  mutate(odd = row_number() %% 2 == 1)

# 设置颜色
phylum_list <- unique(rwr_species_phylum$phylum)
phylum_colors <- setNames(
  rainbow(length(phylum_list)), 
  phylum_list
)

phylum_colors <- c("p__Proteobacteria" = "#71a682",
                   "p__Firmicutes" = "#81989b",
                   "p__Basidiomycota" = "#d19246",
                   "p__Bacteroidetes" = "#b5af8b",
                   "p__Ascomycota" = "#7ea4b6",
                   "others" = "#4a4f7e")

all_colors <- c(phylum_colors, "Below threshold" = "grey80")

# 提取目标点
target_point <- rwr_species_phylum %>%
  filter(node == "s__Intestinimonas_butyriciproducens")

# 绘图
species_rwr <- ggplot(rwr_species_phylum, aes(x = phylum_num, y = rwr_score)) +
  # 添加背景色
  geom_rect(data = phylum_info, 
            aes(xmin = min_pos - 0.5, xmax = max_pos + 0.5,
                ymin = -Inf, ymax = Inf, fill = odd),
            alpha = 0.1, inherit.aes = FALSE) +
  scale_fill_manual(values = c("TRUE" = "grey90", "FALSE" = "white"), guide = "none") +
  # 添加点
  geom_point(aes(color = color_group), 
             position = position_jitter(width = 0.4, height = 0), # 水平轻微抖动，避免重叠
             size = 2, alpha = 0.8) +
  scale_color_manual(values = all_colors) +
  # 高亮目标点
  geom_point(data = target_point, 
             aes(x = phylum_num, y = rwr_score),
             color = "red", size = 2, shape = 21, fill = "red") +
  # 添加文本标签（使用ggrepel避免重叠）
  geom_text_repel(data = target_point,
                  aes(x = phylum_num, y = rwr_score, 
                      label = "s__Intestinimonas_butyriciproducens"),
                  box.padding = 1,
                  point.padding = 0.5,
                  arrow = arrow(length = unit(0.02, "npc")),
                  size = 4,
                  fontface = "italic",
                  color = "black") +
  # 阈值线
  geom_hline(yintercept = 0.0005, linetype = "dashed", color = "red", linewidth = 0.5) +
  # 坐标轴和标签
  scale_x_continuous(
    breaks = phylum_info$center,
    labels = phylum_info$phylum
  ) +
  labs(
    x = "Phylum",
    y = "RWR Score",
    color = "",
    title = "Manhattan Plot of RWR Scores"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10))
species_rwr

ggsave(filename = "species_rwr_manhattan.pdf", 
       species_rwr,width = 7.5, height = 7)



###—————————————————————————————————###
######重启随机游走(RWR)算法+路径权重累积，用pathway的中介频率(frequency)、RWR score和Total_influence######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

rwr <- read.csv("rwr_scores_full.csv")

rwr_pathway <- rwr[rwr$node_type == "pathway", ]

indirect_influence <- read.csv("indirect_influence_to_Fn_fast.csv")

pathway_indirect_influence <- indirect_influence[indirect_influence$type == "pathway", ]

mediators <- read.csv("key_mediators_to_Fn_fast.csv")

mediators_pathway <- mediators[mediators$type == "pathway", ]

pathway_rwr_indirect_influence <- merge(rwr_pathway, pathway_indirect_influence, by.x = "node", by.y = "source")

pathway_rwr_indirect_influence_mediators <- merge(pathway_rwr_indirect_influence, mediators_pathway, by.x = "node", by.y = "mediator")

library(ggplot2)
library(viridis)

# 使用viridis配色方案（更专业）
library(viridis)
p_pathway <- ggplot(pathway_rwr_indirect_influence_mediators, 
       aes(x = total_influence , y = rwr_score, color =frequency)) +  # 添加 direction = -1,反转viridis调色板的颜色顺序
  geom_point(alpha = 0.7,size = 3) +
  scale_color_viridis(option = "plasma", direction = -1,alpha = 0.7) +
  labs(title = "Pathway RWR Indirect Influence Mediators",
       x = "Total Influence",
       y = "RWR Score",
       color = "Frequency") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
p_pathway

ggsave(filename = "Pathway_RWR_Indirect_Influence_Mediators.pdf", 
       p_pathway,width = 8, height = 7)



###—————————————————————————————————###
######嵌入增强的路径分析，找出并展现方向最相近的物种######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(ggplot2)
library(ggrepel)

embeddings <- read.csv("embeddings.csv",row.names = 1)

# 将物种点提取出来
# 从 embeddings$X 中提取包含 s__ 的所有行
species_embeddings <- embeddings[grepl("s__", rownames(embeddings)), ]

# 方法3: 使用UMAP降维
library(umap)
set.seed(123)
umap_result <- umap(species_embeddings)

umap_scores <- data.frame(
  UMAP1 = umap_result$layout[, 1],
  UMAP2 = umap_result$layout[, 2],
  species = rownames(species_embeddings)
)

# 找出与目标物种方向最相近的物种
target_species <- "s__Fusobacterium_nucleatum"

# 获取目标物种的原始embedding向量
target_vector <- species_embeddings[target_species, ]

# 计算所有物种与目标物种的余弦相似度
cosine_similarity <- function(x, y) {
  sum(x * y) / (sqrt(sum(x^2)) * sqrt(sum(y^2)))
}

similarities <- apply(species_embeddings, 1, function(row) {
  cosine_similarity(row, target_vector)
})

# 排序并获取最相似的物种（排除自己）
similarities_sorted <- sort(similarities, decreasing = TRUE)
top_similar <- names(similarities_sorted)[2:11]  # 排除自己，取前10个

print("与目标物种方向最相近的10个物种：")
print(data.frame(
  Species = top_similar,
  Similarity = similarities_sorted[2:11]
))

#——————————————————标记物种类别——————————————————
umap_scores$category <- "Other"
umap_scores$category[umap_scores$species == target_species] <- "Target"
umap_scores$category[umap_scores$species %in% top_similar] <- "Similar"

# 设置颜色
umap_scores$color <- ifelse(umap_scores$category == "Target", "blue",
                            ifelse(umap_scores$category == "Similar", "red", "gray"))

# 设置大小
umap_scores$size <- ifelse(umap_scores$category == "Target", 5,
                           ifelse(umap_scores$category == "Similar", 4, 2))

# 设置透明度
umap_scores$alpha <- ifelse(umap_scores$category == "Other", 0.3, 0.8)

# 只标记目标物种和相似物种的名称
umap_scores$label <- ifelse(umap_scores$category %in% c("Target", "Similar"),
                            umap_scores$species, "")

# 只为需要标记的物种创建标签数据框
label_data <- umap_scores[umap_scores$category %in% c("Target", "Similar"), ]

#——————————————————绘制biplot——————————————————
p_similar <- ggplot(umap_scores, aes(x = UMAP1, y = UMAP2)) +
  # 画所有物种的箭头（浅色）
  geom_segment(data = umap_scores[umap_scores$category == "Other", ],
               aes(x = 0, y = 0, xend = UMAP1, yend = UMAP2),
               arrow = arrow(length = unit(0.15, "cm")),
               alpha = 0.3, color = "gray70") +
  # 画相似物种的箭头（红色）
  geom_segment(data = umap_scores[umap_scores$category == "Similar", ],
               aes(x = 0, y = 0, xend = UMAP1, yend = UMAP2),
               arrow = arrow(length = unit(0.2, "cm")),
               alpha = 0.7, color = "#fc757b", size = 0.8) +
  # 画目标物种的箭头（蓝色）
  geom_segment(data = umap_scores[umap_scores$category == "Target", ],
               aes(x = 0, y = 0, xend = UMAP1, yend = UMAP2),
               arrow = arrow(length = unit(0.25, "cm")),
               alpha = 0.7, color = "#3c9bc9", size = 1) +
  # 添加标签 - 使用单独的数据框
  geom_text_repel(data = label_data,
                  aes(x = UMAP1, y = UMAP2, label = species),
                  size = 4,
                  max.overlaps = Inf,  # 允许所有标签显示
                  box.padding = 1,
                  point.padding = 0.5,
                  segment.color = "black",
                  segment.size = 0.5,
                  min.segment.length = 0,  # 显示所有连接线
                  force = 2,  # 增加排斥力
                  fontface = "bold",
                  bg.color = "white",  # 白色背景
                  bg.r = 0.15) +  # 背景圆角
  labs(title = "UMAP Biplot: Species Similar to Fusobacterium nucleatum",
       subtitle = "Blue = Target species | Red = 10 most similar species",
       x = "UMAP 1",
       y = "UMAP 2") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
p_similar

#ggsave(filename = "embeddings_umap_cosine_similarity_top10.pdf",
       #p_similar, width = 7, height = 7)

#————————————————以下是画图的代码——————————————————#
X <- as.matrix(species_embeddings)

# 1. 单位化
U <- X / sqrt(rowSums(X^2))
u_t <- U[target_species, ]

# 2. 余弦相似度
cos_sim <- as.numeric(U %*% u_t)
names(cos_sim) <- rownames(U)

# 3. 垂直于目标方向的残差,用于决定上下位置
resid <- U - outer(cos_sim, u_t)
pc <- prcomp(resid[rownames(resid) != target_species, ], center = FALSE)
side <- as.numeric(resid %*% pc$rotation[, 1])
sign_y <- ifelse(side >= 0, 1, -1)

angle_df <- data.frame(
  species = rownames(U),
  cos_sim = cos_sim,
  angle   = acos(pmin(pmax(cos_sim, -1), 1)) * 180 / pi,
  x = cos_sim,
  y = sign_y * sqrt(pmax(0, 1 - cos_sim^2))
)
angle_df$category <- "Other"
angle_df$category[angle_df$species == target_species] <- "Target"
angle_df$category[angle_df$species %in% top_similar]  <- "Similar"

# 单位圆
circle <- data.frame(t = seq(0, 2*pi, length.out = 500))
circle$x <- cos(circle$t); circle$y <- sin(circle$t)

p_angle <- ggplot() +
  geom_path(data = circle, aes(x, y), color = "grey80") +
  geom_hline(yintercept = 0, color = "grey90") +
  geom_vline(xintercept = 0, color = "grey90") +
  # 其他物种
  geom_segment(data = subset(angle_df, category == "Other"),
               aes(x = 0, y = 0, xend = x, yend = y, color = cos_sim),
               arrow = arrow(length = unit(0.12, "cm")), alpha = 0.5) +
  # 相似物种
  geom_segment(data = subset(angle_df, category == "Similar"),
               aes(x = 0, y = 0, xend = x, yend = y, color = cos_sim),
               arrow = arrow(length = unit(0.2, "cm")), linewidth = 0.9) +
  # 目标物种
  geom_segment(data = subset(angle_df, category == "Target"),
               aes(x = 0, y = 0, xend = x, yend = y),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "#3c9bc9", linewidth = 0.9) +
  geom_text_repel(data = subset(angle_df, category != "Other"),
                  aes(x = x, y = y,
                      label = ifelse(category == "Target", species,
                                     sprintf("%s\n(cos=%.2f)", species, cos_sim))),
                  size = 3.5, fontface = "bold", max.overlaps = Inf,
                  box.padding = 0.6, min.segment.length = 0,
                  bg.color = NA, bg.r = 0.15) +
  scale_color_gradient(low = "grey70", high = "#fc757b", name = "Cosine\nsimilarity") +
  coord_fixed() +
  labs(title = "Cosine similarity to Fusobacterium nucleatum",
       subtitle = "Angle between an arrow and the blue arrow = arccos(cosine similarity)",
       x = "Cosine similarity with target (x = cos θ)", y = "") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_angle

ggsave(filename = "embeddings_umap_cosine_similarity_top10_V2.pdf",
       p_angle, width = 7, height = 7)



res_pca <- prcomp(resid[rownames(resid) != target_species, ], center = FALSE)
res_xy <- as.matrix(resid) %*% res_pca$rotation[, 1:2]
theta <- atan2(res_xy[, 2], res_xy[, 1])

radar_df <- data.frame(
  species = rownames(U),
  cos_sim = cos_sim,
  r = 1 - cos_sim,
  theta = theta
)
radar_df$x <- radar_df$r * cos(radar_df$theta)
radar_df$y <- radar_df$r * sin(radar_df$theta)
radar_df$category <- angle_df$category
radar_df <- subset(radar_df, species != target_species)

# 同心圆:对应余弦相似度 0.9, 0.8, ...
rings <- do.call(rbind, lapply(c(0.1, 0.2, 0.3, 0.5, 0.7, 1), function(r) {
  data.frame(r = r, x = r*cos(seq(0, 2*pi, length.out = 300)),
             y = r*sin(seq(0, 2*pi, length.out = 300)))
}))
ring_lab <- data.frame(x = c(0.1, 0.2, 0.3, 0.5, 0.7, 1), y = 0,
                       lab = paste0("cos=", 1 - c(0.1, 0.2, 0.3, 0.5, 0.7, 1)))

p_radar <- ggplot() +
  geom_path(data = rings, aes(x, y, group = r), color = "grey85", linetype = "dashed") +
  geom_text(data = ring_lab, aes(x, y, label = lab), size = 3, color = "grey50", vjust = -0.5) +
  geom_segment(data = subset(radar_df, category == "Other"),
               aes(x = 0, y = 0, xend = x, yend = y), color = "grey80", alpha = 0.4) +
  geom_segment(data = subset(radar_df, category == "Similar"),
               aes(x = 0, y = 0, xend = x, yend = y), color = "#fc757b", linewidth = 0.8) +
  geom_point(data = radar_df, aes(x, y, color = cos_sim,
                                  size = category), alpha = 0.85) +
  geom_point(aes(x = 0, y = 0), color = "blue", size = 6) +
  geom_text_repel(data = subset(radar_df, category == "Similar"),
                  aes(x, y, label = sprintf("%s (%.2f)", species, cos_sim)),
                  size = 3.5, fontface = "bold", max.overlaps = Inf,
                  min.segment.length = 0, bg.color = "white") +
  annotate("text", x = 0, y = -0.04, label = "F. nucleatum", color = "blue",
           fontface = "bold", vjust = 1) +
  scale_size_manual(values = c(Other = 1.5, Similar = 3.5)) +
  scale_color_gradient(low = "grey70", high = "red", name = "Cosine\nsimilarity") +
  coord_fixed() + theme_void() +
  labs(title = "Species distance to F. nucleatum (radius = 1 - cosine similarity)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
p_radar





###—————————————————————————————————###
######嵌入增强的路径分析，16/32/64/128维cos得分的分布密度图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

embeddings_16 <- read.csv("Embedding_Sensitivity/results/embeddings_dim16.csv",row.names = 1)

embeddings_32 <- read.csv("Embedding_Sensitivity/results/embeddings_dim32.csv",row.names = 1)

embeddings_64 <- read.csv("Embedding_Sensitivity/results/embeddings_dim64.csv",row.names = 1)

embeddings_128 <- read.csv("Embedding_Sensitivity/results/embeddings_dim128.csv",row.names = 1)

set.seed(123)

library(lsa)

# 计算余弦相似度
fusobacterium_vec_16 <- as.numeric(embeddings_16["s__Fusobacterium_nucleatum", ])
similarities_16 <- apply(embeddings_16, 1, function(row) {
  cosine(fusobacterium_vec_16, as.numeric(row))
})

fusobacterium_vec_32 <- as.numeric(embeddings_32["s__Fusobacterium_nucleatum", ])
similarities_32 <- apply(embeddings_32, 1, function(row) {
  cosine(fusobacterium_vec_32, as.numeric(row))
})

fusobacterium_vec_64 <- as.numeric(embeddings_64["s__Fusobacterium_nucleatum", ])
similarities_64 <- apply(embeddings_64, 1, function(row) {
  cosine(fusobacterium_vec_64, as.numeric(row))
})

fusobacterium_vec_128 <- as.numeric(embeddings_128["s__Fusobacterium_nucleatum", ])
similarities_128 <- apply(embeddings_128, 1, function(row) {
  cosine(fusobacterium_vec_128, as.numeric(row))
})

library(tidyverse)

result_df_16 <- enframe(similarities_16, 
                     name = "Name", 
                     value = "Cosine_Similarity") %>%
  arrange(desc(Cosine_Similarity))

result_df_32 <- enframe(similarities_32, 
                        name = "Name", 
                        value = "Cosine_Similarity") %>%
  arrange(desc(Cosine_Similarity))

result_df_64 <- enframe(similarities_64, 
                        name = "Name", 
                        value = "Cosine_Similarity") %>%
  arrange(desc(Cosine_Similarity))

result_df_128 <- enframe(similarities_128, 
                        name = "Name", 
                        value = "Cosine_Similarity") %>%
  arrange(desc(Cosine_Similarity))

library(ggridges)
library(ggplot2)

# 合并数据框并添加分组标签
combined_data <- rbind(
  data.frame(Cosine_Similarity = result_df_16$Cosine_Similarity, 
             Group = "Dimension 16"),
  data.frame(Cosine_Similarity = result_df_32$Cosine_Similarity, 
             Group = "Dimension 32"),
  data.frame(Cosine_Similarity = result_df_64$Cosine_Similarity, 
             Group = "Dimension 64"),
  data.frame(Cosine_Similarity = result_df_128$Cosine_Similarity, 
             Group = "Dimension 128")
)

# 设置分组顺序
combined_data$Group <- factor(combined_data$Group, 
                              levels = c("Dimension 128", "Dimension 64", 
                                         "Dimension 32", "Dimension 16"))

combined_data <- combined_data[combined_data$Cosine_Similarity != 1,]

# 带渐变填充的山脊图
# 自定义颜色方案

p2 <- ggplot(combined_data, aes(x = Cosine_Similarity, y = Group, fill = stat(x))) +
  geom_density_ridges_gradient(alpha = 0.7, scale = 0.9,
                               quantile_lines = TRUE, 
                               quantiles = c(0.25, 0.5, 0.75)) +
  scale_fill_gradient(low = "#F3CCD8", high = "#62A9C8") +
  theme_bw() +
  labs(title = "Cosine Similarity Distribution Across Different Dimensions",
       x = "Cosine Similarity",
       y = "Dimension") +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        legend.position = "bottom",
        panel.grid = element_blank(),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p2)

ggsave(filename = "Embedding_Sensitivity/figures/four_dimensions_score_distribution.pdf",
       p2,width = 7,height = 7)



###—————————————————————————————————###
######嵌入增强的路径分析，16/32/64/128维结果的spearman相关性热图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

spearman <- read.csv("Embedding_Sensitivity/results/ranking_consistency.csv")

library(ggplot2)
library(reshape2)

# 创建完整的矩阵
dims <- c(16, 32, 64, 128)
n <- length(dims)

# 初始化相关系数矩阵和p值矩阵
corr_matrix <- matrix(NA, n, n)
p_matrix <- matrix(NA, n, n)
rownames(corr_matrix) <- colnames(corr_matrix) <- dims
rownames(p_matrix) <- colnames(p_matrix) <- dims

# 对角线设为1（自相关）
diag(corr_matrix) <- 1
diag(p_matrix) <- 0

# 填充数据（上三角和下三角对称）
for(i in 1:nrow(spearman)) {
  row_idx <- which(dims == spearman$dim1[i])
  col_idx <- which(dims == spearman$dim2[i])
  
  corr_matrix[row_idx, col_idx] <- spearman$spearman_corr[i]
  corr_matrix[col_idx, row_idx] <- spearman$spearman_corr[i]  # 对称
  
  p_matrix[row_idx, col_idx] <- spearman$spearman_p[i]
  p_matrix[col_idx, row_idx] <- spearman$spearman_p[i]  # 对称
}

# 转换为长格式
corr_long <- melt(corr_matrix)
p_long <- melt(p_matrix)
colnames(corr_long) <- c("Var1", "Var2", "correlation")
colnames(p_long) <- c("Var1", "Var2", "pvalue")

# 合并数据
plot_data <- merge(corr_long, p_long)

# 添加显著性标记
plot_data$significance <- ifelse(plot_data$pvalue < 0.001, "***",
                                 ifelse(plot_data$pvalue < 0.01, "**",
                                        ifelse(plot_data$pvalue < 0.05, "*", "")))

# 绘制热图
p <- ggplot(plot_data, aes(x = factor(Var1), y = factor(Var2), fill = correlation)) +
  geom_tile(color = "white", size = 1, alpha = 0.7) +
  geom_text(aes(label = sprintf("%.2f\n%s", correlation, significance)), 
            size = 4, color = "black") +
  scale_fill_gradient(low = "#cae5f8", high = "#e286af", 
                       name = "Spearman\nCorrelation") +
  theme_minimal() +
  labs(x = "Dimension", y = "Dimension", 
       title = "Spearman Correlation Heatmap") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +
  coord_fixed()
print(p)

ggsave(filename = "Embedding_Sensitivity/figures/four_dimensions_spearman_heatmap.pdf",
       p, width = 7,height = 7)






###—————————————————————————————————###
######四种网络方法综合评分, PCA确定每种方法的权重，这个方法不好,不用了######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

#加载包
library(dplyr)

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

s1_s2 <- full_join(s1,s2,by = c("species" = "source"))
s1_s2_s3 <- full_join(s1_s2,s3,by = c("species" = "node"))
s1_s2_s3_s4 <- full_join(s1_s2_s3,s4,by = "species")

# 将s1和s2的没有结果的物种补齐数值0，表示无贡献
s1_s2_s3_s4$SPIS[is.na(s1_s2_s3_s4$SPIS)] <- 0
s1_s2_s3_s4$total_influence[is.na(s1_s2_s3_s4$total_influence)] <- 0


# 将标准化后的结果存回原列
s1_s2_s3_s4$SPIS_zscore <- as.vector(scale(s1_s2_s3_s4$SPIS))
s1_s2_s3_s4$total_influence_zscore <- as.vector(scale(s1_s2_s3_s4$total_influence))
s1_s2_s3_s4$rwr_score_zscore <- as.vector(scale(s1_s2_s3_s4$rwr_score))
s1_s2_s3_s4$similarity_zscore <- as.vector(scale(s1_s2_s3_s4$similarity_to_FN))

# 给整合的数据框一个行名
rownames(s1_s2_s3_s4) <- s1_s2_s3_s4$species

# 首先合并四个评分到一个数据框
scores <- data.frame(
  SPIS = s1_s2_s3_s4$SPIS_zscore,
  Total_Influence = s1_s2_s3_s4$total_influence_zscore,
  RWR = s1_s2_s3_s4$rwr_score_zscore,
  Similarity = s1_s2_s3_s4$similarity_zscore
)

rownames(scores) <- rownames(s1_s2_s3_s4)

# 方法5: 使用psych包，计算4个方法之间的相关性
library(Hmisc)
spearman_result <- rcorr(as.matrix(scores), type = "spearman")
print(spearman_result$r)  # 相关系数
print(spearman_result$P)  # p值

# 用主成分分析 (PCA) 计算每种方法的信息贡献
# 加载必要的包
library(ggplot2)
library(factoextra)  # 用于PCA可视化

# 假设你的数据框名为 scores
# scores 行名是物种名，列是四种网络方法

# 1. 执行PCA分析
pca_result <- prcomp(scores, scale. = FALSE)  # 已经标准化，不需要再scale
# 如果数据未标准化，使用 scale. = TRUE

# 2. 查看PCA结果摘要
summary(pca_result)

# 3. 提取每个主成分的方差解释率
variance_explained <- summary(pca_result)$importance
print(variance_explained)

# 4. 查看载荷矩阵（各方法在主成分上的贡献）
loadings <- pca_result$rotation
print(loadings)

# 5. 计算每种方法的信息贡献
# 方法1：基于第一主成分的绝对载荷值,PC1方差贡献率为30%，不能用这种方法
# 不要灰心！PC1 只有 30% 反而为你提供了一个绝佳的文章亮点！你完全可以在文章里写：“相关性分析和 PCA 结果表明，SPIS、PWA、RWR 和 EPA 提取的网络特征几乎是正交的（即互不重叠）。这证明了我们的四种方法从完全不同的维度（局部拓扑、全局游走、隐式空间）捕捉了物种对 Fn 的影响力，具有极强的信息互补性 (High Complementarity)。”
pc1_contribution <- abs(loadings[, 1]) / sum(abs(loadings[, 1])) * 100
print("各方法在PC1上的贡献 (%):")
print(pc1_contribution)

# 方法2：基于所有主成分的加权贡献
# 使用方差解释率作为权重
variance_prop <- variance_explained[2, ]  # 提取方差解释比例
weighted_contribution <- matrix(0, nrow = ncol(scores), ncol = 1)
rownames(weighted_contribution) <- colnames(scores)

for(i in 1:ncol(scores)) {
  weighted_contribution[i] <- sum(loadings[i, ]^2 * variance_prop)
}
weighted_contribution <- weighted_contribution / sum(weighted_contribution) * 100
print("各方法的加权综合贡献 (%):")
print(weighted_contribution)

# 6. 可视化 - 碎石图
fviz_eig(pca_result, addlabels = TRUE, ylim = c(0, 100))

# 7. 可视化 - 变量贡献图（biplot）
fviz_pca_var(pca_result,
             col.var = "contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE)

# 8. 查看各方法对前两个主成分的贡献
contributions <- var_contrib <- fviz_contrib(pca_result, choice = "var", axes = 1)
print(contributions)

# 9. 创建详细的贡献表
contribution_table <- data.frame(
  Method = colnames(scores),
  PC1_Loading = loadings[, 1],
  PC1_Contribution = pc1_contribution,
  Weighted_Total_Contribution = as.vector(weighted_contribution),
  PC1_Variance_Explained = variance_explained[2, 1] * 100
)
print(contribution_table)

# 10. 导出结果
write.csv(contribution_table, "PCA_4methods_contributions_weight.csv", row.names = FALSE)

# 11. 如果想看具体物种的得分在主成分空间的分布
fviz_pca_ind(pca_result,
             col.ind = "cos2",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE)

# 根据PCA方法2得到的每个方法的权重计算综合评分
scores$integrated_score <- 25*scores$SPIS+25*scores$SPIS+25*scores$RWR+25*scores$Similarity

scores <- scores %>%
  arrange(desc(integrated_score))



###—————————————————————————————————###
######四种网络方法综合评分,基于所有主成分的加权综合得分 (CIS)######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

#加载包
library(dplyr)

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

s1_s2 <- full_join(s1,s2,by = c("species" = "source"))
s1_s2_s3 <- full_join(s1_s2,s3,by = c("species" = "node"))
s1_s2_s3_s4 <- full_join(s1_s2_s3,s4,by = "species")

# 将s1和s2的没有结果的物种补齐数值0，表示无贡献
s1_s2_s3_s4$SPIS[is.na(s1_s2_s3_s4$SPIS)] <- 0
s1_s2_s3_s4$total_influence[is.na(s1_s2_s3_s4$total_influence)] <- 0


# 将标准化后的结果存回原列
s1_s2_s3_s4$SPIS_zscore <- as.vector(scale(s1_s2_s3_s4$SPIS))
s1_s2_s3_s4$total_influence_zscore <- as.vector(scale(s1_s2_s3_s4$total_influence))
s1_s2_s3_s4$rwr_score_zscore <- as.vector(scale(s1_s2_s3_s4$rwr_score))
s1_s2_s3_s4$similarity_zscore <- as.vector(scale(s1_s2_s3_s4$similarity_to_FN))

# 给整合的数据框一个行名
rownames(s1_s2_s3_s4) <- s1_s2_s3_s4$species

# 首先合并四个评分到一个数据框
scores <- data.frame(
  SPIS = s1_s2_s3_s4$SPIS_zscore,
  Total_Influence = s1_s2_s3_s4$total_influence_zscore,
  RWR = s1_s2_s3_s4$rwr_score_zscore,
  Similarity = s1_s2_s3_s4$similarity_zscore
)

rownames(scores) <- rownames(s1_s2_s3_s4)

#write.csv(scores, file = "4methods_scores_zscore.csv")
scores <- read.csv("4methods_scores_zscore.csv", check.names = FALSE, row.names = 1)

# (1) 相关性分析 - 检查四个方法的一致性
library(corrplot)
cor_matrix <- cor(scores, use = "complete.obs")

# (2) KMO检验 - 评估是否适合做PCA
library(psych)
KMO(scores)  # KMO > 0.6 说明适合PCA

# (3) Bartlett球形检验
cortest.bartlett(cor_matrix, n = nrow(scores))
# p < 0.05 说明变量间有相关性，适合PCA


# 1. 执行PCA分析
pca_result <- prcomp(scores, scale. = FALSE)  # 已经标准化，不需要再scale

# (4) 碎石图 - 确定保留几个主成分
screeplot(pca_result, type = "lines", main = "Scree Plot")
abline(h = 1, col = "red", lty = 2)  # Kaiser准则：特征值>1

# 2. 查看PCA结果摘要
summary(pca_result)

# 3. 提取方差解释率（权重）
variance_explained <- summary(pca_result)$importance
print("方差解释率：")
print(variance_explained)

# 4. 查看载荷矩阵
loadings <- pca_result$rotation
print("载荷矩阵：")
print(loadings)

#——————————关键步骤：载荷方向校正——————————

# 5. 计算每个主成分的载荷值之和
loading_sums <- colSums(loadings)
print("各主成分载荷值之和：")
print(loading_sums)

# 6. 确定需要反转的主成分（载荷和为负）
flip_sign <- ifelse(loading_sums < 0, -1, 1)
print("主成分方向调整系数（-1表示需要反转）：")
print(flip_sign)

# 7. 提取每个物种在各主成分上的得分
pc_scores_original <- pca_result$x  # 原始得分
print("原始主成分得分矩阵（前几行）：")
print(head(pc_scores_original))

# 8. 应用方向校正（载荷和为负的主成分 × -1）
pc_scores_corrected <- sweep(pc_scores_original, 2, flip_sign, "*")
print("校正后主成分得分矩阵（前几行）：")
print(head(pc_scores_corrected))

# 显示哪些主成分被反转了
flipped_pcs <- names(flip_sign[flip_sign == -1])
if(length(flipped_pcs) > 0) {
  cat("\n已反转的主成分：", paste(flipped_pcs, collapse = ", "), "\n")
} else {
  cat("\n所有主成分方向均为正，无需反转\n")
}

#——————————计算综合得分——————————

# 9. 提取各主成分的方差贡献率（作为权重）
weights <- variance_explained[2, ]  # 第二行是 "Proportion of Variance"
print("各主成分的权重（方差贡献率）：")
print(weights)

# 10. 计算加权综合得分（使用校正后的得分）
# 公式：CIS = PC1校正得分 × weight1 + PC2校正得分 × weight2 + ...
CIS_raw <- as.vector(pc_scores_corrected %*% weights)  # 矩阵乘法
names(CIS_raw) <- rownames(scores)  # 保留物种名称

print("原始综合得分（前几个）：")
print(head(CIS_raw))


#——————————计算每个方法对CIS的贡献——————————

# 11. 计算每个原始方法对综合得分的贡献

# 方法1: 通过载荷矩阵计算每个方法的贡献权重
# 载荷矩阵的每一行代表一个原始变量（方法），每一列代表一个主成分
# 需要考虑：载荷值 × 主成分权重 × 方向校正系数

# 校正后的载荷矩阵
loadings_corrected <- sweep(loadings, 2, flip_sign, "*")
print("校正后的载荷矩阵：")
print(loadings_corrected)

# 计算每个方法的综合权重（载荷 × 主成分方差贡献率）
method_weights <- loadings_corrected %*% weights
print("每个方法对CIS的总体权重：")
print(method_weights)

# 方法2: 计算每个物种在每个方法上的具体贡献值
# 贡献 = 标准化得分 × 方法权重

# 为每个物种计算四个方法的贡献
contribution_matrix <- as.matrix(scores) %*% method_weights

# 创建详细的贡献数据框
method_contributions <- data.frame(
  species = rownames(scores),
  SPIS_contribution = scores$SPIS * method_weights["SPIS", ],
  TotalInfluence_contribution = scores$Total_Influence * method_weights["Total_Influence", ],
  RWR_contribution = scores$RWR * method_weights["RWR", ],
  Similarity_contribution = scores$Similarity * method_weights["Similarity", ],
  CIS_score = CIS_raw
)

# 验证：四个贡献之和应该等于CIS得分
method_contributions$sum_check <- rowSums(method_contributions[, 2:5])
method_contributions$difference <- method_contributions$CIS_score - method_contributions$sum_check

print("每个物种各方法的贡献（前10个）：")
print(head(method_contributions, 10))

# 检查计算是否正确（差异应该接近0）
print("贡献和与CIS得分的差异统计：")
print(summary(method_contributions$difference))

# 12. 计算每个方法的相对贡献百分比
method_contributions_pct <- data.frame(
  species = rownames(scores),
  SPIS_pct = abs(scores$SPIS * method_weights["SPIS", ]) / 
    rowSums(abs(scores) %*% abs(method_weights)) * 100,
  TotalInfluence_pct = abs(scores$Total_Influence * method_weights["Total_Influence", ]) / 
    rowSums(abs(scores) %*% abs(method_weights)) * 100,
  RWR_pct = abs(scores$RWR * method_weights["RWR", ]) / 
    rowSums(abs(scores) %*% abs(method_weights)) * 100,
  Similarity_pct = abs(scores$Similarity * method_weights["Similarity", ]) / 
    rowSums(abs(scores) %*% abs(method_weights)) * 100,
  CIS_score = CIS_raw
)

print("每个物种各方法的相对贡献百分比（前10个）：")
print(head(method_contributions_pct, 10))

# 13. 保存结果
write.csv(method_contributions, 
          file = "CIS_4methods_contributions_absolute.csv", 
          row.names = FALSE)

write.csv(method_contributions_pct, 
          file = "CIS_method_contributions_percentage.csv", 
          row.names = FALSE)


# 11. Min-Max归一化到 [0, 1]
CIS_normalized <- (CIS_raw - min(CIS_raw)) / (max(CIS_raw) - min(CIS_raw))

print("归一化后的 CIS 得分（前几个）：")
print(head(CIS_normalized))

# 12. 整理成数据框，方便查看和排序
CIS_df <- data.frame(
  Species = names(CIS_normalized),
  CIS_raw = CIS_raw,
  CIS = CIS_normalized
)

# 按 CIS 降序排列
CIS_df <- CIS_df[order(-CIS_df$CIS), ]

print("最终 CIS 得分排名：")
print(CIS_df)

# 13. 可选：保存结果
write.csv(CIS_df, "4methods_CIS_scores_corrected.csv", row.names = FALSE)

#——————————详细诊断信息——————————

# 14. 创建载荷诊断表
loading_diagnostics <- data.frame(
  PC = colnames(loadings),
  Loading_Sum = loading_sums,
  Direction = ifelse(flip_sign == -1, "反转", "保持"),
  Variance_Explained = paste0(round(weights * 100, 1), "%")
)

print("载荷诊断表：")
print(loading_diagnostics)

#——————————可视化部分——————————

# 16. 绘制主成分得分散点图（PC1 vs PC2）- 使用校正后的得分
library(ggrepel)

pc_df <- as.data.frame(pc_scores_corrected)
pc_df$Species <- rownames(scores)
pc_df$CIS <- CIS_normalized

p <- ggplot(pc_df, aes(x = PC1, y = PC2, color = CIS, label = Species)) +
  geom_point(size = 1, alpha = 0.3) +
  scale_color_gradient(low = "blue", high = "red") +
  geom_text_repel(size = 3, max.overlaps = 15) +
  labs(title = "PCA Principal Component Score Plot (Normalized)",
       x = paste0("PC1 (", round(weights[1]*100, 1), "%)"),
       y = paste0("PC2 (", round(weights[2]*100, 1), "%)")) +
  theme_bw()+
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10),
        panel.border = element_rect(color = "grey60", fill = NA, size = 1)) 
print(p)

ggsave(filename = "PCA_Score_Scatter_Plot_PC1_vs_PC2.pdf", p,
       width = 4,height = 3.5)

# 19. 对比校正前后的得分变化（可选），这一步不做
comparison_df <- data.frame(
  Species = rownames(scores),
  CIS_before = as.vector(pc_scores_original %*% weights),
  CIS_after = CIS_raw
)
comparison_df$Change <- comparison_df$CIS_after - comparison_df$CIS_before

print("校正前后得分变化最大的物种（前10）：")
print(head(comparison_df[order(-abs(comparison_df$Change)), ], 10))


#——————————————————————Supplementary Figure 1——————————————————————
library(dplyr)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# Panel A: PCA 碎石图 (Scree Plot)
# 解读: PC1-PC3解释>80%方差是黄金标准

# 提取方差解释率数据
variance_data <- data.frame(
  PC = paste0("PC", 1:4),
  Variance_Explained = variance_explained[2, ] * 100,  # 转换为百分比
  Cumulative_Variance = cumsum(variance_explained[2, ]) * 100
)

# 设置因子顺序，保持PC顺序
variance_data$PC <- factor(variance_data$PC, levels = paste0("PC", 1:4))

# 绘制碎石图
panel_A <- ggplot(variance_data, aes(x = PC)) +
  # 方差解释率柱状图
  geom_bar(aes(y = Variance_Explained), 
           stat = "identity", 
           fill = "#7fa688", 
           alpha = 0.5, 
           width = 0.5) +
  # 累积方差解释率折线图
  geom_line(aes(y = Cumulative_Variance, group = 1), 
            color = "#FFA660", alpha = 0.7,
            size = 1.2) +
  geom_point(aes(y = Cumulative_Variance), 
             color = "#FFA660", alpha = 0.7,
             size = 3) +
  # 添加数值标签
  #geom_text(aes(y = Variance_Explained, 
  #label = paste0(round(Variance_Explained, 1), "%")),
  #vjust = -0.5, 
  #size = 3.5, 
  #fontface = "bold") +
  #geom_text(aes(y = Cumulative_Variance, 
  #label = paste0(round(Cumulative_Variance, 1), "%")),
  #vjust = -1, 
  #color = "#FFA660", 
  #size = 3.5, 
  #fontface = "bold") +
  # 添加Kaiser准则参考线 (特征值=1, 即25%方差对于4个变量)
  geom_hline(yintercept = 25, 
             linetype = "dashed", 
             color = "black", 
             size = 0.5) +
  annotate("text", x = 3.5, y = 27, 
           label = "Kaiser criterion (25%)", 
           size = 4, 
           color = "black") +
  # 坐标轴和标题
  scale_y_continuous(
    name = "Variance Explained (%)",
    limits = c(0, 110),
    breaks = seq(0, 100, 25),
    sec.axis = sec_axis(~., name = "Cumulative Variance (%)")
  ) +
  labs(
    title = "Panel A: Scree Plot",
    subtitle = paste0("PC1-PC3 explain ", 
                      round(variance_data$Cumulative_Variance[3], 1), 
                      "% of total variance"),
    x = "Principal Component"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )
print(panel_A)

ggsave(filename = "PCA_CIS_Variance_explanation_rate.pdf",panel_A,
       width = 4.6,height = 4.5)

# Panel B: PCA 载荷双标图 (Biplot)
# 提取载荷矩阵（针对PC1和PC2）
# 展示四个得分特征(SPIS, CPW, RWR, EEPA)在第一、第二主成分上的权重贡献向量。证明没有哪个单一方法过度支配了CIS得分，大家都有贡献。
# 解读: 四个箭头分布均匀，没有一个特别长，证明无单一方法主导

loadings_df <- as.data.frame(loadings[, 1:2])
loadings_df$Variable <- rownames(loadings_df)

# 更清晰的变量名映射
variable_labels <- c(
  "SPIS" = "SPIS\n(Direct)",
  "Total_Influence" = "CPW\n(Indirect)",
  "RWR" = "RWR\n(Network)",
  "Similarity" = "EEPA\n(Embedding)"
)

loadings_df$Variable_Label <- variable_labels[loadings_df$Variable]

# 绘制载荷双标图
panel_B <- ggplot() +
  # 添加原点
  geom_point(aes(x = 0, y = 0), 
             size = 3, 
             color = "grey80") +
  # 绘制载荷向量箭头
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, 
                   xend = PC1 * 3,  # 放大3倍便于可视化
                   yend = PC2 * 3,
                   color = Variable),
               arrow = arrow(length = unit(0.3, "cm"), 
                             type = "closed"),
               size = 1, alpha = 0.7) +
  # 添加变量名标签
  geom_label(data = loadings_df,
             aes(x = PC1 * 3.3,  # 稍微偏离箭头末端
                 y = PC2 * 3.3,
                 label = Variable_Label),
             size = 4,
             fontface = "bold",
             fill = "white",
             label.padding = unit(0.3, "lines"),
             label.size = 0.5) +
  # 添加载荷值文本（可选）
  geom_text(data = loadings_df,
            aes(x = PC1 * 1.5,
                y = PC2 * 1.5,
                label = paste0("(", round(PC1, 2), ", ", round(PC2, 2), ")")),
            size = 2.5,
            color = "gray40") +
  labs(
    title = "Panel B: PCA Loading Biplot",
    subtitle = "Contribution of four scoring methods to principal components"
  ) +
  # 添加参考线
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray70") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70") +
  # 添加圆圈表示载荷强度
  annotate("path",
           x = cos(seq(0, 2*pi, length.out = 100)),
           y = sin(seq(0, 2*pi, length.out = 100)),
           color = "gray80",
           linetype = "dashed") +
  coord_fixed() +  # 保持横纵比1:1
  scale_color_manual(values = c("SPIS" = "#FFF2B2",
                                "Total_Influence" = "#CDBEE6",
                                "RWR" =  "#ED8D5A",
                                "Similarity" = "#B9D7EA"))+
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )
print(panel_B)

ggsave(filename = "PCA_Loading_Biplot.pdf", panel_B,
       width = 9.2, height = 9)


# Panel D: 方法贡献度柱状图
# 解读: 贡献度接近25%且SD小，证明方法平衡
method_contribution <- abs(loadings[, 1:3]) %*% variance_explained[2, 1:3]
contrib_df <- data.frame(
  Method = factor(c("SPIS", "Total_Influence", "RWR", "Similarity"),
                  levels = c("SPIS", "Total_Influence", "RWR", "Similarity")),
  Contribution = as.vector(method_contribution) / sum(method_contribution) * 100
)

panel_D <- ggplot(contrib_df, aes(x = Method, y = Contribution, fill = Method)) +
  geom_bar(stat = "identity", width = 0.5, color = "black", alpha = 0.7) +
  geom_hline(yintercept = 25, linetype = "dashed", color = "red", size = 1) +
  annotate("text", x = 3.5, y = 27, 
           label = "Equal contribution (25%)", 
           color = "red", size = 4) +
  geom_text(aes(label = paste0(round(Contribution, 1), "%")),
            vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("SPIS" = "#FFF2B2",
                               "Total_Influence" = "#CDBEE6",
                               "RWR" =  "#ED8D5A",
                               "Similarity" = "#B9D7EA"))+
  scale_y_continuous(limits = c(0, 40),
                     breaks = seq(0, 40, 10),
                     expand = c(0,0)) +
  labs(title = "Panel D: Method Contribution to CIS",
       subtitle = paste0("SD = ", round(sd(contrib_df$Contribution), 2), 
                         "% (balanced contribution)"),
       x = "Scoring Method",
       y = "Contribution to CIS (%)") +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(panel_D)

ggsave(filename = "4Methods_Contribution_to_CIS_bar.pdf",
       panel_D,width = 6, height = 7)


#==================== 图2: CIS得分的生物学合理性验证 ====================

# Panel A: CIS与四种方法的散点图矩阵
# 解读: CIS应该与所有方法呈正相关(r>0.5)，但不完全线性(r<0.95)
plot_data <- cbind(scores, CIS = CIS_normalized)

library(GGally)
panel_pairs <- ggpairs(
  plot_data,
  columns = 1:5,
  columnLabels = c("SPIS", "Total_Influenc", "RWR", "Similarity", "CIS"),
  upper = list(continuous = wrap("cor", size = 5)),
  lower = list(continuous = wrap("points", alpha = 0.3, size = 0.8)),
  diag = list(continuous = wrap("densityDiag", alpha = 0.5))
) +
  theme_bw() +
  labs(title = "Panel A: CIS vs. Individual Method Correlations")+
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(panel_pairs)

ggsave("CIS_vs_4Methods_Correlations_Pairs.pdf", 
       panel_pairs, width = 12, height = 10)


# Panel C: CIS分布直方图 + 密度曲线，目前没有保存这个图
panel_C_dist <- ggplot(CIS_df, aes(x = CIS)) +
  geom_histogram(aes(y = after_stat(density)), 
                 bins = 50, fill = "#4472C4", 
                 alpha = 0.7, color = "black",width = 1) +
  geom_density(color = "#ED7D31", size = 1.5) +
  geom_vline(xintercept = median(CIS_df$CIS), 
             linetype = "dashed", color = "red", size = 1) +
  geom_vline(xintercept = quantile(CIS_df$CIS, 0.9), 
             linetype = "dotted", color = "darkgreen", size = 1) +
  annotate("text", x = median(CIS_df$CIS), y = Inf, 
           label = paste0("Median = ", round(median(CIS_df$CIS), 3)),
           vjust = 2, color = "red", size = 4) +
  annotate("text", x = quantile(CIS_df$CIS, 0.9), y = Inf, 
           label = paste0("90th = ", round(quantile(CIS_df$CIS, 0.9), 3)),
           vjust = 4, color = "darkgreen", size = 4) +
  labs(title = "Panel C: CIS Score Distribution",
       subtitle = paste0("n = ", nrow(CIS_df), " species"),
       x = "Composite Influence Score (CIS)",
       y = "Density") +
  theme_bw() +
  theme(plot.title = element_text(face = "bold"))
print(panel_C_dist)


#==================== 图3: 敏感性分析 ====================

# Panel A: 单一方法缺失对CIS的影响，目前没有保存这个图
# 解读: 所有相关性>0.9说明CIS稳健，不依赖单一方法

cis_sensitivity <- data.frame()

for(method in colnames(scores)) {
  # 移除某一方法后重新计算CIS
  scores_reduced <- scores[, colnames(scores) != method]
  pca_reduced <- prcomp(scores_reduced, scale. = FALSE)
  weights_reduced <- summary(pca_reduced)$importance[2, ]
  
  # 简化版计算（不做载荷校正）
  cis_reduced <- as.vector(pca_reduced$x %*% weights_reduced)
  cis_reduced_norm <- (cis_reduced - min(cis_reduced)) / 
    (max(cis_reduced) - min(cis_reduced))
  
  # 计算与原始CIS的相关性
  correlation <- cor(CIS_normalized, cis_reduced_norm, 
                     use = "complete.obs", method = "spearman")
  
  cis_sensitivity <- rbind(cis_sensitivity, 
                           data.frame(Removed_Method = method,
                                      Correlation = correlation))
}

panel_sensitivity <- ggplot(cis_sensitivity, 
                            aes(x = Removed_Method, y = Correlation)) +
  geom_bar(stat = "identity", fill = "#D73027", 
           alpha = 0.7, width = 0.6, color = "black") +
  geom_hline(yintercept = 0.9, linetype = "dashed", 
             color = "darkgreen", size = 1) +
  geom_text(aes(label = round(Correlation, 3)),
            vjust = -0.5, size = 5, fontface = "bold") +
  annotate("text", x = 3.5, y = 0.92, 
           label = "Robustness threshold (r > 0.9)", 
           color = "darkgreen", size = 4) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  labs(title = "Panel A: Sensitivity Analysis - Method Removal Impact",
       subtitle = "CIS remains robust when any single method is removed",
       x = "Removed Method",
       y = "Spearman Correlation with Full CIS") +
  theme_bw(base_size = 14) +
  theme(plot.title = element_text(face = "bold"))
print(panel_sensitivity)




###—————————————————————————————————###
######四种网络方法综合评分, RobustRankAggreg包得到四种方法的综合排名，RRA方法（Robust Rank Aggregation）######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

# 安装和加载包
library(RobustRankAggreg)

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 假设你已经把数据处理成了4个只包含物种名字的向量（已经按得分降序排好，且去除了0分物种）
list_SPIS <- s1$species # 长度 124
list_PWA  <- s2$source # 长度 1066
list_RWR  <- s3$node # 长度 1204
list_EPA  <- s4$species # 长度 1204

# 组合成列表
glist <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)

# 运行 RRA (重点是 N = 1204)
# N 代表背景空间的大小，这一步保证了统计学的严密性
rra_results <- aggregateRanks(glist = glist, N = 1204)
print(rra_result)

# 7. 保存结果
write.csv(rra_results, "4methods_RRA_aggregated_rankings.csv", row.names = FALSE)

# 查看哪些物种是显著富集的（adjusted p-value < 0.05）
significant_species <- rra_results[rra_results$Score < 0.05, ]
print(paste("显著物种数量:", nrow(significant_species)))
print(significant_species)



###—————————————————————————————————###
######Robust Rank Aggregation方法的留一法敏感性分析 - 证明综合排名的稳健性######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(RobustRankAggreg)
library(ggplot2)
library(dplyr)
library(gridExtra)

# 读取数据
s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv", check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv", check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv", check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv", check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 准备数据列表
list_SPIS <- s1$species
list_PWA  <- s2$source
list_RWR  <- s3$node
list_EPA  <- s4$species

glist <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)


# 1. 完整的RRA分析（所有4种方法）

rra_full <- aggregateRanks(glist = glist, N = 1204)
rra_full$method <- "Full (4 methods)"


# 2. 留一法（Leave-One-Out）敏感性分析

method_names <- names(glist)
loo_results <- list()

for(i in 1:length(method_names)) {
  # 剔除第i个方法
  excluded_method <- method_names[i]
  remaining_methods <- glist[-i]
  
  # 运行RRA
  rra_temp <- aggregateRanks(glist = remaining_methods, N = 1204)
  rra_temp$method <- paste0("Without ", excluded_method)
  
  loo_results[[excluded_method]] <- rra_temp
}


# 3. 定量评估稳健性


# 3.1 Top-K物种的重叠率分析
calculate_topK_overlap <- function(full_result, loo_result, K_values = c(10, 20, 50, 100)) {
  overlap_stats <- data.frame()
  
  for(K in K_values) {
    top_full <- head(full_result$Name, K)
    top_loo <- head(loo_result$Name, K)
    
    overlap <- length(intersect(top_full, top_loo))
    jaccard <- overlap / length(union(top_full, top_loo))
    
    overlap_stats <- rbind(overlap_stats, data.frame(
      K = K,
      Overlap = overlap,
      Overlap_Rate = overlap / K,
      Jaccard_Index = jaccard
    ))
  }
  return(overlap_stats)
}

# 计算每个LOO的重叠率
overlap_summary <- list()
for(method in names(loo_results)) {
  overlap_summary[[method]] <- calculate_topK_overlap(rra_full, loo_results[[method]])
  overlap_summary[[method]]$Excluded_Method <- method
}

overlap_df <- do.call(rbind, overlap_summary)

# 3.2 Spearman秩相关分析
calculate_rank_correlation <- function(full_result, loo_result) {
  # 获取共同物种
  common_species <- intersect(full_result$Name, loo_result$Name)
  
  # 提取排名
  rank_full <- match(common_species, full_result$Name)
  rank_loo <- match(common_species, loo_result$Name)
  
  # 计算Spearman相关系数
  cor_test <- cor.test(rank_full, rank_loo, method = "spearman")
  
  return(data.frame(
    Spearman_rho = cor_test$estimate,
    p_value = cor_test$p.value
  ))
}

# 计算所有LOO的相关性
correlation_summary <- data.frame()
for(method in names(loo_results)) {
  cor_stats <- calculate_rank_correlation(rra_full, loo_results[[method]])
  cor_stats$Excluded_Method <- method
  correlation_summary <- rbind(correlation_summary, cor_stats)
}

# 3.3 计算Score的差异（RMSE和MAE）
calculate_score_difference <- function(full_result, loo_result) {
  common_species <- intersect(full_result$Name, loo_result$Name)
  
  score_full <- full_result$Score[match(common_species, full_result$Name)]
  score_loo <- loo_result$Score[match(common_species, loo_result$Name)]
  
  rmse <- sqrt(mean((score_full - score_loo)^2))
  mae <- mean(abs(score_full - score_loo))
  
  return(data.frame(RMSE = rmse, MAE = mae))
}

score_diff_summary <- data.frame()
for(method in names(loo_results)) {
  diff_stats <- calculate_score_difference(rra_full, loo_results[[method]])
  diff_stats$Excluded_Method <- method
  score_diff_summary <- rbind(score_diff_summary, diff_stats)
}


# 4. 生成综合统计表格（用于论文）

sensitivity_table <- merge(correlation_summary, score_diff_summary, by = "Excluded_Method")
sensitivity_table <- merge(sensitivity_table, 
                           overlap_df[overlap_df$K == 50, c("Excluded_Method", "Overlap_Rate", "Jaccard_Index")],
                           by = "Excluded_Method")

print("=== 敏感性分析综合统计表 ===")
print(sensitivity_table)

# 保存表格
#write.csv(sensitivity_table, "sensitivity_analysis_summary.csv", row.names = FALSE)



# 5. 可视化（多个图表）

# 5.1 Top-K重叠率折线图
# 前 K 个物种的重合率
p1 <- ggplot(overlap_df, aes(x = K, y = Overlap_Rate, color = Excluded_Method, group = Excluded_Method)) +
  geom_line(size = 2, alpha = 0.7) +
  geom_point(size = 4, alpha = 0.7) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "red") +
  scale_color_manual(values = c("SPIS" = "#FFF2B2",
                                "PWA" = "#CDBEE6",
                                "RWR" =  "#ED8D5A",
                                "EPA" = "#B9D7EA"))+
  labs(title = "Top-K Species Overlap Rate in LOO Analysis",
       x = "Top-K Species", y = "Overlap Rate",
       color = "Excluded Method") +
  theme_bw() +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p1)

ggsave(filename = "RRA_LOO_Top_K_species_overlap_rate.pdf", p1, 
       width = 6, height = 6)

# 5.2 Spearman相关系数柱状图
# 完整数据集排序与留一法排序之间的斯皮尔曼等级相关系数
p2 <- ggplot(correlation_summary, aes(x = Excluded_Method, y = Spearman_rho)) +
  geom_bar(stat = "identity", aes(fill = Excluded_Method), alpha = 0.7, width = 0.5) +
  geom_hline(yintercept = 0.9, linetype = "dashed", color = "red", size = 2) +
  scale_fill_manual(values = c("SPIS" = "#FFF2B2",
                                "PWA" = "#CDBEE6",
                                "RWR" =  "#ED8D5A",
                                "EPA" = "#B9D7EA"))+
  labs(title = "Rank Correlation in LOO Analysis",
       x = "Excluded Method", y = "Spearman's r") +
  scale_y_continuous(expand = c(0,0),limits = c(0, 1))+
  theme_bw() +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p2)

ggsave(filename = "RRA_LOO_rank_correlation.pdf", p2, 
       width = 7, height = 8)

# 5.3 RMSE（均方根误差）和MAE（平均绝对误差）对比图，补一下绝对误差的分布，物种对应
#devtools::install_github("ricardo-bion/ggradar", dependencies = TRUE)

library(ggradar)
library(dplyr)
library(scales)
library(tidyr)

# 准备雷达图数据
# ggradar 需要第一列是分组变量，其他列是数值
radar_data <- score_diff_summary %>%
  pivot_longer(cols = c(RMSE, MAE), names_to = "metric", values_to = "val") %>%
  pivot_wider(names_from = Excluded_Method, values_from = val)

# 创建雷达图
p3_radar <- ggradar(
  radar_data,
  # 基础设置
  base.size = 15,             # 基础字体大小（控制全局文本尺寸）
  values.radar = c("0", "0.15", "0.3"),     # 雷达图刻度标签文本
  # 坐标轴范围
  grid.min = 0,                   # 网格最小值（通常为0）
  grid.mid = 0.15,                 # 网格中间值（显示50%位置）
  grid.max = 0.3,                    # 网格最大值（通常为1）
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
  gridline.mid.colour = "#007A87",# 中间值网格线颜色（突出显示）
  gridline.max.colour = "grey",   # 最大值网格线颜色
  grid.label.size = 6,            # 网格标签字体大小
  # 网格标签显示
  label.gridline.min = FALSE,     # 是否显示最小值标签
  label.gridline.mid = FALSE,     # 是否显示中间值标签
  label.gridline.max = FALSE,     # 是否显示最大值标签
  # 轴标签样式
  axis.label.offset = 1.15,       # 轴标签距离中心的偏移量（>1向外）
  axis.label.size = 5,            # 轴标签字体大小
  axis.line.colour = "grey",      # 轴线颜色
  # 数据组样式
  group.line.width = 1.5,         # 各组连线的粗细
  group.point.size = 3,           # 各组数据点的大小
  group.colours = c("#B66065", "#9083AA"),  # 自定义分组颜色向量
  # 背景样式
  background.circle.colour = "#F5F5F4", # 背景圆颜色
  background.circle.transparency = 0.2,   # 背景圆透明度（0-1）
  # 图例设置
  legend.title = "",              # 图例标题（空字符串表示隐藏）
  legend.text.size = 14,          # 图例文本大小
  legend.position = "right",      # 图例位置（"right", "left", "top", "bottom"）
  # 填充设置
  fill = TRUE,                    # 是否填充多边形区域
  fill.alpha = 0.3,               # 填充透明度（0-1）
  # 标题设置
  plot.title = ""                 # 主标题（空字符串表示隐藏）
)
print(p3_radar)

ggsave("RRA_LOO_RMSE_MAE_radar.pdf", p3_radar, 
       width = 8, height = 8)


# 5.4 Jaccard指数热图
# 计算公式：交集 / 并集
p4 <- ggplot(overlap_df, aes(x = as.factor(K), y = Excluded_Method, fill = Jaccard_Index)) +
  geom_tile(color = "white", alpha = 0.7) +
  scale_fill_gradient2(low = "#2166AC", high = "#B2182B", mid = "white") +
  geom_text(aes(label = round(Jaccard_Index, 2)), size = 3) +
  labs(title = "Jaccard Index Heatmap",
       x = "Top-K", y = "Excluded Method", fill = "Jaccard Index") +
  theme_bw()+
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10),
        panel.border = element_rect(color = "black", fill = NA, size = 1)) +
  coord_fixed()
print(p4)

ggsave(filename = "RRA_LOO_jaccard_heatmap.pdf", p4,
       width = 8, height = 7)




###—————————————————————————————————###
######四个网络方法得分的矩阵热图，选RRA显著的63个物种做######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(dplyr)

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

s1_s2 <- full_join(s1,s2,by = c("species" = "source"))
s1_s2_s3 <- full_join(s1_s2,s3,by = c("species" = "node"))
s1_s2_s3_s4 <- full_join(s1_s2_s3,s4,by = "species")

# 将s1和s2的没有结果的物种补齐数值0，表示无贡献
s1_s2_s3_s4$SPIS[is.na(s1_s2_s3_s4$SPIS)] <- 0
s1_s2_s3_s4$total_influence[is.na(s1_s2_s3_s4$total_influence)] <- 0

# 给整合的数据框一个行名
rownames(s1_s2_s3_s4) <- s1_s2_s3_s4$species

raw_score <- data.frame(
  raw_SPIS = s1_s2_s3_s4$SPIS,
  raw_Total_Influence = s1_s2_s3_s4$total_influence,
  raw_RWR = s1_s2_s3_s4$rwr_score,
  raw_Similarity = s1_s2_s3_s4$similarity_to_FN
)

rownames(raw_score) <- rownames(s1_s2_s3_s4)

#write.csv(raw_score, file = "4methods_scores_raw.csv")

raw_score <- read.csv("4methods_scores_raw.csv")

rra_results <- read.csv("4methods_RRA_aggregated_rankings.csv")

CIS_df <- read.csv("4methods_CIS_scores_corrected.csv")

df1 <- merge(rra_results,CIS_df,by.x = "Name", by.y = "Species")

pheatmap_data <- merge(df1,raw_score, by.x = "Name", by.y = "X")
pheatmap_data <- pheatmap_data %>%
  arrange(Score)

sig_species <- pheatmap_data$Name[pheatmap_data$Score < 0.05]

rownames(pheatmap_data) <- pheatmap_data$Name
pheatmap_data$Name <- NULL

library(ggplot2)
library(reshape2)
library(patchwork)  # 用于拼接图形
library(dplyr)

# 1. 准备第一个热图的数据（四种方法的评分）
# 提取四列数据
methods_data <- pheatmap_data[, c("raw_SPIS", "raw_Total_Influence", 
                                  "raw_RWR", "raw_Similarity")]

# 对每列进行归一化 (0-1标准化)
methods_normalized <- as.data.frame(apply(methods_data, 2, function(x) {
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}))

# 添加物种名
methods_normalized$Species <- rownames(pheatmap_data)

# 只保留RRA结果显著的63个物种
methods_normalized <- methods_normalized[methods_normalized$Species %in% sig_species, ]

# x、y轴顺序
species_order <- methods_normalized$Species
method_order <- setdiff(colnames(methods_normalized), "Species")
# 去掉顺序中的raw_前缀
method_order <- gsub("raw_", "", method_order)

# 转换为长格式
methods_long <- melt(methods_normalized, id.vars = "Species", 
                     variable.name = "Method", value.name = "Score")

# 重命名方法名称（去掉raw_前缀）
methods_long$Method <- gsub("raw_", "", methods_long$Method)

# 将Species和Method转换为因子，并指定顺序
methods_long$Species <- factor(methods_long$Species, levels = species_order)
methods_long$Method <- factor(methods_long$Method, levels = method_order)

# 创建第一个热图
p1 <- ggplot(methods_long, aes(x = Method, y = Species, fill = Score)) +
  geom_tile(size = 0.5,color = "white", alpha = 0.7)+
  theme_minimal() +
  theme(axis.text.y = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.x = element_blank(),
        legend.position = "top",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +
  labs(title = "Network Methods Scores") +
  coord_flip() +
  scale_fill_gradient(low = "#A2C2D2", high = "#F0A3A0")
print(p1)

ggsave(filename = "4methods_score_heatmap_RRA_sig_63_species.pdf",
       p1,width =15, height = 2.5)



###—————————————————————————————————###
######两个综合结果RRA、CIS得分的一致性散点图，结果不好，先不放吧######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

rra_results <- read.csv("4methods_RRA_aggregated_rankings.csv")

CIS_df <- read.csv("4methods_CIS_scores_corrected.csv")

rra_CIS <- merge(rra_results, CIS_df, by.x = "Name", by.y = "Species")

library(dplyr)

rra_CIS <- rra_CIS %>%
  arrange(Score) %>%                           # Score从低到高排序
  mutate(RRA_rank = row_number()) %>%          # 添加RRA_rank列
  arrange(desc(CIS)) %>%                       # CIS从高到低排序
  mutate(CIS_rank = row_number())              # 添加CIS_rank列




rra_CIS$log_CIS <- log2(rra_CIS$CIS_raw +2)
rra_CIS$log_Score <- -log10(rra_CIS$Score)
rra_CIS$Score_daoshu <- 1/rra_CIS$Score

library(ggplot2)
library(ggrepel)  # 用于更好的标签显示

# 方法1：提取RRA_rank前300且CIS_rank前300的交集数据
rra_CIS_top300 <- rra_CIS %>%
  filter(RRA_rank <= 100 & CIS_rank <= 100)

ggscatter(rra_CIS, 
          x = "log_CIS", 
          y = "log_Score",
          color = "steelblue",      # 散点颜色
          size = 2,                 # 散点大小
          alpha = 0.6,              # 透明度
          add = "reg.line",         # 添加回归线
          conf.int = TRUE,          # 添加置信区间
          add.params = list(color = "red", fill = "lightgray", size = 1.5)) +
  stat_cor(method = "pearson",      # 相关系数
           label.x.npc = 0.1,       # 位置调整
           label.y.npc = 0.95,
           size = 5) +
  stat_regline_equation(            # 回归方程
    label.x.npc = 0.1,
    label.y.npc = 0.88,
    size = 5) +
  labs(title = "CIS_rank vs RRA_rank 线性拟合 (Top 300)",
       x = "CIS_rank",
       y = "RRA_rank") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 10))

Consistency <- ggplot(rra_CIS, aes(x = log_CIS, y = log_Score)) +
  geom_point(color = "#eab67a", alpha = 0.5) +
  # 拟合线：loess局部平滑；method="lm" 换成线性拟合
  geom_smooth(method = "loess", se = TRUE, color = "#eab67a", linewidth = 1, alpha = 0.2) +
  geom_point(data = subset(rra_CIS, Name == "s__Intestinimonas_butyriciproducens"),
             color = "red", alpha = 0.7,
             size = 3) +
  geom_text_repel(data = subset(rra_CIS, Name == "s__Intestinimonas_butyriciproducens"),
                  aes(label = Name),
                  color = "red",
                  size = 4) +
  scale_y_continuous(trans = "pseudo_log")+
  scale_x_continuous(trans = "pseudo_log")+
  labs(x = "log10(CIS)", y = "-log10(RRA Score)") +
  theme_bw()+
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))
print(Consistency)

ggsave(filename = "RRA_CIS_result_consistency_scatter_loess_fitting.pdf",
       Consistency,
       width = 7, height = 7)

# 方法1：使用 ggrepel 包（推荐，避免标签重叠）
Consistency_1 <- ggplot(rra_CIS, aes(x = CIS, y = log_Score)) +
  geom_point(color = "#eab67a", alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#eab67a", linewidth = 1, alpha = 0.2) +
  geom_text_repel(data = subset(rra_CIS, Name == "s__Intestinimonas_butyriciproducens"),
                  aes(label = Name),
                  color = "red",alpha = 0.7,
                  size = 4,
                  box.padding = 0.5) +
  geom_point(data = subset(rra_CIS, Name == "s__Intestinimonas_butyriciproducens"),
             color = "red", 
             size = 3) +
  scale_y_continuous(trans = "pseudo_log")+
  scale_x_continuous(trans = "pseudo_log")+
  labs(x = "CIS", y = "-log10(RRA Score)") +
  theme_bw()+
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))
print(Consistency_1)

ggsave(filename = "RRA_CIS_result_consistency_scatter_lm_fitting.pdf",
       Consistency_1,
       width = 7,height = 7)



###—————————————————————————————————###
######4个单一方法+RRA的Spearman相关性矩阵热图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

scores <- read.csv("4methods_scores_zscore.csv", check.names = FALSE)

rra_results <- read.csv("4methods_RRA_aggregated_rankings.csv")
rra_results$log_Score <- -log10(rra_results$Score)

df2 <- merge(rra_results,scores,by.x = "Name",by.y = "X" )

methods_spearman <- data.frame(
  species = df2$Name,
  log10RRA = df2$log_Score,
  SPIS = df2$SPIS,
  total_influence = df2$Total_Influence,
  RWR = df2$RWR,
  similarity = df2$Similarity
)

rownames(methods_spearman) <- methods_spearman$species
methods_spearman$species <- NULL

# 方法5: 使用psych包，计算4个方法之间的相关性
# 使用psych包的corr.test函数
# 1. 计算Spearman相关及其显著性
library(psych)

cor_result <- corr.test(methods_spearman, method = "spearman", adjust = "fdr")
cor_matrix <- cor_result$r      # 相关系数矩阵
p_matrix <- cor_result$p       # p值矩阵

library(ggplot2)
library(reshape2)

# 3. 转换为长格式
cor_melt <- melt(cor_matrix, na.rm = TRUE)
p_melt <- melt(p_matrix, na.rm = TRUE)

# 4. 合并相关系数和p值
plot_data <- merge(cor_melt, p_melt, by = c("Var1", "Var2"))
colnames(plot_data) <- c("Var1", "Var2", "correlation", "p_value")

# 5. 添加显著性标记
plot_data$significance <- cut(plot_data$p_value, 
                              breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                              labels = c("***", "**", "*", ""))

# 6. 绘制热图
p <- ggplot(plot_data, aes(x = Var1, y = Var2)) +
  geom_tile(aes(fill = correlation), color = "grey60", size = 0.8,alpha = 0.7) +
  geom_text(aes(label = paste0(round(correlation, 2), "\n", significance)), 
            size = 4, color = "black") +
  scale_fill_gradient2(low = "#2166AC", high = "#B2182B", mid = "white", 
                       midpoint = 0, limit = c(-1, 1),
                       name = "Spearman's r",
                       breaks = seq(-1, 1, 0.5)) +
  theme_minimal() +
  labs(subtitle = "*p<0.05, **p<0.01, ***p<0.001",
       x = "", y = "") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10),
        panel.border = element_rect(color = "grey60", fill = NA, size = 1)) +
  coord_fixed()
print(p)

ggsave(filename = "4methods_RRA_correlation_heatmap.pdf", p,
       width = 8, height = 7)



###—————————————————————————————————###
######四种单一方法的Spearman相关性矩阵热图######
###—————————————————————————————————###
# # 解读: 如果相关性为中等(0.3-0.7)，说明方法互补；
# 如果太高(>0.9)，说明方法冗余；太低(<0.2)说明方法不一致

setwd("D:/crc/14_species_metacyc_sparcc_network/")

# 加载必要的包
library(psych)      # 用于相关性分析
library(corrplot)   # 用于可视化相关矩阵
library(ggplot2)
library(reshape2)

scores <- read.csv("4methods_scores_zscore.csv", check.names = FALSE,row.names = 1)

# 2. Spearman相关矩阵（基于得分的秩）
spearman_cor <- cor(scores, method = "spearman")
print("\nSpearman相关矩阵:")
print(round(spearman_cor, 3))

# 3. Kendall tau相关矩阵（基于排名一致性）
kendall_cor <- cor(scores, method = "kendall")
print("\nKendall tau相关矩阵:")
print(round(kendall_cor, 3))

# 4. 带显著性检验的相关矩阵
# 使用psych包的corr.test函数
# 1. 计算Spearman相关及其显著性
cor_result <- corr.test(scores, method = "spearman", adjust = "fdr")
cor_matrix <- cor_result$r      # 相关系数矩阵
p_matrix <- cor_result$p        # p值矩阵

# 5. Kendall's W（整体一致性系数）
# 需要将数据转换为排名矩阵（行为对象，列为评分者/方法）
rank_matrix <- apply(scores, 2, rank)

# 计算Kendall's W
kendall_w <- function(ranks) {
  n <- nrow(ranks)  # 对象数量
  k <- ncol(ranks)  # 评分者数量
  
  # 计算每个对象的排名总和
  R <- rowSums(ranks)
  
  # 计算S（排名总和的离差平方和）
  S <- sum((R - mean(R))^2)
  
  # Kendall's W = S / (k^2 * (n^3 - n) / 12)
  W <- (12 * S) / (k^2 * (n^3 - n))
  
  # 卡方检验
  chi_sq <- k * (n - 1) * W
  df <- n - 1
  p_value <- pchisq(chi_sq, df, lower.tail = FALSE)
  
  return(list(W = W, chi_sq = chi_sq, df = df, p_value = p_value))
}

kendall_result <- kendall_w(rank_matrix)
print("\nKendall's W (整体一致性):")
print(paste("W =", round(kendall_result$W, 4)))
print(paste("Chi-square =", round(kendall_result$chi_sq, 4)))
print(paste("df =", kendall_result$df))
print(paste("p-value =", format.pval(kendall_result$p_value, digits = 4)))

# 解释W的大小
if(kendall_result$W < 0.3) {
  interpretation <- "弱一致性"
} else if(kendall_result$W < 0.6) {
  interpretation <- "中等一致性"
} else {
  interpretation <- "强一致性"
}
print(paste("解释:", interpretation))

# 6. 可视化相关矩阵
# 改进版：热图只显示下三角 + 显著性标注

library(ggplot2)
library(reshape2)

# 2. 只保留下三角（包括对角线）
#cor_matrix[upper.tri(cor_matrix)] <- NA
#p_matrix[upper.tri(p_matrix)] <- NA

# 3. 转换为长格式
cor_melt <- melt(cor_matrix, na.rm = TRUE)
p_melt <- melt(p_matrix, na.rm = TRUE)

# 4. 合并相关系数和p值
plot_data <- merge(cor_melt, p_melt, by = c("Var1", "Var2"))
colnames(plot_data) <- c("Var1", "Var2", "correlation", "p_value")

# 5. 添加显著性标记
plot_data$significance <- cut(plot_data$p_value, 
                              breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                              labels = c("***", "**", "*", ""))

# 6. 绘制热图
p <- ggplot(plot_data, aes(x = Var1, y = Var2)) +
  geom_tile(aes(fill = correlation), color = "grey60", size = 0.8,alpha = 0.7) +
  geom_text(aes(label = paste0(round(correlation, 2), "\n", significance)), 
            size = 4, color = "black") +
  scale_fill_gradient2(low = "#2166AC", high = "#B2182B", mid = "white", 
                       midpoint = 0, limit = c(-1, 1),
                       name = "Spearman's r",
                       breaks = seq(-1, 1, 0.5)) +
  theme_minimal() +
  labs(title = "W = 0.1739",
       subtitle = "*p<0.05, **p<0.01, ***p<0.001",
       x = "", y = "") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10),
        panel.border = element_rect(color = "grey60", fill = NA, size = 1)) +
  coord_fixed()

print(p)

# 保存图片
ggsave("4methods_correlation_heatmap.pdf", p, width = 8, height = 7)


# 7. 成对一致性分析
# 计算所有方法对之间的一致性
pairs <- combn(colnames(scores), 2)
cat("\n成对方法的Spearman相关性:\n")
for(i in 1:ncol(pairs)) {
  method1 <- pairs[1, i]
  method2 <- pairs[2, i]
  cor_val <- cor(scores[[method1]], scores[[method2]], method = "spearman")
  cat(sprintf("%s vs %s: %.3f\n", method1, method2, cor_val))
}



###—————————————————————————————————###
######RRA Score显著的物种，6种方法排名轨迹“凹凸图”######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

rra_results <- read.csv("4methods_RRA_aggregated_rankings.csv")

CIS_df <- read.csv("4methods_CIS_scores_corrected.csv")

rra_CIS <- merge(rra_results, CIS_df, by.x = "Name", by.y = "Species")

write.csv(rra_CIS,file = "4methods_RRA_CIS.csv",row.names = FALSE)

rra_CIS <- read.csv("4methods_RRA_CIS.csv")

scores <- read.csv("4methods_scores_zscore.csv", check.names = FALSE)

df1 <- merge(rra_CIS,scores,by.x = "Name", by.y = "X")

df2 <- df1[df1$Score < 0.05, ]

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggbump)

# 第一步：计算每个方法下的排名
df2_ranked <- df2 %>%
  mutate(
    Score_rank = rank(Score, ties.method = "first"),  # 数值越小排名越高
    CIS_rank = rank(-CIS, ties.method = "first"),     # 数值越大排名越高
    SPIS_rank = rank(-SPIS, ties.method = "first"),
    Total_Influence_rank = rank(-Total_Influence, ties.method = "first"),
    RWR_rank = rank(-RWR, ties.method = "first"),
    Similarity_rank = rank(-Similarity, ties.method = "first")
  )

# 第二步：转换为长格式
df_long <- df2_ranked %>%
  select(Name, Score_rank, CIS_rank, SPIS_rank, 
         Total_Influence_rank, RWR_rank, Similarity_rank) %>%
  pivot_longer(
    cols = -Name,
    names_to = "Method",
    values_to = "Rank"
  ) %>%
  mutate(Method = gsub("_rank", "", Method))

# 第三步：设置方法的顺序和数值编码（用于x轴）
method_levels <- c("Score", "CIS", "SPIS", "Total_Influence", "RWR", "Similarity")
df_long$Method <- factor(df_long$Method, levels = method_levels)
df_long$Method_num <- as.numeric(df_long$Method)  # 转换为数值用于绘图

# 第四步：绘制凹凸图
# 方法2：更简洁的写法，使用mutate创建颜色分组
df_long_highlight <- df_long %>%
  mutate(highlight = ifelse(Name == "s__Intestinimonas_butyriciproducens", 
                            "target", 
                            "others"))

p2 <- ggplot(df_long_highlight, 
             aes(x = Method, y = Rank, group = Name)) +
  geom_bump(aes(color = highlight), size = 1, smooth = 8,alpha =0.7) +
  geom_point(aes(color = highlight), size = 3,alpha =0.7) +
  scale_color_manual(
    values = c("target" = "#FFA660", "others" = "grey90"),
    breaks = c("target", "others")  # 控制图例顺序
  ) +
  scale_y_reverse() +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  ) +
  labs(
    title = "The ranking changes of species under different methods",
    x = "methods",
    y = "rank",
    color = "species category"
  )
print(p2)

ggsave(filename = "RRA_signif_species_6methods_bump_chart.pdf",
       p2, width = 7,height = 7)



###—————————————————————————————————###
######四种独立方法各自Top-100物种的交集情况，韦恩图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

#加载包
library(dplyr)

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 提取各个数据框的前100个ID

# 方法1：使用species/source/node列
set1 <- s1$species[1:100]  # s1的species列前100
set2 <- s2$source[1:100]   # s2的source列前100
set3 <- s3$node[1:100]     # s3的node列前100
set4 <- s4$species[1:100]  # s4的species列前100

# 创建列表
venn_list <- list(
  S1 = set1,
  S2 = set2,
  S3 = set3,
  S4 = set4
)

library(VennDiagram)
library(RColorBrewer)

# 绘制维恩图
venn.plot <- venn.diagram(
  x = venn_list,
  category.names = c("S1_species", "S2_source", "S3_node", "S4_species"),
  filename = NULL,  # 不直接保存，先显示
  output = TRUE,
  
  # 图形参数
  imagetype = "pdf",
  height = 2000,
  width = 2000,
  #resolution = 300,
  
  # 圆圈
  lwd = 2,
  lty = 'solid',
  fill = c("#FFF2B2","#CDBEE6", "#ED8D5A", "#B9D7EA"),
  fill.alpha = 0.7,    # ⭐填充透明度重点
  col.alpha = 0.7,     # 线条透明度
  
  # 数字
  cex = 1.5,
  fontface = "bold",
  fontfamily = "sans",
  
  
  # 标签
  cat.cex = 1.5,
  cat.fontface = "bold",
  cat.default.pos = "outer",
  cat.pos = c(-27, 27, 135, -135),
  cat.dist = c(0.055, 0.055, 0.085, 0.085),
  cat.fontfamily = "sans"
)

# 显示图形
grid.draw(venn.plot)

# 保存图形
pdf("4methods_Top100_species_venn_diagram.pdf")
grid.draw(venn.plot)
dev.off()



###—————————————————————————————————###
######消融实验与 Jaccard 相似度分析：评估 SPIS、PWA、RWR 和 EPA 在微生物候选排序中的协同效应######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

# 安装和加载包
library(RobustRankAggreg)
library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 数据准备
list_SPIS <- s1$species
list_PWA  <- s2$source
list_RWR  <- s3$node
list_EPA  <- s4$species

# 1. 运行所有模型组合
# 完整模型
glist_full <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)
rra_full <- aggregateRanks(glist = glist_full, N = 1204)

# 消融模型
glist_no_SPIS <- list(PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)
rra_no_SPIS <- aggregateRanks(glist = glist_no_SPIS, N = 1204)

glist_no_PWA <- list(SPIS = list_SPIS, RWR = list_RWR, EPA = list_EPA)
rra_no_PWA <- aggregateRanks(glist = glist_no_PWA, N = 1204)

glist_no_RWR <- list(SPIS = list_SPIS, PWA = list_PWA, EPA = list_EPA)
rra_no_RWR <- aggregateRanks(glist = glist_no_RWR, N = 1204)

glist_no_EPA <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR)
rra_no_EPA <- aggregateRanks(glist = glist_no_EPA, N = 1204)

# 单一方法模型
glist_SPIS_only <- list(SPIS = list_SPIS)
rra_SPIS_only <- aggregateRanks(glist = glist_SPIS_only, N = 1204)

glist_PWA_only <- list(PWA = list_PWA)
rra_PWA_only <- aggregateRanks(glist = glist_PWA_only, N = 1204)

glist_RWR_only <- list(RWR = list_RWR)
rra_RWR_only <- aggregateRanks(glist = glist_RWR_only, N = 1204)

glist_EPA_only <- list(EPA = list_EPA)
rra_EPA_only <- aggregateRanks(glist = glist_EPA_only, N = 1204)

# 2. Top-K 重叠分析（证明互补性）
calculate_top_k_overlap <- function(rra_list, k_values = c(10, 20, 50, 100)) {
  results <- list()
  
  for (k in k_values) {
    # 获取每个方法的Top-K
    top_SPIS <- rra_SPIS_only$Name[1:min(k, nrow(rra_SPIS_only))]
    top_PWA <- rra_PWA_only$Name[1:min(k, nrow(rra_PWA_only))]
    top_RWR <- rra_RWR_only$Name[1:min(k, nrow(rra_RWR_only))]
    top_EPA <- rra_EPA_only$Name[1:min(k, nrow(rra_EPA_only))]
    
    # 计算两两重叠
    overlap_matrix <- matrix(0, nrow = 4, ncol = 4)
    rownames(overlap_matrix) <- colnames(overlap_matrix) <- c("SPIS", "PWA", "RWR", "EPA")
    
    methods_list <- list(SPIS = top_SPIS, PWA = top_PWA, RWR = top_RWR, EPA = top_EPA)
    
    for (i in 1:4) {
      for (j in 1:4) {
        if (i == j) {
          overlap_matrix[i, j] <- k
        } else {
          overlap_matrix[i, j] <- length(intersect(methods_list[[i]], methods_list[[j]]))
        }
      }
    }
    
    # 计算Jaccard相似度
    jaccard_matrix <- overlap_matrix
    for (i in 1:4) {
      for (j in 1:4) {
        if (i != j) {
          union_size <- length(union(methods_list[[i]], methods_list[[j]]))
          jaccard_matrix[i, j] <- overlap_matrix[i, j] / union_size
        } else {
          jaccard_matrix[i, j] <- 1
        }
      }
    }
    
    results[[paste0("Top", k)]] <- list(
      overlap = overlap_matrix,
      jaccard = jaccard_matrix
    )
  }
  
  return(results)
}

overlap_results <- calculate_top_k_overlap(k_values = c(10, 20, 50, 100))

# 可视化互补性
plot_jaccard_heatmap <- function(overlap_results, k = 50) {
  library(reshape2)
  library(RColorBrewer)
  
  jaccard_mat <- overlap_results[[paste0("Top", k)]]$jaccard
  jaccard_df <- melt(jaccard_mat)
  
  p <- ggplot(jaccard_df, aes(Var1, Var2, fill = value)) +
    geom_tile(color = "white", size = 0.8, alpha = 0.5) +
    geom_text(aes(label = sprintf("%.2f", value)), size = 4) +
    scale_fill_gradient2(low = "#2166AC", high = "#B2182B", mid = "white",
                         midpoint = 0.5, limits = c(0, 1)) +
    labs(title = sprintf("Method Complementarity (Jaccard Similarity, Top %d)", k),
         x = "", y = "", fill = "Jaccard\nIndex") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20,color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
          legend.title = element_text(size = 11, face = "bold"),
          legend.text = element_text(size = 10),
          panel.border = element_rect(color = "grey60", fill = NA, size = 1))
  
  return(p)
}

p_jaccard <- plot_jaccard_heatmap(overlap_results, k = 50)
print(p_jaccard)

ggsave("4methods_complementarity_jaccard.pdf", p_jaccard, width = 6.5, height = 6)



###—————————————————————————————————###
######四种单一方法的原始得分分布 (Score Distributions)，小提琴图、山脊图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

scores <- read.csv("4methods_scores_zscore.csv", check.names = FALSE,row.names = 1)

library(ggridges)
library(tidyverse)

# 假设你的数据框是 scores
# 将数据从宽格式转换为长格式
scores_long <- scores %>%
  rownames_to_column("Species") %>%
  pivot_longer(cols = c(SPIS, Total_Influence, RWR, Similarity),
               names_to = "Method",
               values_to = "Score")

# 更精美的山脊图
p <- ggplot(scores_long, aes(x = Score, y = Method, fill = Method)) +
  geom_density_ridges(alpha = 0.7, 
                      scale = 1, 
                      rel_min_height = 0, 
                      bandwidth = 0.5) +
  scale_fill_manual(values = c("SPIS" = "#FFF2B2",
                               "Total_Influence" = "#CDBEE6",
                               "RWR" =  "#ED8D5A",
                               "Similarity" = "#B9D7EA")) +
  theme_ridges() +
  theme_bw()+
  labs(title = "The distribution of scores for the four methods",
       x = "Standardized scores",
       y = "") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p)

ggsave(filename = "4methods_scores_distribution_Joyplot.pdf",p,
       width = 8, height = 5)


# 基础小提琴图
# 完整版：小提琴 + 箱线 + 均值点
p1 <- ggplot(scores_long, aes(x = Method, y = Score, fill = Method)) +
  geom_violin(alpha = 0.7, trim = FALSE, bw = 1) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 1, aes(color = Method)) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  
  stat_summary(fun = mean, geom = "point", shape = 23, 
               size = 1, fill = "red") +  # 添加均值点
  theme_bw() +
  coord_flip() +  # 翻转坐标轴
  scale_fill_manual(values = c("SPIS" = "#FFF2B2",
                               "Total_Influence" = "#CDBEE6",
                               "RWR" =  "#ED8D5A",
                               "Similarity" = "#B9D7EA")) +
  scale_color_manual(values = c("SPIS" = "#FFF2B2",
                               "Total_Influence" = "#CDBEE6",
                               "RWR" =  "#ED8D5A",
                               "Similarity" = "#B9D7EA")) +
  labs(title = "The distribution of scores for the four methods",
       subtitle = "The red diamond indicates the mean.",
       x = "methods",
       y = "Standardized scores") +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p1)

ggsave(filename = "4methods_scores_distribution_violin_plot.pdf",
       p1, width = 7,height = 6)



###—————————————————————————————————###
######四种网络方法rank的散点成对图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv",check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv",check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv",check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv",check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 加载必要的包
library(dplyr)
library(ggplot2)
library(GGally)
library(tidyr)

# 1. 为每个数据框添加排名列
# s1 已经有rank列，确保有标识列
# 假设标识列名为 'species'，请根据实际修改
s1_rank <- s1 %>%
  select(species, rank) %>%  # 只保留标识列和排名列
  rename(Rank_S1 = rank)

# s2: 按 total_influence 降序排列并添加排名
s2_rank <- s2 %>%
  arrange(desc(total_influence)) %>%
  mutate(Rank_TotalInfluence = row_number()) %>%
  select(source, Rank_TotalInfluence)  # 只保留标识列和排名列

# s3: 按 rwr_score 降序排列并添加排名
s3_rank <- s3 %>%
  arrange(desc(rwr_score)) %>%
  mutate(Rank_RWR = row_number()) %>%
  select(node, Rank_RWR)

# s4: 按 similarity_to_FN 降序排列并添加排名
s4_rank <- s4 %>%
  arrange(desc(similarity_to_FN)) %>%
  mutate(Rank_Similarity = row_number()) %>%
  select(species, Rank_Similarity)

# 修改列名，统一主键叫species
s2_rank<- s2_rank %>% rename(species = source)
s3_rank <- s3_rank %>% rename(species = node)

rank_df <- s1_rank %>%
  full_join(s2_rank, by = "species") %>%
  full_join(s3_rank, by = "species") %>%
  full_join(s4_rank, by = "species")

# 查看合并后的数据概况
cat("合并后的数据维度:", dim(rank_df), "\n")
cat("各列缺失值统计:\n")
print(colSums(is.na(rank_df)))

# 4. 绘制成对散点图 - 使用GGally（推荐）
# 注意：ggpairs会自动忽略NA值

p1 <- ggpairs(
  rank_df %>% select(-species),
  title = "Pairwise Scatter Plots of Different Ranking Methods",
  upper = list(
    continuous = wrap("cor", 
                      method = "spearman",  # 使用Spearman相关系数
                      size = 3.5,
                      use = "pairwise.complete.obs")  # 处理NA值
  ),
  lower = list(
    continuous = wrap("points", 
                      alpha = 0.4, 
                      size = 1,
                      color = "steelblue")
  ),
  diag = list(
    continuous = wrap("densityDiag", alpha = 0.5, fill = "steelblue")
  )
) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 20),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10)
  )
print(p1)

ggsave("4methods_ranking_pairwise_plots.pdf", 
       p1, 
       width = 13, height = 12)



###—————————————————————————————————###
######所有物种的RRA和CIS的结果rank的连线坡度图，数据太多点太密集，先不保存######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

rra_CIS <- read.csv("4methods_RRA_CIS.csv")

# 加载必要的包
library(ggplot2)
library(dplyr)

# 假设你的数据框是 rra_CIS

rra_CIS <- rra_CIS %>%
  mutate(
    RRA_rank = rank(Score, ties.method = "min"),           # Score从小到大排序
    CIS_rank = rank(-CIS, ties.method = "min")             # CIS从大到小排序
  ) %>%
  arrange(Score)

# 1. 标记RRA_rank前20的物种
rra_CIS <- rra_CIS %>%
  mutate(color_group = ifelse(RRA_rank <= 3, "Top3", "Others"))

# 2. 准备绘图数据
plot_data <- rra_CIS %>%
  select(Name, RRA_rank, CIS_rank, color_group)

# 3. 绘制坡度图
p <- ggplot(plot_data, aes(x = 1, xend = 2, 
                           y = RRA_rank, yend = CIS_rank,
                           color = color_group)) +
  geom_segment(aes(x = 1, xend = 2, 
                   y = RRA_rank, yend = CIS_rank),
               size = 1, alpha = 0.7) +
  geom_point(aes(x = 1, y = RRA_rank), size = 3) +
  geom_point(aes(x = 2, y = CIS_rank), size = 3) +
  scale_color_manual(values = c("Top3" = "orange",
                                "Others" = "grey70")) +
  scale_x_continuous(breaks = c(1, 2), 
                     labels = c("RRA_rank", "CIS_rank"),
                     limits = c(0.8, 2.2)) +
  scale_y_reverse() +  # 反转y轴，使rank 1在顶部
  labs(title = "Slope Chart: RRA_rank vs CIS_rank",
       y = "Rank",
       x = "") +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 12, face = "bold"))
print(p)



###—————————————————————————————————###
######RRA显著物种的RRA数值和CIS4方法贡献的环形多轨道图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(tidyverse)

rra_results <- read.csv("4methods_RRA_aggregated_rankings.csv")
method_contributions <- read.csv("CIS_4methods_contributions_absolute.csv")

rra_results_sig <- rra_results[rra_results$Score < 0.05,] 

sig_species_rra_cis <- merge(rra_results_sig,method_contributions,
                             by.x = "Name", by.y = "species")

sig_species_rra_cis <- sig_species_rra_cis %>%
  arrange(Score) 

# 每个方法的贡献值标准化
sig_species_rra_cis <- sig_species_rra_cis %>%
  mutate(across(
    c(SPIS_contribution, TotalInfluence_contribution, RWR_contribution, Similarity_contribution),
    ~ scale(.x)[,1]
  ))

# 取绝对值
sig_species_rra_cis <- sig_species_rra_cis %>%
  mutate(
    SPIS_contribution = abs(SPIS_contribution),
    TotalInfluence_contribution = abs(TotalInfluence_contribution),
    RWR_contribution = abs(RWR_contribution),
    Similarity_contribution = abs(Similarity_contribution)
  )


# 加载必要的包
library(ggplot2)
library(scales)

# 假设你的数据框为 sig_species_rra_cis
# 数据准备
data <- sig_species_rra_cis %>%
  mutate(id = row_number(),
         Name = factor(Name, levels = Name))

# 第一轨道数据准备：四列贡献度数据转换为长格式
track1_data <- data %>%
  select(id, Name, SPIS_contribution, TotalInfluence_contribution, 
         RWR_contribution, Similarity_contribution) %>%
  pivot_longer(cols = c(SPIS_contribution, TotalInfluence_contribution, 
                        RWR_contribution, Similarity_contribution),
               names_to = "Contribution_Type",
               values_to = "Value") %>%
  mutate(Contribution_Type = factor(Contribution_Type, 
                                    levels = c("SPIS_contribution", 
                                               "TotalInfluence_contribution",
                                               "RWR_contribution", 
                                               "Similarity_contribution")))

# 定义颜色
contribution_colors <- c("SPIS_contribution" = "#FFF2B2",
                         "TotalInfluence_contribution" = "#CDBEE6",
                         "RWR_contribution" = "#ED8D5A",
                         "Similarity_contribution" = "#B9D7EA")

# 计算每个物种的堆叠高度（用于pseudo-log转换）
track1_data <- track1_data %>%
  group_by(id) %>%
  mutate(
    # pseudo-log 转换: log10(x + 1)
    Value_log = log10(Value + 1),
    # 计算堆叠位置
    ymax = cumsum(Value_log),
    ymin = lag(ymax, default = 0)
  ) %>%
  ungroup()

# 绘图
p <- ggplot() +
  # 第一轨道：堆叠柱状图
  geom_rect(data = track1_data,
            aes(xmin = id - 0.4, xmax = id + 0.4,
                ymin = ymin + 2, ymax = ymax + 2,  # +3 是内圈半径
                fill = Contribution_Type)) +
  scale_fill_manual(values = contribution_colors,
                    name = "Contribution Type") +
  
  # 第二轨道：气泡图
  geom_point(data = data,
             aes(x = id, y = 1.5,  # y=1.5 是第二轨道的位置
                 size = 3,  # 可以根据需要调整气泡大小
                 color = Score),
             alpha = 0.8) +
  scale_color_gradient(low = "#00468B", high = "#FDAF91",  # 数值小颜色深
                       name = "Score") +
  scale_size_identity() +
  
  # 物种名称标签
  #geom_text(data = data,
  #aes(x = id, y = max(track1_data$ymax) + 3.5,
  #label = Name),
  #size = 3, hjust = 0, angle = 0) +
  
  # 转换为极坐标系统
  coord_polar(theta = "x") +
  
  # 设置y轴范围
  ylim(0, max(track1_data$ymax) + 3) +
  
  # 主题设置
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

# 显示图形
print(p)

# 保存图形
ggsave("RRA_sig_species_RRA_CIS_result_circular_track_plot.pdf", p, 
       width = 12, height = 10)



###—————————————————————————————————###
######RRA全部species的结果+CIS全部species结果######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

rra_CIS <- read.csv("4methods_RRA_CIS.csv")

rra_CIS$CIS_LOG <- log2(rra_CIS$CIS_raw +2)

library(ggplot2)
library(dplyr)

# 数据准备
rra_CIS <- rra_CIS %>%
  mutate(
    # 将Score映射到0-360度
    Angle = scales::rescale(Score, to = c(0, 360)),
    # CIS作为半径
    Radius = CIS_LOG
  )

# 计算Score在0-0.05范围对应的角度范围
score_range <- range(rra_CIS$Score)
angle_threshold <- scales::rescale(c(0, 0.05), 
                                   from = score_range, 
                                   to = c(0, 360))

# 创建背景填充区域的数据
background_data <- data.frame(
  angle_start = angle_threshold[1],
  angle_end = angle_threshold[2],
  radius_max = max(rra_CIS$Radius, na.rm = TRUE) * 1.1
)

# 创建扇形填充的多边形数据
create_sector <- function(angle_start, angle_end, radius_max, n_points = 100) {
  angles <- seq(angle_start, angle_end, length.out = n_points)
  data.frame(
    Angle = c(angle_start, angles, angle_end, angle_start),
    Radius = c(0, rep(radius_max, n_points), 0, 0)
  )
}

# 计算填充区域
score_range <- range(rra_CIS$Score)
angle_threshold <- scales::rescale(c(0, 0.05), 
                                   from = score_range, 
                                   to = c(0, 360))

sector_data <- create_sector(
  angle_start = angle_threshold[1],
  angle_end = angle_threshold[2],
  radius_max = max(rra_CIS$Radius, na.rm = TRUE) * 1.1
)

# 绘图
p <- ggplot() +
  # 扇形背景
  geom_polygon(data = sector_data,
               aes(x = Angle, y = Radius),
               fill = "#f48c73", alpha = 0.4) +
  
  # 数据点
  geom_point(data = rra_CIS %>% 
               mutate(Angle = scales::rescale(Score, to = c(0, 360)),
                      Radius = CIS_LOG),
             aes(x = Angle, y = Radius, color = Score,size = CIS_LOG),
             alpha = 0.7) +
  
  coord_polar(theta = "x") +
  
  scale_color_gradient(low = "#8578a1", high = "#b7ece8") +
  scale_size_continuous(range = c(1, 6)) +
  
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom")+
  labs(
    title = "CIS-RRA_Score",
    x = "Score ",
    y = "CIS "
  )
print(p)

ggsave(filename = "all_species_RRA_CIS_polar_plot.pdf",
       p, width = 7, height = 7)



###—————————————————————————————————###
######Ib–Fn 的局部网络/subnetwork要画吗？######
###—————————————————————————————————###


###—————————————————————————————————###
######RRA去一法，展示63个物种在不同方法组合下的排名流动，桑基图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(RobustRankAggreg)
library(ggplot2)
library(dplyr)


# 读取数据
s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv", check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv", check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv", check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv", check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 准备数据列表
list_SPIS <- s1$species
list_PWA  <- s2$source
list_RWR  <- s3$node
list_EPA  <- s4$species

glist <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)


# 1. 完整的RRA分析（所有4种方法）

rra_full <- aggregateRanks(glist = glist, N = 1204)
rra_full$method <- "Full (4 methods)"


# 2. 留一法（Leave-One-Out）敏感性分析

method_names <- names(glist)
loo_results <- list()

for(i in 1:length(method_names)) {
  # 剔除第i个方法
  excluded_method <- method_names[i]
  remaining_methods <- glist[-i]
  
  # 运行RRA
  rra_temp <- aggregateRanks(glist = remaining_methods, N = 1204)
  rra_temp$method <- paste0("Without ", excluded_method)
  
  loo_results[[excluded_method]] <- rra_temp
}

# 展示物种在不同方法组合下的排名流动，桑基图
library(ggalluvial)
library(viridis)

# 合并所有结果
all_results <- bind_rows(
  rra_full %>% mutate(scenario = "Full"),
  bind_rows(loo_results, .id = "excluded") %>% 
    mutate(scenario = paste0("Excl.", excluded))
)

# 筛选full RRA显著的物种
target_species <- rra_full$Name[rra_full$Score < 0.05]

plot_data <- all_results %>%
  filter(Name %in% target_species) %>%
  group_by(scenario) %>%
  mutate(rank = row_number(Score),
         rank_group = cut(rank, 
                          breaks = c(0, 10, 20, 30, Inf),
                          labels = c("Top 10", "11-20", "21-30", ">30"))) %>%
  ungroup()

plot_data$scenario <- factor(plot_data$scenario,levels = c("Full","Excl.SPIS","Excl.PWA","Excl.RWR","Excl.EPA"))

# 桑基图
p <- ggplot(plot_data,
       aes(x = scenario, stratum = rank_group, alluvium = Name,
           y = 1, fill = rank_group, label = rank_group)) +
  geom_flow(stat = "alluvium", alpha = 0.5) +
  geom_stratum(alpha = 0.5) +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_viridis_d(option = "A",
                       begin = 0.2,
                       end = 0.75,
                       alpha = 0.5) +
  theme_minimal() +
  labs(title = "Species Ranking Flow Across Different Method Combinations",
       x = "", y = "", fill = "Rank Group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        panel.grid = element_blank(),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.y = element_blank(),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p)

ggsave(filename = "RAA_LOO_63_species_rank_sanky.pdf",
       p,width = 7,height = 7)


# 画一直保持在top10的物种的Bump chart排名图

library(ggbump)
library(ggplot2)
library(dplyr)

plot_data <- plot_data %>%
  mutate(highlight = ifelse(Name == "s__Intestinimonas_butyriciproducens", 
                            "target", 
                            "others"))

p3 <- ggplot(plot_data, aes(x = scenario, y = rank,group = Name)) +
  geom_bump(aes(color = highlight), size = 1, smooth = 8,alpha =0.7) +
  geom_point(aes(color = highlight), size = 3,alpha =0.7) +
  scale_y_reverse(breaks = seq(1, max(plot_data$rank), 1)) +
  scale_color_manual(
    values = c("target" = "#8DB3D0", "others" = "#DCE9ED"),
    breaks = c("target", "others")  # 控制图例顺序
  ) +
  theme_minimal() +
  labs(x = "") +
  theme(
    legend.position = "bottom",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_blank()
  )
print(p3)

ggsave(filename = "RRA_LOO_63_species_rank_bump_chart.pdf",
       p3, width = 7, height = 7)


###—————————————————————————————————###
######RRA去一法，展示所有物种的delta rank分布，蜂巢图+箱线图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(RobustRankAggreg)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggbeeswarm)

# 读取数据
s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv", check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv", check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv", check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv", check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 准备数据列表
list_SPIS <- s1$species
list_PWA  <- s2$source
list_RWR  <- s3$node
list_EPA  <- s4$species

glist <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)


# 1. 完整的RRA分析（所有4种方法）

rra_full <- aggregateRanks(glist = glist, N = 1204)
rra_full$method <- "Full (4 methods)"


# 2. 留一法（Leave-One-Out）敏感性分析

method_names <- names(glist)
loo_results <- list()

for(i in 1:length(method_names)) {
  # 剔除第i个方法
  excluded_method <- method_names[i]
  remaining_methods <- glist[-i]
  
  # 运行RRA
  rra_temp <- aggregateRanks(glist = remaining_methods, N = 1204)
  rra_temp$method <- paste0("Without ", excluded_method)
  
  loo_results[[excluded_method]] <- rra_temp
}

# 合并所有情景
loo_df <- bind_rows(loo_results, .id = "excluded") %>%
  mutate(scenario = paste0("Excl.", excluded))

full_df <- rra_full %>%
  mutate(scenario = "Full")

rra_all <- bind_rows(full_df, loo_df)

# 给每个情景生成 rank（按 Score 从小到大）
rra_all <- rra_all %>%
  group_by(scenario) %>%
  arrange(Score, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%
  ungroup()

# 取 Full 的 rank 作为基准，计算 delta
full_rank <- rra_all %>%
  filter(scenario == "Full") %>%
  select(Name, full_rank = rank)

delta_all <- rra_all %>%
  filter(scenario != "Full") %>%
  left_join(full_rank, by = "Name") %>%
  mutate(
    delta = rank - full_rank,        # >0 变差；<0 变好
    abs_delta = abs(delta)
  )

delta_all$scenario <- factor(delta_all$scenario,levels = c("Excl.SPIS","Excl.PWA","Excl.RWR","Excl.EPA"))

# 小提琴+箱线图
p1 <- ggplot(delta_all, aes(x = scenario, y = delta, color = excluded,fill = excluded)) +
  geom_beeswarm(alpha = 0.6,
                cex = 0.8,
                size = 2,
                shape = 21,
                stroke = 0,
                corral = "gutter",        # 核心：限制蜂群范围
                corral.width = 0.6       # 固定蜂群总宽度，0~1之间，按需调0.4~0.8
                ) +
  scale_color_manual(values = c("SPIS" = "#FFF2B2",
                               "PWA" = "#CDBEE6",
                               "RWR" =  "#ED8D5A",
                               "EPA" = "#B9D7EA"))+
  scale_fill_manual(values = c("SPIS" = "#FFF2B2",
                                "PWA" = "#CDBEE6",
                                "RWR" =  "#ED8D5A",
                                "EPA" = "#B9D7EA"))+
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7,
               position = position_dodge(width = 0.75),
               color = "black", fill = "white",
               staplewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = 2,color = "grey") +
  labs(x = NULL, y = "delta rank (LOO - Full)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        panel.grid = element_blank(),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p1)

ggsave(filename = "RAA_LOO_all_species_delta_rank_beeswarm.pdf",
       p1, width = 7,height = 7)


# Rank Bland–Altman 图：看变化发生在哪些排名段，横轴是平均排名，纵轴是 Δrank
# Bland–Altman 图的经典定义是：纵轴画两次测量的差（difference），横轴画两次测量的均值（mean）
delta_all2 <- delta_all %>%
  mutate(mean_rank = (rank + full_rank)/2)

p2 <- ggplot(delta_all2, aes(x = mean_rank, y = abs_delta,color = excluded)) +
  geom_point(alpha = 0.7, size = 0.6) +
  scale_color_manual(values = c("SPIS" = "#FFF2B2",
                                "PWA" = "#CDBEE6",
                                "RWR" =  "#ED8D5A",
                                "EPA" = "#B9D7EA"))+
  geom_smooth(method = "loess", se = TRUE, level = 0.95,
              linewidth = 0.8, color = "black") +
  scale_y_continuous(expand = c(0,0))+
  facet_wrap(~ scenario, ncol = 2) +
  labs(x = "Mean rank (Full & LOO)", y = "delta rank abs") +
  theme_bw()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        panel.grid = element_blank(),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p2)

ggsave(filename = "RAA_LOO_all_species_Rank_Bland_Altman.pdf",
       p2,width = 8,height = 8)



###—————————————————————————————————###
######RRA和PCA整合柱状图，加留一法的结果######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(tidyverse)

rra_results <- read.csv("4methods_RRA_aggregated_rankings.csv")

sig_species <- rra_results$Name[rra_results$Score <0.05]
rra_results <- rra_results[rra_results$Name %in% sig_species,]
rra_results <- rra_results %>%
  mutate(RRA = abs(log10(Score)))

method_contributions <- read.csv("CIS_4methods_contributions_absolute.csv")
method_contributions <- method_contributions[method_contributions$species %in% sig_species,]


# 每个方法的贡献值标准化
method_contributions <- method_contributions %>%
  mutate(across(
    c(SPIS_contribution, TotalInfluence_contribution, RWR_contribution, Similarity_contribution),
    ~ scale(.x)[,1]
  ))

# 取绝对值
method_contributions <- method_contributions %>%
  mutate(
    SPIS_contribution = abs(SPIS_contribution),
    TotalInfluence_contribution = abs(TotalInfluence_contribution),
    RWR_contribution = abs(RWR_contribution),
    Similarity_contribution = abs(Similarity_contribution)
  )

library(RobustRankAggreg)
library(ggplot2)
library(dplyr)

# 读取数据
s1 <- read.csv("SPIS_Fusobacterium_nucleatum.csv", check.names = FALSE)
s2 <- read.csv("indirect_influence_to_Fn_fast.csv", check.names = FALSE)
s3 <- read.csv("rwr_scores_full.csv", check.names = FALSE)
s4 <- read.csv("FN_embeddings_analysis_results/01_all_similarity.csv", check.names = FALSE)

s2 <- s2[s2$type == "species", ]
s3 <- s3[s3$node_type == "species", ]

# 准备数据列表
list_SPIS <- s1$species
list_PWA  <- s2$source
list_RWR  <- s3$node
list_EPA  <- s4$species

glist <- list(SPIS = list_SPIS, PWA = list_PWA, RWR = list_RWR, EPA = list_EPA)


# 1. 完整的RRA分析（所有4种方法）

rra_full <- aggregateRanks(glist = glist, N = 1204)
rra_full$method <- "Full (4 methods)"


# 2. 留一法（Leave-One-Out）敏感性分析

method_names <- names(glist)
loo_results <- list()

for(i in 1:length(method_names)) {
  # 剔除第i个方法
  excluded_method <- method_names[i]
  remaining_methods <- glist[-i]
  
  # 运行RRA
  rra_temp <- aggregateRanks(glist = remaining_methods, N = 1204)
  rra_temp$method <- paste0("Without ", excluded_method)
  
  loo_results[[excluded_method]] <- rra_temp
}

# 合并所有结果
all_results <- bind_rows(
  rra_full %>% mutate(scenario = "Full"),
  bind_rows(loo_results, .id = "excluded") %>% 
    mutate(scenario = paste0("Excl.", excluded))
)

all_results <- all_results %>%
  mutate(LOO_RRA = abs(log10(Score)))

all_results <- all_results[all_results$Name %in% sig_species,]



## 1. 物种顺序（按 RRA 排序；RRA 越小越靠前，想反过来用 desc(RRA)）
sp_order <- rra_results %>% arrange(RRA) %>% pull(Name)

## 2. 分面顺序：RRA、方法贡献、4 个留一法
scenarios <- unique(all_results$scenario)
panel_levels <- c("RRA",
                  "Method contribution",
                  paste0("LOO: ", scenarios))

## 3. 第一个分面：RRA
df_rra <- rra_results %>%
  transmute(Name, value = RRA, panel = "RRA")

## 4. 第二个分面：四种方法贡献（堆叠）
df_contrib <- method_contributions %>%
  select(Name = species,
         SPIS_contribution, TotalInfluence_contribution,
         RWR_contribution, Similarity_contribution) %>%
  pivot_longer(-Name, names_to = "method", values_to = "value") %>%
  mutate(method = sub("_contribution", "", method),
         panel  = "Method contribution")

## 5. 后四个分面：留一法
df_loo <- all_results %>%
  transmute(Name, value = LOO_RRA,
            panel = paste0("LOO: ", scenario))

## 6. 单色柱（RRA + LOO）合并
df_single <- bind_rows(df_rra, df_loo) %>%
  mutate(panel = factor(panel, levels = panel_levels),
         Name  = factor(Name,  levels = sp_order))

df_contrib <- df_contrib %>%
  mutate(panel = factor(panel, levels = panel_levels),
         Name  = factor(Name,  levels = sp_order),
         method = factor(method,
                         levels = c("SPIS", "TotalInfluence", "RWR", "Similarity")))

## 7. 作图
p <- ggplot() +
  geom_col(data = df_single,
           aes(x = Name, y = value),
           fill = "grey50", width = 0.8) +
  geom_col(data = df_contrib,
           aes(x = Name, y = value, fill = method),
           width = 0.8) +
  scale_fill_manual(values = c("SPIS" = "#FFF2B2",
                               "TotalInfluence" = "#CDBEE6",
                               "RWR" =  "#ED8D5A",
                               "Similarity" = "#B9D7EA"))+
  facet_grid(panel ~ ., scales = "free_y", switch = "y") +
  labs(x = "Species", y = NULL) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey90"),
    strip.text.y.left = element_text(angle = 0),
    panel.grid.major.x = element_blank(),
    legend.position = "top"
  )
p

library(ggh4x)

# 修改每个分面的高度
p2 <- p +
  force_panelsizes(rows = unit(c(2, 2, 1, 1, 1, 1, 1), "null"))

p2

ggsave("figure4_A.pdf", p2, width = 14, height = 10)



