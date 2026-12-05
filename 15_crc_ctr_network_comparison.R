
###————————————————————————————————————————###
######构建crc和ctr两个网络######
###————————————————————————————————————————###

setwd("D:/crc/")

# 加载必要的包
library(igraph)
library(ggplot2)
library(ggraph)

#——————————1. 读取数据——————————
# CRC组
crc_cor <- read.table("15_crc_ctr_network/00_species_sparcc_network/crc_species_cor.tsv", header = TRUE, row.names = 1, sep = "\t")
crc_pval <- read.table("15_crc_ctr_network/00_species_sparcc_network/crc_species_pval.tsv", header = TRUE, row.names = 1, sep = "\t")

# 用行名替换列名
colnames(crc_cor) <- rownames(crc_cor)
colnames(crc_pval) <- rownames(crc_pval)

# CTR组
ctr_cor <- read.table("15_crc_ctr_network/00_species_sparcc_network/ctr_species_cor.tsv", header = TRUE, row.names = 1, sep = "\t")
ctr_pval <- read.table("15_crc_ctr_network/00_species_sparcc_network/ctr_species_pval.tsv", header = TRUE, row.names = 1, sep = "\t")

# 用行名替换列名
colnames(ctr_cor) <- rownames(ctr_cor)
colnames(ctr_pval) <- rownames(ctr_pval)


#——————————2. 定义网络构建函数——————————
build_network <- function(cor_matrix, pval_matrix, cor_threshold = 0, pval_threshold = 0.05) {
  
  # 确保矩阵维度一致
  if (!all(dim(cor_matrix) == dim(pval_matrix))) {
    stop("相关性矩阵和p值矩阵维度不一致")
  }
  
  # 创建边列表
  edge_list <- data.frame()
  
  n <- nrow(cor_matrix)
  for (i in 1:(n-1)) {
    for (j in (i+1):n) {
      cor_val <- cor_matrix[i, j]
      pval <- pval_matrix[i, j]
      
      # 应用阈值筛选
      if (!is.na(cor_val) && !is.na(pval) && 
          cor_val > cor_threshold && pval < pval_threshold) {
        
        edge_list <- rbind(edge_list, data.frame(
          from = rownames(cor_matrix)[i],
          to = colnames(cor_matrix)[j],
          correlation = cor_val,
          pvalue = pval
        ))
      }
    }
  }
  
  # 创建igraph对象
  if (nrow(edge_list) > 0) {
    g <- graph_from_data_frame(edge_list, directed = FALSE)
    
    # 添加边属性
    E(g)$weight <- edge_list$correlation
    
    return(list(graph = g, edges = edge_list))
  } else {
    warning("没有符合条件的边")
    return(NULL)
  }
}

#——————————3. 构建两个网络——————————
crc_network <- build_network(crc_cor, crc_pval, cor_threshold = 0, pval_threshold = 0.05)
ctr_network <- build_network(ctr_cor, ctr_pval, cor_threshold = 0, pval_threshold = 0.05)

#——————————方法2: 保存为RDS格式——————————
saveRDS(crc_network, file = "15_crc_ctr_network/00_species_sparcc_network/crc_species_network.rds")
saveRDS(ctr_network, file = "15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.rds")

# 读取方式：
#crc_network <- readRDS("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.rds")
#ctr_network <- readRDS("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.rds")


#——————————方法3: 保存igraph对象（GraphML格式）——————————
if (!is.null(crc_network)) {
  write_graph(crc_network$graph, "15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
}

if (!is.null(ctr_network)) {
  write_graph(ctr_network$graph, "15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")
}

# 读取方式：
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

#——————————方法5: 保存为边列表（CSV/TSV格式）——————————
# 已经在之前的代码中保存了，这里再整理一下
if (!is.null(crc_network)) {
  # 保存边信息
  write.csv(crc_network$edges, "15_crc_ctr_network/00_species_sparcc_network/crc_species_network_edges.csv", 
              row.names = FALSE, quote = FALSE)
  
  # 保存节点信息
  nodes_crc <- data.frame(
    node = V(crc_network$graph)$name,
    degree = degree(crc_network$graph),
    betweenness = betweenness(crc_network$graph),
    closeness = closeness(crc_network$graph)
  )
  write.csv(nodes_crc, "15_crc_ctr_network/00_species_sparcc_network/crc_species_network_nodes.csv", 
              row.names = FALSE, quote = FALSE)
}

if (!is.null(ctr_network)) {
  # 保存边信息
  write.csv(ctr_network$edges, "15_crc_ctr_network/00_species_sparcc_network/ctr_species_network_edges.csv", 
              row.names = FALSE, quote = FALSE)
  
  # 保存节点信息
  nodes_ctr <- data.frame(
    node = V(ctr_network$graph)$name,
    degree = degree(ctr_network$graph),
    betweenness = betweenness(ctr_network$graph),
    closeness = closeness(ctr_network$graph)
  )
  write.csv(nodes_ctr, "15_crc_ctr_network/00_species_sparcc_network/ctr_species_network_nodes.csv", 
              row.names = FALSE, quote = FALSE)
}




###————————————————————————————————————————###
######比较crc和ctr的网络拓扑参数，① Average degree、② Density、③ Clustering coefficient、④ Connected components、⑤ Average shortest path、⑥ Diameter######
###————————————————————————————————————————###
setwd("D:/crc/")

# 加载必要的包
library(igraph)
library(ggplot2)
library(ggrain)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggpubr) 

#————————————1. 读取网络数据————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")
vcount(crc_g)
vcount(ctr_g)

#————————————2. 定义计算网络指标的函数————————————
calculate_network_metrics <- function(g) {
  # 如果网络为空或节点太少，返回NA
  if (vcount(g) < 2) {
    return(list(
      avg_degree = NA,
      density = NA,
      clustering = NA,
      components = NA,
      avg_path = NA,
      diameter = NA
    ))
  }
  
  # ① Average degree
  avg_degree <- mean(degree(g))
  
  # ② Density
  density <- edge_density(g)
  
  # ③ Clustering coefficient
  clustering <- transitivity(g, type = "global")
  
  # ④ Connected components
  components <- components(g)$no
  
  # ⑤ Average shortest path (只在最大连通分量上计算)
  if (is.connected(g)) {
    avg_path <- mean_distance(g)
  } else {
    # 提取最大连通分量
    cl <- clusters(g)
    largest <- which.max(cl$csize)
    g_sub <- induced_subgraph(g, which(cl$membership == largest))
    if (vcount(g_sub) > 1) {
      avg_path <- mean_distance(g_sub)
    } else {
      avg_path <- NA
    }
  }
  
  # ⑥ Diameter (只在最大连通分量上计算)
  if (is.connected(g)) {
    diam <- diameter(g)
  } else {
    cl <- clusters(g)
    largest <- which.max(cl$csize)
    g_sub <- induced_subgraph(g, which(cl$membership == largest))
    if (vcount(g_sub) > 1) {
      diam <- diameter(g_sub)
    } else {
      diam <- NA
    }
  }
  
  return(list(
    avg_degree = avg_degree,
    density = density,
    clustering = clustering,
    components = components,
    avg_path = avg_path,
    diameter = diam
  ))
}

#————————————3. Bootstrap重采样函数————————————
bootstrap_network <- function(g, sample_ratio = 0.8) {
  # 随机抽取80%的节点
  n_nodes <- vcount(g)
  sampled_nodes <- sample(1:n_nodes, size = floor(n_nodes * sample_ratio))
  
  # 构建子图
  g_boot <- induced_subgraph(g, sampled_nodes)
  
  return(g_boot)
}

#————————————4. 执行Bootstrap分析————————————
n_bootstrap <- 100

# 初始化结果数据框
results_crc <- data.frame()
results_ctr <- data.frame()

cat("开始Bootstrap分析...\n")
pb <- txtProgressBar(min = 0, max = n_bootstrap, style = 3)

for (i in 1:n_bootstrap) {
  # CRC网络Bootstrap
  crc_boot <- bootstrap_network(crc_g, 0.8)
  metrics_crc <- calculate_network_metrics(crc_boot)
  results_crc <- rbind(results_crc, as.data.frame(metrics_crc))
  
  # CTR网络Bootstrap
  ctr_boot <- bootstrap_network(ctr_g, 0.8)
  metrics_ctr <- calculate_network_metrics(ctr_boot)
  results_ctr <- rbind(results_ctr, as.data.frame(metrics_ctr))
  
  setTxtProgressBar(pb, i)
}
close(pb)

# 添加分组标签
results_crc$Group <- "CRC"
results_ctr$Group <- "CTR"

# 合并数据
all_results <- rbind(results_crc, results_ctr)

write.csv(all_results, "15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare.csv", row.names = FALSE)

#————————————5. Wilcoxon秩和检验————————————
metrics_names <- c("avg_degree", "density", "clustering", 
                   "components", "avg_path", "diameter")
metrics_labels <- c("Average Degree", "Density", "Clustering Coefficient",
                    "Connected Components", "Average Shortest Path", "Diameter")

wilcox_results <- data.frame()

cat("\n\n===== Wilcoxon检验结果 =====\n")
for (i in 1:length(metrics_names)) {
  metric <- metrics_names[i]
  
  # 提取数据（移除NA值）
  crc_data <- results_crc[[metric]][!is.na(results_crc[[metric]])]
  ctr_data <- results_ctr[[metric]][!is.na(results_ctr[[metric]])]
  
  # Wilcoxon检验
  if (length(crc_data) > 0 && length(ctr_data) > 0) {
    test_result <- wilcox.test(crc_data, ctr_data)
    
    wilcox_results <- rbind(wilcox_results, data.frame(
      Metric = metrics_labels[i],
      CRC_Median = median(crc_data),
      CTR_Median = median(ctr_data),
      P_value = test_result$p.value,
      Significant = ifelse(test_result$p.value < 0.05, "***", 
                           ifelse(test_result$p.value < 0.1, "*", "ns"))
    ))
    
    cat(sprintf("%s: p = %.4f %s\n", 
                metrics_labels[i], 
                test_result$p.value,
                ifelse(test_result$p.value < 0.05, "***", "")))
  }
}

print(wilcox_results)

write.csv(wilcox_results, "15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare_wilcoxon_test_results.csv", row.names = FALSE)


all_results <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare.csv")

#————————————7. 单独绘制每个指标（可选，更清晰）用7的代码画图————————————
all_results <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare.csv")
wilcox_results <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare_wilcoxon_test_results.csv")

metrics_names <- c("avg_degree", "density", "clustering", 
                   "components", "avg_path", "diameter")
metrics_labels <- c("Average Degree", "Density", "Clustering Coefficient",
                    "Connected Components", "Average Shortest Path", "Diameter")

# 转换为长格式
all_results_long <- all_results %>%
  pivot_longer(cols = all_of(metrics_names), 
               names_to = "Metric", 
               values_to = "Value") %>%
  mutate(Metric = factor(Metric, 
                         levels = metrics_names,
                         labels = metrics_labels))

# 为每个指标添加显著性标记
all_results_long <- all_results_long %>%
  left_join(wilcox_results %>% select(Metric, Significant), 
            by = "Metric")

plot_list <- list()

for (i in 1:length(metrics_names)) {
  metric_data <- all_results_long %>% 
    filter(Metric == metrics_labels[i])
  
  sig_label <- unique(metric_data$Significant)
  
  p_single <- ggplot(metric_data, aes(x = Group, y = Value, fill = Group)) +
    geom_rain(alpha = 0.7,
              rain.side = "f1x1",
              id.long.var = "Group") +
    scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    labs(title = metrics_labels[i],
         subtitle = paste0("p-value: ", 
                           format(wilcox_results$P_value[i], digits = 4),
                           " ", sig_label),
         x = "", y = "Value") +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 20, face = "bold", color = "black"),
          axis.text = element_text(size = 20,color = "black"))
  
  plot_list[[i]] <- p_single
}

# 组合所有图
combined_plot <- wrap_plots(plot_list, ncol = 2)
combined_plot

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare_raincloud_individual.pdf", combined_plot, 
       width = 10, height = 15)



###————————————————————————————————————————###
######比较crc和ctr网络,两个网络整体的拓扑参数差异森林图######
###————————————————————————————————————————###
setwd("D:/crc/")

all_results <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare.csv")
wilcox_results <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_compare_wilcoxon_test_results.csv")

# 加载必要的包
library(tidyverse)
library(effsize)

# 从all_results中分离CRC和CTR数据
results_crc <- all_results %>% filter(Group == "CRC")
results_ctr <- all_results %>% filter(Group == "CTR")

library(tidyverse)
library(boot)

# 定义需要分析的指标
metrics <- c("avg_degree", "density", "clustering", "avg_path", "diameter")

# 创建结果存储列表
results_list <- list()

# Bootstrap函数：计算均值差
mean_diff_boot <- function(data, indices, group_var) {
  d <- data[indices, ]
  crc_mean <- mean(d[d$Group == "CRC", group_var], na.rm = TRUE)
  ctr_mean <- mean(d[d$Group == "CTR", group_var], na.rm = TRUE)
  return(crc_mean - ctr_mean)
}

# 合并两个数据框
combined_data <- rbind(results_crc, results_ctr)

# 对每个指标进行分析
for(metric in metrics) {
  # 提取两组数据
  crc_data <- results_crc[[metric]]
  ctr_data <- results_ctr[[metric]]
  
  # 计算均值差作为效应量
  mean_crc <- mean(crc_data, na.rm = TRUE)
  mean_ctr <- mean(ctr_data, na.rm = TRUE)
  effect_size <- mean_crc - mean_ctr
  
  # Wilcoxon检验
  wilcox_test <- wilcox.test(crc_data, ctr_data)
  p_value <- wilcox_test$p.value
  
  # 方法2: 使用传统方法计算标准误和置信区间
  n1 <- length(crc_data)
  n2 <- length(ctr_data)
  sd1 <- sd(crc_data, na.rm = TRUE)
  sd2 <- sd(ctr_data, na.rm = TRUE)
  
  # 标准误
  se_traditional <- sqrt((sd1^2 / n1) + (sd2^2 / n2))
  
  # 95%置信区间
  ci_lower_traditional <- effect_size - 1.96 * se_traditional
  ci_upper_traditional <- effect_size + 1.96 * se_traditional
  
  # 存储结果（这里使用Bootstrap方法）
  results_list[[metric]] <- data.frame(
    Metric = metric,
    Mean_CRC = mean_crc,
    Mean_CTR = mean_ctr,
    Mean_Diff = effect_size,
    SE_traditional = se_traditional,
    CI_lower_trad = ci_lower_traditional,
    CI_upper_trad = ci_upper_traditional,
    p_value = p_value,
    Significant = ifelse(p_value < 0.05, "*", ""),
    stringsAsFactors = FALSE
  )
}

# 合并所有结果
forest_data <- do.call(rbind, results_list)
rownames(forest_data) <- NULL

forest_data$Metric_label <- factor(forest_data$Metric, 
                                   levels = rev(metrics),
                                   labels = rev(c("Average Degree", "Density", 
                                                  "Clustering", "Average Path Length", 
                                                  "Diameter")))

# 方法1: 使用 facet_wrap，每个指标独立的x轴刻度
p2 <- ggplot(forest_data, aes(y = 1, x = Mean_Diff)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.2) +
  geom_errorbarh(aes(xmin = CI_lower_trad, xmax = CI_upper_trad), 
                 width = 0.05, linewidth = 0.2, color = "#b6b3d6") +
  geom_point(size = 5, color = "#b6b3d6", shape = 18) +
  facet_wrap(~ Metric_label, ncol = 5, scales = "free_x") +
  labs(x = "Effect_size (CRC - CTR)", 
       y = "",
       title = "Forest Plot: Mean Differences of Network Metrics",
       subtitle = "Error bars represent 95% confidence intervals (Traditional) | * indicates p < 0.05 (Wilcoxon test)") +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    panel.spacing.x = unit(1.5, "lines"),
    strip.text = element_text(size = 11, face = "bold", margin = margin(b = 10)),
    strip.background = element_rect(fill = "gray95", color = NA)
  )
print(p2)

ggsave(filename = "15_crc_ctr_network/01_species_sparcc_network_compare/bootstrap_crc_ctr_network_metrics_Effect_size_forest_plot.pdf",
       p2,width = 15,height = 3)

# ============ 方法4: 使用patchwork包组合单个图形（最灵活）============
library(patchwork)

# 创建每个指标的单独图形
plot_list <- list()

for(i in 1:nrow(forest_data)) {
  metric_data <- forest_data[i, ]
  
  p_single <- ggplot(metric_data, aes(y = 1, x = Mean_Diff)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.8) +
    geom_errorbarh(aes(xmin = CI_lower_trad, xmax = CI_upper_trad), 
                   height = 0.3, size = 1.2, color = "#D7191C") +
    geom_point(size = 6, color = "#D7191C", shape = 18) +
    labs(x = "Mean Difference", 
         y = "",
         title = as.character(metric_data$Metric_label)) +
    theme_minimal() +
    theme(
      legend.position = "right",
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 20, face = "bold", color = "black"),
      axis.text = element_text(size = 20, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      panel.spacing.x = unit(1.5, "lines"),
      strip.text = element_text(size = 11, face = "bold", margin = margin(b = 10)),
      strip.background = element_rect(fill = "gray95", color = NA),
      plot.margin = margin(10, 10, 10, 10)
    ) 
  
  plot_list[[i]] <- p_single
}

# 组合所有图形
p2_patchwork <- wrap_plots(plot_list, ncol = 5) +
  plot_annotation(
    title = "Forest Plot: Mean Differences of Network Metrics (CRC vs CTR)",
    subtitle = "Error bars represent 95% confidence intervals | * p < 0.05 (Wilcoxon test)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
    )
  )

print(p2_patchwork)


###————————————————————————————————————————###
######比较crc和ctr网络的网络拓扑参数：同配性 (Assortativity)######
###————————————————————————————————————————###
# 加载必要的包
library(igraph)
library(ggplot2)
library(ggdist)
library(ggrain)
library(dplyr)

# 设置随机种子以保证可重复性
set.seed(123)

#————————————1. 读取网络数据————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 2. Bootstrap函数：随机抽样80%节点重建网络并计算同配性
bootstrap_assortativity <- function(graph, n_bootstrap = 100, sample_prop = 0.8) {
  assortativity_values <- numeric(n_bootstrap)
  
  for (i in 1:n_bootstrap) {
    # 随机抽取80%的节点
    n_nodes <- vcount(graph)
    sampled_nodes <- sample(V(graph), size = floor(n_nodes * sample_prop))
    
    # 提取子图
    subgraph <- induced_subgraph(graph, sampled_nodes)
    
    # 计算同配性（度同配性）
    # 如果网络太小或没有边，则返回NA
    if (ecount(subgraph) > 0) {
      assortativity_values[i] <- assortativity_degree(subgraph, directed = FALSE)
    } else {
      assortativity_values[i] <- NA
    }
  }
  
  return(assortativity_values)
}

# 3. 执行Bootstrap分析
cat("开始Bootstrap分析...\n")
crc_assortativity <- bootstrap_assortativity(crc_g, n_bootstrap = 100)
ctr_assortativity <- bootstrap_assortativity(ctr_g, n_bootstrap = 100)

# 移除NA值
crc_assortativity <- crc_assortativity[!is.na(crc_assortativity)]
ctr_assortativity <- ctr_assortativity[!is.na(ctr_assortativity)]

# 4. 描述性统计
cat("\n=== 描述性统计 ===\n")
cat("CRC组同配性:\n")
cat("  Mean:", mean(crc_assortativity), "\n")
cat("  Median:", median(crc_assortativity), "\n")
cat("  SD:", sd(crc_assortativity), "\n")
cat("  Range:", range(crc_assortativity), "\n\n")

cat("CTR组同配性:\n")
cat("  Mean:", mean(ctr_assortativity), "\n")
cat("  Median:", median(ctr_assortativity), "\n")
cat("  SD:", sd(ctr_assortativity), "\n")
cat("  Range:", range(ctr_assortativity), "\n\n")

# 5. Wilcoxon秩和检验
wilcox_result <- wilcox.test(crc_assortativity, ctr_assortativity)
cat("=== Wilcoxon秩和检验 ===\n")
print(wilcox_result)

# 6. 准备数据框用于可视化
plot_data <- data.frame(
  Assortativity = c(crc_assortativity, ctr_assortativity),
  Group = factor(c(rep("CRC", length(crc_assortativity)),
                   rep("CTR", length(ctr_assortativity))),
                 levels = c("CRC", "CTR"))
)

# 7. 绘制云雨图（Raincloud plot）
p2 <- ggplot(plot_data, aes(x = Group, y = Assortativity, fill = Group)) +
  geom_rain(alpha = 0.5,
            rain.side = "f1x1",
            id.long.var = "Group") +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  labs(title = "Assortativity",
       subtitle = paste0("p-value: ", 
                         format(wilcox_result$p.value, digits = 4),
                         " NS"),
       x = "", y = "Value") +
  theme_bw() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))
print(p2)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/Assortativity_bootstrap_compare_raincloud_plot_ggrain.pdf", 
       p2, 
       width = 5, height = 5)

# 8. 保存结果
results <- list(
  crc_assortativity = crc_assortativity,
  ctr_assortativity = ctr_assortativity,
  wilcoxon_test = wilcox_result,
  summary_stats = data.frame(
    Group = c("CRC", "CTR"),
    Mean = c(mean(crc_assortativity), mean(ctr_assortativity)),
    Median = c(median(crc_assortativity), median(ctr_assortativity)),
    SD = c(sd(crc_assortativity), sd(ctr_assortativity))
  )
)

write.csv(results$summary_stats, "summary_statistics.csv", row.names = FALSE)



###————————————————————————————————————————###
######比较crc和ctr网络的K-core分析######
###————————————————————————————————————————###
setwd("D:/crc/")

# 加载必要的包
library(igraph)
library(ggplot2)
library(dplyr)

# 读取网络文件
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

vcount(crc_g)
vcount(ctr_g)

# 计算k-core
crc_coreness <- coreness(crc_g)
ctr_coreness <- coreness(ctr_g)

# 计算每个k-core的节点比例
calculate_kcore_proportion <- function(coreness_values) {
  # 统计每个k值的节点数
  kcore_table <- table(coreness_values)
  
  # 转换为数据框
  df <- data.frame(
    k_core = as.numeric(names(kcore_table)),
    count = as.numeric(kcore_table)
  )
  
  # 计算比例(百分比)
  df$proportion <- (df$count / sum(df$count)) * 100
  
  return(df)
}

# 为两组数据计算比例
crc_df <- calculate_kcore_proportion(crc_coreness)
crc_df$group <- "CRC"

ctr_df <- calculate_kcore_proportion(ctr_coreness)
ctr_df$group <- "CTR"

# 合并数据
combined_df <- rbind(crc_df, ctr_df)

# 在combined_df的基础上创建k-core区间
combined_df_grouped <- combined_df %>%
  mutate(
    k_core_range = case_when(
      k_core >= 31 & k_core <= 35 ~ "31-35",
      k_core >= 36 & k_core <= 40 ~ "36-40",
      k_core >= 41 & k_core <= 45 ~ "41-45",
      k_core >= 46 & k_core <= 50 ~ "46-50",
      TRUE ~ "Other"
    )
  ) %>%
  # 设置区间的顺序
  mutate(k_core_range = factor(k_core_range, 
                               levels = c("31-35", "36-40", "41-45", "46-50","Other")))

# 按组和区间汇总比例
grouped_summary <- combined_df_grouped %>%
  group_by(group, k_core_range) %>%
  summarise(
    total_proportion = sum(proportion),
    node_count = sum(count),
    .groups = 'drop'
  ) %>%
  filter(k_core_range != "Other" | total_proportion > 0)  # 移除空的"Other"类别

# 方法1: 使用facet_wrap分面
p_facet <- ggplot(grouped_summary, aes(x = k_core_range, y = total_proportion, fill = group)) +
  geom_bar(stat = "identity", width = 0.7, show.legend = TRUE,alpha = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", total_proportion)), 
            vjust = -0.5, size = 4) +
  facet_wrap(~ group, ncol = 2) +
  labs(
    x = "k-core range",
    y = "Nodes with maximum k (%)",
    fill = "Group",
    title = "k-core Distribution by Range"
  ) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw()+
  theme(
    legend.position = "top",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 13, face = "bold"),
    strip.text = element_text(size = 13, face = "bold"),
    strip.background = element_rect(fill = "grey90", color = "black"),
    panel.spacing = unit(1, "lines")
  )
print(p_facet)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/kcore_distribution_facet.pdf",
       p_facet, 
       width = 8, height = 5)



###————————————————————————————————————————###
######比较crc和ctr网络,两个网络中节点的度中心性、介数中心性、接近中心性、特征向量中心性、卡兹中心性、 谐波中心性的分布######
###————————————————————————————————————————###
# 加载必要的包
library(igraph)
library(ggplot2)
library(ggbeeswarm)
library(dplyr)
library(ggpubr)
library(tidyr)

# 1. 读取网络数据
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 2. 定义计算中心性的函数
calculate_centralities <- function(graph, group_name) {
  
  # 度中心性
  degree_cent <- degree(graph, mode = "all", normalized = TRUE)
  
  # 介数中心性
  betweenness_cent <- betweenness(graph, normalized = TRUE)
  
  # 接近中心性
  closeness_cent <- closeness(graph, mode = "all", normalized = TRUE)
  
  # 特征向量中心性
  eigen_cent <- eigen_centrality(graph)$vector
  
  # 卡兹中心性 (Katz centrality)
  katz_cent <- alpha_centrality(graph)
  
  # 谐波中心性
  harmonic_cent <- harmonic_centrality(graph, mode = "all", normalized = TRUE)
  
  # 整合成数据框
  centrality_df <- data.frame(
    Node = V(graph)$name,  # 如果没有name属性，用 1:vcount(graph)
    Group = group_name,
    Degree = degree_cent,
    Betweenness = betweenness_cent,
    Closeness = closeness_cent,
    Eigenvector = eigen_cent,
    Katz = katz_cent,
    Harmonic = harmonic_cent
  )
  
  return(centrality_df)
}

# 3. 计算两个网络的中心性
crc_centrality <- calculate_centralities(crc_g, "CRC")
ctr_centrality <- calculate_centralities(ctr_g, "CTR")

# 合并数据
all_centrality <- rbind(crc_centrality, ctr_centrality)

# 4. Wilcoxon检验
centrality_measures <- c("Degree", "Betweenness", "Closeness", 
                         "Eigenvector", "Katz", "Harmonic")

wilcox_results <- data.frame(
  Centrality = character(),
  P_value = numeric(),
  Statistic = numeric(),
  stringsAsFactors = FALSE
)

for (measure in centrality_measures) {
  crc_values <- crc_centrality[[measure]]
  ctr_values <- ctr_centrality[[measure]]
  
  test_result <- wilcox.test(crc_values, ctr_values)
  
  wilcox_results <- rbind(wilcox_results, 
                          data.frame(
                            Centrality = measure,
                            P_value = test_result$p.value,
                            Statistic = test_result$statistic
                          ))
}

# 添加显著性标记
wilcox_results$Significance <- ifelse(wilcox_results$P_value < 0.001, "***",
                                      ifelse(wilcox_results$P_value < 0.01, "**",
                                             ifelse(wilcox_results$P_value < 0.05, "*", "ns")))

print("Wilcoxon检验结果:")
print(wilcox_results)

###————————————————————————可视化——————————————————————————###
all_centrality <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_All_Centrality_data.csv")
wilcox_results <- read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_All_Centrality_wilcoxon_test_results.csv")

centrality_measures <- c("Degree", "Betweenness", "Closeness", 
                         "Eigenvector", "Katz", "Harmonic")

# 5. 数据转换为长格式
all_centrality_long <- all_centrality %>%
  pivot_longer(cols = all_of(centrality_measures), 
               names_to = "Centrality", 
               values_to = "Value")

# 设置分组因子顺序
all_centrality_long$Group <- factor(all_centrality_long$Group, 
                                    levels = c("CRC", "CTR"))

# 6. 绘制蜂巢图
plot_list <- list()

for (measure in centrality_measures) {
  # 筛选当前中心性数据
  plot_data <- all_centrality_long %>% 
    filter(Centrality == measure)
  
  # 获取p值和显著性
  p_val <- wilcox_results$P_value[wilcox_results$Centrality == measure]
  sig <- wilcox_results$Significance[wilcox_results$Centrality == measure]
  
  # 绘图
  p <- ggplot(plot_data, aes(x = Group, y = Value, color = Group)) +
    geom_beeswarm(size = 2, alpha = 0.15, cex = 0.8) +
    #geom_boxplot(alpha = 0.3, outlier.shape = NA, width = 0.3) +
    geom_boxplot(
      width = 0.4,
      outlier.shape = NA,
      coef = 0,            # 将须线设为 IQR 端点（不延长到 1.5*IQR）
      aes(color = Group, fill = Group),           # 无填充
      alpha = 0.7           # 完全透明，也可以保留半透明箱体
    ) +
    scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
    labs(title = paste0(measure, " Centrality"),
         subtitle = paste0("p = ", format(p_val, digits = 3, scientific = TRUE), 
                           " (", sig, ")"),
         x = "Group",
         y = paste0(measure, " Centrality")) +
    theme_bw() +
    theme(
      legend.position = "none",
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 20, face = "bold", color = "black"),
      axis.text = element_text(size = 20,color = "black"),
      plot.subtitle = element_text(hjust = 0.5, size = 10)
    )+
    stat_compare_means(method = "wilcox.test",
                       comparisons = list(c("CRC", "CTR")),
                       label = "p.signif",
                       size = 5)
  
  plot_list[[measure]] <- p
  
  # 保存单个图
  ggsave(filename = paste0("15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_", measure, "_centrality_beeswarm.pdf"), 
         plot = p, 
         width = 5, height = 5)
}

# 7. 组合所有图到一张
library(patchwork)

combined_plot <- wrap_plots(plot_list, ncol = 2)
print(combined_plot)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_All_Centralities_beeswarm_Combined.pdf", 
       plot = combined_plot, 
       width = 10, height = 15)

# 8. 保存结果
# 保存中心性数据
#write.csv(all_centrality, "15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_All_Centrality_data.csv", row.names = FALSE)

# 保存统计检验结果
#write.csv(wilcox_results, "15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_All_Centrality_wilcoxon_test_results.csv", row.names = FALSE)

# 9. 输出描述性统计
summary_stats <- all_centrality_long %>%
  group_by(Group, Centrality) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Min = min(Value, na.rm = TRUE),
    Max = max(Value, na.rm = TRUE),
    .groups = "drop"
  )

print("描述性统计:")
print(summary_stats)

write.csv(summary_stats, "15_crc_ctr_network/01_species_sparcc_network_compare/Nodes_All_Centrality_descriptive_statistics.csv", row.names = FALSE)

print("分析完成！")



###————————————————————————————————————————###
######crc和ctr网络的Keystone taxa comparison######
###————————————————————————————————————————###
setwd("D:/crc/")

# 加载必要的包
library(igraph)
library(tidyverse)
library(ggplot2)
library(ComplexUpset)
library(ggrepel)
library(vegan)      # 新增：adonis2 & betadisper
library(ggpubr)     # 新增：统计标注
library(patchwork)  # 新增：组合图

# 设置随机种子以便重复
set.seed(123)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

#——————————————————————2. Bootstrap函数——————————————————————
bootstrap_network <- function(graph, sample_frac = 0.8, n_bootstrap = 100) {
  
  keystone_list <- list()
  all_results <- list()
  
  for (i in 1:n_bootstrap) {
    # 随机抽取80%的节点
    nodes <- V(graph)$name
    sample_nodes <- sample(nodes, size = floor(length(nodes) * sample_frac))
    
    # 构建子网络
    subgraph <- induced_subgraph(graph, sample_nodes)
    
    # 计算度中心性和中介中心性
    degree_cent <- degree(subgraph)
    between_cent <- betweenness(subgraph)
    
    # 创建数据框
    centrality_df <- data.frame(
      node = V(subgraph)$name,
      degree = degree_cent,
      betweenness = between_cent
    )
    
    # 计算阈值（前10%）
    degree_threshold <- quantile(degree_cent, 0.9)
    between_threshold <- quantile(between_cent, 0.9)
    
    # 筛选关键节点（两个指标都在前10%）
    keystone <- centrality_df %>%
      filter(degree >= degree_threshold & betweenness >= between_threshold) %>%
      pull(node)
    
    keystone_list[[i]] <- keystone
    all_results[[i]] <- centrality_df %>%
      mutate(bootstrap_id = i,
             is_keystone = node %in% keystone)
  }
  
  return(list(keystone_list = keystone_list, 
              all_results = all_results))
}

#——————————————————————3. 执行Bootstrap——————————————————————
cat("开始CRC网络Bootstrap分析...\n")
crc_bootstrap <- bootstrap_network(crc_g, sample_frac = 0.8, n_bootstrap = 100)

cat("开始CTR网络Bootstrap分析...\n")
ctr_bootstrap <- bootstrap_network(ctr_g, sample_frac = 0.8, n_bootstrap = 100)

#——————————————————————4. 统计关键节点出现频率——————————————————————
# CRC keystone频率
crc_keystone_freq <- table(unlist(crc_bootstrap$keystone_list))
crc_keystone_df <- data.frame(
  node = names(crc_keystone_freq),
  frequency = as.numeric(crc_keystone_freq),
  group = "CRC"
) %>% arrange(desc(frequency))

# CTR keystone频率
ctr_keystone_freq <- table(unlist(ctr_bootstrap$keystone_list))
ctr_keystone_df <- data.frame(
  node = names(ctr_keystone_freq),
  frequency = as.numeric(ctr_keystone_freq),
  group = "CTR"
) %>% arrange(desc(frequency))

# 输出Top keystone taxa
cat("\n=== CRC Top 20 Keystone Taxa ===\n")
print(head(crc_keystone_df, 20))

cat("\n=== CTR Top 20 Keystone Taxa ===\n")
print(head(ctr_keystone_df, 20))

#——————————————————————5. 准备PCA数据——————————————————————
# 创建存在/缺失矩阵
all_nodes_crc <- unique(unlist(crc_bootstrap$keystone_list))
all_nodes_ctr <- unique(unlist(ctr_bootstrap$keystone_list))

# CRC presence/absence矩阵
crc_matrix <- matrix(0, nrow = 100, ncol = length(all_nodes_crc))
colnames(crc_matrix) <- all_nodes_crc
rownames(crc_matrix) <- paste0("CRC_BS", 1:100)

for (i in 1:100) {
  present_nodes <- crc_bootstrap$keystone_list[[i]]
  crc_matrix[i, present_nodes] <- 1
}

# CTR presence/absence矩阵
ctr_matrix <- matrix(0, nrow = 100, ncol = length(all_nodes_ctr))
colnames(ctr_matrix) <- all_nodes_ctr
rownames(ctr_matrix) <- paste0("CTR_BS", 1:100)

for (i in 1:100) {
  present_nodes <- ctr_bootstrap$keystone_list[[i]]
  ctr_matrix[i, present_nodes] <- 1
}

# 合并矩阵（填充缺失列）
all_nodes <- unique(c(all_nodes_crc, all_nodes_ctr))
combined_matrix <- matrix(0, nrow = 200, ncol = length(all_nodes))
colnames(combined_matrix) <- all_nodes
rownames(combined_matrix) <- c(rownames(crc_matrix), rownames(ctr_matrix))

combined_matrix[1:100, colnames(crc_matrix)] <- crc_matrix
combined_matrix[101:200, colnames(ctr_matrix)] <- ctr_matrix

#——————————————————————6. PCA分析及组间差异统计检验——————————————————————
# 6.1 PCA分析
pca_result <- prcomp(combined_matrix, scale. = TRUE, center = TRUE)

pca_data <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Group = factor(c(rep("CRC", 100), rep("CTR", 100))),
  Bootstrap_ID = c(1:100, 1:100)
)

var_explained <- summary(pca_result)$importance[2, 1:2] * 100

#——————————————————————6.2 PERMANOVA检验（首选方法）——————————————————————
# 基于Jaccard距离（presence/absence二元数据的标准做法）
group_factor <- pca_data$Group

jaccard_dist  <- vegdist(combined_matrix, method = "jaccard", binary = TRUE)
adonis_result <- adonis2(jaccard_dist ~ group_factor, permutations = 999)

print(adonis_result)

adonis_R2 <- round(adonis_result$R2[1], 3)
adonis_p  <- adonis_result$`Pr(>F)`[1]

#——————————————————————6.3 PERMDISP检验（PERMANOVA的前提假设）——————————————————————
# 检验两组离散度（组内变异性）是否相同
betadisp        <- betadisper(jaccard_dist, group_factor)
permdisp_result <- permutest(betadisp, permutations = 999)

print(permdisp_result)

permdisp_p <- permdisp_result$tab$`Pr(>F)`[1]

#——————————————————————6.4 MANOVA检验（备选：基于PC1+PC2得分）——————————————————————
manova_fit <- manova(cbind(PC1, PC2) ~ Group, data = pca_data)
manova_p   <- summary(manova_fit)$stats["Group", "Pr(>F)"]

#——————————————————————6.5 单变量检验（PC1、PC2分别比较，Wilcoxon）——————————————————————
wilcox_PC1 <- wilcox.test(PC1 ~ Group, data = pca_data)$p.value
wilcox_PC2 <- wilcox.test(PC2 ~ Group, data = pca_data)$p.value

#——————————————————————p值格式化函数——————————————————————
format_p <- function(p) {
  if (p < 0.001) return("italic(P) < 0.001")
  else return(paste0("italic(P) == '", formatC(p, digits = 3, format = "f"), "'"))
}

#——————————————————————打印所有检验结果——————————————————————
cat("\n===== 统计检验结果汇总 =====\n")
cat(sprintf("PERMANOVA (Jaccard):  R² = %.3f, P %s\n",
            adonis_R2, ifelse(adonis_p < 0.001, "< 0.001", sprintf("= %.3f", adonis_p))))
cat(sprintf("PERMDISP (离散度检验): P %s\n",
            ifelse(permdisp_p < 0.001, "< 0.001", sprintf("= %.3f", permdisp_p))))
cat(sprintf("MANOVA (PC1+PC2):    P %s\n",
            ifelse(manova_p < 0.001, "< 0.001", sprintf("= %.3f", manova_p))))
cat(sprintf("Wilcoxon PC1:        P %s\n",
            ifelse(wilcox_PC1 < 0.001, "< 0.001", sprintf("= %.3f", wilcox_PC1))))
cat(sprintf("Wilcoxon PC2:        P %s\n",
            ifelse(wilcox_PC2 < 0.001, "< 0.001", sprintf("= %.3f", wilcox_PC2))))

#——————————————————————7. 绘制PCA图——————————————————————
#——————————————————————7b. 增强版：PCA + PC轴箱线图（各自标注Wilcoxon P值）——————————————————————
# 构建统计结果标签（使用plotmath格式便于显示斜体P）
stat_label <- sprintf("PERMANOVA: italic(R)^{2} == '%.3f'",
                      adonis_R2, format_p(adonis_p))
disp_label <- sprintf("PERMDISP: %s", format_p(permdisp_p))

# 标注位置（左上角）
x_pos <- min(pca_data$PC1)
y_pos <- max(pca_data$PC2)

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 1.5, alpha = 0.7) +
  stat_ellipse(level = 0.95, linewidth = 2) +
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  annotate("text", x = x_pos, y = y_pos,
           label = paste0(stat_label, "\n", disp_label),
           parse = TRUE,
           hjust = 0, vjust = 1, size = 5) +
  labs(
    title = "PCA of Keystone Taxa Variability",
    subtitle = "Bootstrap Analysis (n=100)",
    x = paste0("PC1 (", round(var_explained[1], 2), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 2), "%)")
  ) +
  theme_bw() +
  theme(
    legend.position = "top",
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black")
  )
p_pca 


# PC1箱线图
p_box_pc1 <- ggplot(pca_data, aes(x = Group, y = PC1, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5, aes(color = Group)) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     label.x.npc = "center", size = 4) +
  labs(y = paste0("PC1 (", round(var_explained[1], 2), "%)")) +
  coord_flip()+
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))
p_box_pc1

# PC2箱线图
p_box_pc2 <- ggplot(pca_data, aes(x = Group, y = PC2, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5,aes(color = Group)) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  scale_color_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")) +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     label.x.npc = "center", size = 4) +
  labs(y = paste0("PC2 (", round(var_explained[2], 2), "%)")) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))
p_box_pc2

# 组合图：左PCA，右上PC1箱线图，右下PC2箱线图
p_combined <- p_pca + (p_box_pc1 / p_box_pc2) +
  plot_layout(widths = c(2, 1))

p_combined <- (p_box_pc1 / p_pca) | p_box_pc2 +
  plot_layout(
    widths = c(2, 1),
    heights = c(1, 1.5)
  )

print(p_combined)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/keystone_PCA_variability.pdf", 
       p_combined,
       width = 7, height = 7.2)

#——————————————————————8. 准备ComplexUpset数据——————————————————————
# 筛选频率>=10的关键节点用于UpSet图
crc_frequent <- crc_keystone_df %>% filter(frequency >= 10) %>% pull(node)
ctr_frequent <- ctr_keystone_df %>% filter(frequency >= 10) %>% pull(node)

# 创建所有频繁keystone节点列表
all_frequent_nodes <- unique(c(crc_frequent, ctr_frequent))

# ComplexUpset需要list格式的数据
upset_list_data <- list(
  CRC = crc_frequent,
  CTR = ctr_frequent
)

# 也可以创建带频率信息的数据框
upset_data <- data.frame(
  Taxa = all_frequent_nodes,
  CRC = all_frequent_nodes %in% crc_frequent,
  CTR = all_frequent_nodes %in% ctr_frequent
)

# 添加频率信息
upset_data <- upset_data %>%
  left_join(crc_keystone_df %>% select(node, CRC_freq = frequency), 
            by = c("Taxa" = "node")) %>%
  left_join(ctr_keystone_df %>% select(node, CTR_freq = frequency), 
            by = c("Taxa" = "node")) %>%
  replace_na(list(CRC_freq = 0, CTR_freq = 0)) %>%
  mutate(total_freq = CRC_freq + CTR_freq)

#——————————————————————9. 使用ComplexUpset绘制基础UpSet图（目前用这一版的代码画图）——————————————————————
p_upset_basic <- upset(
  upset_data,
  intersect = c('CRC', 'CTR'),
  name = 'Keystone Taxa',
  width_ratio = 0.5,
  base_annotations = list(
    'Intersection size' = intersection_size(
      counts = TRUE,
      width = 0.7,
      mapping = aes(fill = "bars_color")
    ) + 
      scale_fill_manual(values = c('bars_color' = '#AABCDB'), guide = 'none') +
      theme(panel.grid.major = element_blank(),
            panel.grid.minor = element_blank())
  ),
  set_sizes = (
    upset_set_size(geom = geom_bar(width = 0.3))
    + geom_text(aes(label = ..count..), hjust = 1.1, stat = 'count', size = 4)
    + theme(axis.text.x = element_text(angle = 0))
  ),
  themes = upset_default_themes(text = element_text(size = 12))
)
print(p_upset_basic) 

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/UpSet_keystone_taxa_basic.pdf", p_upset_basic)

#——————————————————————10. 绘制增强版UpSet图（带频率注释）——————————————————————
p_upset_enhanced <- upset(
  upset_data,
  intersect = c('CRC', 'CTR'),
  name = 'Keystone Taxa',
  width_ratio = 0.5,
  
  # 主条形图 - 交集大小
  base_annotations = list(
    'Intersection Size' = intersection_size(
      counts = TRUE,
      width = 0.7,
      mapping = aes(fill = 'Sets')
    ) + 
      scale_fill_manual(
        values = c('Sets' = '#5E4FA2'),
        guide = 'none'
      ) +
      labs(y = 'Intersection Size') +
      theme_bw() +
      theme(
        panel.grid.major.y = element_line(color = 'grey90'),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(size = 11)
      )
  ),
  
  # 添加额外注释 - 平均频率
  annotations = list(
    'Average Frequency' = list(
      aes = aes(x = intersection, y = total_freq),
      geom = list(
        geom_boxplot(na.rm = TRUE, fill = '#91D1C2', alpha = 0.6),
        geom_jitter(na.rm = TRUE, alpha = 0.3, size = 1, color = '#E64B35')
      )
    )
  ),
  
  # 集合大小条形图
  set_sizes = (
    upset_set_size(
      geom = geom_bar(
        aes(fill = group, x = group),
        width = 0.3
      ),
      mapping = aes(fill = group)
    ) +
      scale_fill_manual(
        values = c('CRC' = '#E64B35', 'CTR' = '#4DBBD5'),
        guide = 'none'
      ) +
      geom_text(
        aes(label = ..count..), 
        hjust = 1.2, 
        stat = 'count', 
        size = 4
      ) +
      labs(y = 'Set Size') +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 0))
  ),
  
  # 排序方式
  sort_sets = FALSE,
  sort_intersections = 'descending',
  
  # 主题设置
  themes = upset_default_themes(
    text = element_text(size = 12)
  )
)

#ggsave("UpSet_keystone_taxa_enhanced.pdf", p_upset_enhanced, width = 10, height = 8)

#——————————————————————11. 绘制带查询高亮的UpSet图（目前用这一版的代码画图）——————————————————————
p_upset_query <- upset(
  upset_data,
  intersect = c('CRC', 'CTR'),
  name = 'Keystone Taxa',
  width_ratio = 0.5,
  
  base_annotations = list(
    'Intersection Size' = intersection_size(
      counts = TRUE,
      width = 0.7,
      mapping = aes(fill = 'bars_color')
    ) + 
      scale_fill_manual(
        values = c(
          'CRC only' = "#f6b5c6",
          'CTR only' = "#A8D5BA",
          'Shared' = '#c9211a',
          'bars_color' = 'grey60'
        ),
        guide = 'none'
      )
  ),
  
  # 查询特定交集
  queries = list(
    upset_query(
      intersect = c('CRC'),
      only_components = c('intersections_matrix', 'Intersection Size'),
      color = "#f6b5c6",
      fill = "#f6b5c6"
    ),
    upset_query(
      intersect = c('CTR'),
      only_components = c('intersections_matrix', 'Intersection Size'),
      color = "#A8D5BA",
      fill = "#A8D5BA"
    ),
    upset_query(
      intersect = c('CRC', 'CTR'),
      only_components = c('intersections_matrix', 'Intersection Size'),
      color = '#db4b46',
      fill = '#db4b46'
    )
  ),
  
  set_sizes = upset_set_size(geom = geom_bar(width = 0.3)) +
    theme(axis.text.x = element_text(angle = 0))
)
print(p_upset_query)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/UpSet_keystone_taxa_query.pdf", 
       p_upset_query,
       width = 4.5, height = 5.6)

#——————————————————————12. 输出统计摘要——————————————————————
cat("\n=== 统计摘要 ===\n")
cat("CRC唯一keystone taxa:", sum(upset_data$CRC == TRUE & upset_data$CTR == FALSE), "\n")
cat("CTR唯一keystone taxa:", sum(upset_data$CRC == FALSE & upset_data$CTR == TRUE), "\n")
cat("共同keystone taxa:", sum(upset_data$CRC == TRUE & upset_data$CTR == TRUE), "\n")

# 保存共同和特异性keystone taxa（带频率信息）
shared_taxa <- upset_data %>% 
  filter(CRC == TRUE & CTR == TRUE) %>%
  arrange(desc(total_freq))

crc_specific <- upset_data %>% 
  filter(CRC == TRUE & CTR == FALSE) %>%
  arrange(desc(CRC_freq))

ctr_specific <- upset_data %>% 
  filter(CRC == FALSE & CTR == TRUE) %>%
  arrange(desc(CTR_freq))

write.csv(shared_taxa, "15_crc_ctr_network/01_species_sparcc_network_compare/crc_ctr_shared_keystone_taxa.csv", row.names = FALSE)
write.csv(crc_specific, "15_crc_ctr_network/01_species_sparcc_network_compare/CRC_specific_keystone_taxa.csv", row.names = FALSE)
write.csv(ctr_specific, "15_crc_ctr_network/01_species_sparcc_network_compare/CTR_specific_keystone_taxa.csv", row.names = FALSE)

#—————————————————————13. 绘制频率分布图(展示出现频率top的物种，但是并不重要，先不画)—————————————————————
freq_combined <- rbind(crc_keystone_df, ctr_keystone_df)

# 筛选Top 30节点
top_taxa <- freq_combined %>%
  group_by(node) %>%
  summarise(max_freq = max(frequency)) %>%
  arrange(desc(max_freq)) %>%
  head(30) %>%
  pull(node)

p_freq <- freq_combined %>%
  filter(node %in% top_taxa) %>%
  ggplot(aes(x = reorder(node, frequency), y = frequency, fill = group)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("CRC" = "#E64B35", "CTR" = "#4DBBD5")) +
  labs(
    title = "Top 30 Keystone Taxa Frequency Distribution",
    x = "Taxa",
    y = "Frequency (out of 100 bootstraps)",
    fill = "Group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.y = element_blank()
  )
p_freq

#ggsave("Keystone_frequency_distribution.pdf", p_freq, width = 10, height = 12)



###————————————————————————————————————————###
######crc和ctr网络的Network rewiring，比较crc和ctr网络的边######
###————————————————————————————————————————###
setwd("D:/crc/")

# 安装并加载必要的包

library(igraph)
library(circlize)
library(dplyr)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 2. 提取边列表
get_edge_list <- function(g) {
  el <- as_edgelist(g, names = TRUE)
  # 确保边的方向一致（无向图处理）
  el_sorted <- t(apply(el, 1, sort))
  edge_names <- paste(el_sorted[,1], el_sorted[,2], sep = "_")
  return(edge_names)
}

crc_edges <- get_edge_list(crc_g)
ctr_edges <- get_edge_list(ctr_g)

# 3. 计算边的分类
shared_edges <- intersect(crc_edges, ctr_edges)  # 共享边
lost_edges <- setdiff(ctr_edges, crc_edges)      # CTR中有但CRC中无（丢失）
new_edges <- setdiff(crc_edges, ctr_edges)       # CRC中有但CTR中无（新增）

# 4. 计算Jaccard系数
jaccard <- length(shared_edges) / length(union(crc_edges, ctr_edges))

# 5. 打印统计结果
cat("=== 网络边统计 ===\n")
cat("CTR edges:", length(ctr_edges), "\n")
cat("CRC edges:", length(crc_edges), "\n")
cat("Shared edges:", length(shared_edges), "\n")
cat("Lost edges:", length(lost_edges), "\n")
cat("New edges:", length(new_edges), "\n")
cat("Jaccard coefficient:", round(jaccard, 4), "\n\n")

# 6. 创建统计数据框
edge_stats <- data.frame(
  Category = c("Shared", "Lost", "New"),
  Count = c(length(shared_edges), length(lost_edges), length(new_edges)),
  Percentage = c(
    length(shared_edges) / length(ctr_edges) * 100,
    length(lost_edges) / length(ctr_edges) * 100,
    length(new_edges) / length(crc_edges) * 100
  )
)
print(edge_stats)

# 7. 准备Chord diagram数据
# 方法A: 展示边的流动（CTR -> CRC）
create_chord_matrix <- function(shared, lost, new_e) {
  # 创建邻接矩阵
  mat <- matrix(0, nrow = 2, ncol = 2,
                dimnames = list(c("CTR", "CRC"), c("CTR", "CRC")))
  
  mat["CTR", "CRC"] <- length(shared)  # 保留的边
  mat["CTR", "CTR"] <- length(lost)     # 丢失的边（自循环表示）
  mat["CRC", "CRC"] <- length(new_e)    # 新增的边（自循环表示）
  
  return(mat)
}

chord_mat <- create_chord_matrix(shared_edges, lost_edges, new_edges)

# 8. 绘制Chord diagram
pdf("15_crc_ctr_network/01_species_sparcc_network_compare/network_edge_chord_diagram.pdf", width = 8, height = 8)

# 设置颜色
grid_colors <- c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")
link_colors <- c(
  "CTR-CRC" = "#FFD700",  # 共享边-金色
  "CTR-CTR" = "#377EB8",  # 丢失边-蓝色
  "CRC-CRC" = "#FF7F00"   # 新增边-橙色
)

# 绘制基础弦图
chordDiagram(
  chord_mat,
  grid.col = grid_colors,
  transparency = 0.3,
  annotationTrack = "grid",
  preAllocateTracks = list(track.height = 0.3)
)

# 添加标签
circos.track(
  track.index = 1,
  panel.fun = function(x, y) {
    circos.text(
      CELL_META$xcenter,
      CELL_META$ylim[1],
      CELL_META$sector.index,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 1.2,
      font = 2
    )
  },
  bg.border = NA
)

# 添加标题
title("Network Rewiring: CTR vs CRC", cex.main = 1.5)
legend("bottomleft",
       legend = c(
         paste("Shared:", length(shared_edges)),
         paste("Lost:", length(lost_edges)),
         paste("New:", length(new_edges)),
         paste("Jaccard:", round(jaccard, 3))
       ),
       bty = "n",
       cex = 1.1)

circos.clear()
dev.off()

# 10. 保存结果(先不保存)
write.csv(edge_stats, "15_crc_ctr_network/01_species_sparcc_network_compare/edge_statistics.csv", row.names = FALSE)

# 保存边列表
write.table(shared_edges, "shared_edges.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(lost_edges, "lost_edges.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(new_edges, "new_edges.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)

cat("\n分析完成！文件已保存。\n")

# 方法B: 使用eulerr (更精确的比例)

library(eulerr)
library(polylabelr)

fit <- euler(list(CTR = ctr_edges, CRC = crc_edges))

pdf("15_crc_ctr_network/01_species_sparcc_network_compare/network_edge_euler_diagram.pdf", width = 8, height = 8)
plot(fit,
     fills = list(fill = c("#4DAF4A", "#E41A1C"), alpha = 0.5),
     labels = list(cex = 1.5, font = 2),
     quantities = list(cex = 1.3),
     main = "CTR vs CRC Edge Comparison")
dev.off()



###————————————————————————————————————————###
######比较crc和ctr网络的Network robustness，Random Attack+Betweenness Attack######
###————————————————————————————————————————###
# 加载必要的包
library(igraph)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrain)
library(patchwork)

# 设置随机种子以保证可重复性
set.seed(123)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

#——————————————————————2. 定义攻击函数——————————————————————
# 计算LCC大小
get_lcc_size <- function(g) {
  if (vcount(g) == 0) return(0)
  comps <- components(g)
  return(max(comps$csize))
}

# Random Attack
random_attack <- function(g, removal_steps = seq(0, 1, 0.01)) {
  n <- vcount(g)
  lcc_sizes <- numeric(length(removal_steps))
  
  node_order <- sample(1:n)
  
  for (i in 1:length(removal_steps)) {
    num_remove <- floor(removal_steps[i] * n)
    if (num_remove == 0) {
      lcc_sizes[i] <- get_lcc_size(g)
    } else if (num_remove >= n) {
      lcc_sizes[i] <- 0
    } else {
      g_temp <- delete_vertices(g, node_order[1:num_remove])
      lcc_sizes[i] <- get_lcc_size(g_temp)
    }
  }
  
  return(data.frame(
    removed_pct = removal_steps * 100,
    lcc_size = lcc_sizes,
    lcc_pct = lcc_sizes / n * 100
  ))
}

# Betweenness Attack
betweenness_attack <- function(g, removal_steps = seq(0, 1, 0.01)) {
  n <- vcount(g)
  lcc_sizes <- numeric(length(removal_steps))
  
  # 计算介数中心性
  btw <- betweenness(g)
  node_order <- order(btw, decreasing = TRUE)
  
  for (i in 1:length(removal_steps)) {
    num_remove <- floor(removal_steps[i] * n)
    if (num_remove == 0) {
      lcc_sizes[i] <- get_lcc_size(g)
    } else if (num_remove >= n) {
      lcc_sizes[i] <- 0
    } else {
      g_temp <- delete_vertices(g, node_order[1:num_remove])
      lcc_sizes[i] <- get_lcc_size(g_temp)
    }
  }
  
  return(data.frame(
    removed_pct = removal_steps * 100,
    lcc_size = lcc_sizes,
    lcc_pct = lcc_sizes / n * 100
  ))
}

#——————————————————————3. 计算NR50和渗流阈值——————————————————————
calculate_metrics <- function(attack_result) {
  n_initial <- attack_result$lcc_size[1]
  
  # NR50: LCC减少到初始值50%所需的节点移除百分比
  target_lcc <- n_initial / 2
  nr50_idx <- which(attack_result$lcc_size <= target_lcc)[1]
  nr50 <- ifelse(is.na(nr50_idx), NA, attack_result$removed_pct[nr50_idx])
  
  # 渗流阈值pc: LCC降至1或0的点
  pc_idx <- which(attack_result$lcc_size <= 1)[1]
  pc <- ifelse(is.na(pc_idx), NA, attack_result$removed_pct[pc_idx])
  
  return(list(nr50 = nr50, pc = pc))
}

#——————————————————————4. Bootstrap抽样函数——————————————————————
bootstrap_network <- function(g, sample_frac = 0.8) {
  n <- vcount(g)
  sampled_nodes <- sample(1:n, size = floor(n * sample_frac), replace = FALSE)
  g_sub <- induced_subgraph(g, sampled_nodes)
  return(g_sub)
}

#——————————————————————5. 主分析函数——————————————————————
perform_analysis <- function(g, n_bootstrap = 100, network_name = "Network") {
  results_random <- list()
  results_betweenness <- list()
  metrics_random <- data.frame()
  metrics_betweenness <- data.frame()
  
  cat(paste("分析", network_name, "...\n"))
  
  # 分析原始网络
  cat("  原始网络分析...\n")
  original_random <- random_attack(g)
  original_betweenness <- betweenness_attack(g)
  
  original_random$bootstrap_id <- 0
  original_betweenness$bootstrap_id <- 0
  
  metrics_orig_rand <- calculate_metrics(original_random)
  metrics_orig_btw <- calculate_metrics(original_betweenness)
  
  # Bootstrap分析
  for (i in 1:n_bootstrap) {
    if (i %% 20 == 0) cat(paste("  Bootstrap", i, "/", n_bootstrap, "\n"))
    
    # 抽样网络
    g_boot <- bootstrap_network(g)
    
    # Random attack
    result_rand <- random_attack(g_boot)
    result_rand$bootstrap_id <- i
    results_random[[i]] <- result_rand
    
    metrics_rand <- calculate_metrics(result_rand)
    metrics_random <- rbind(metrics_random, data.frame(
      bootstrap_id = i,
      nr50 = metrics_rand$nr50,
      pc = metrics_rand$pc
    ))
    
    # Betweenness attack
    result_btw <- betweenness_attack(g_boot)
    result_btw$bootstrap_id <- i
    results_betweenness[[i]] <- result_btw
    
    metrics_btw <- calculate_metrics(result_btw)
    metrics_betweenness <- rbind(metrics_betweenness, data.frame(
      bootstrap_id = i,
      nr50 = metrics_btw$nr50,
      pc = metrics_btw$pc
    ))
  }
  
  # 合并结果
  all_random <- do.call(rbind, c(list(original_random), results_random))
  all_betweenness <- do.call(rbind, c(list(original_betweenness), results_betweenness))
  
  # 添加原始网络指标
  metrics_random <- rbind(
    data.frame(bootstrap_id = 0, nr50 = metrics_orig_rand$nr50, pc = metrics_orig_rand$pc),
    metrics_random
  )
  metrics_betweenness <- rbind(
    data.frame(bootstrap_id = 0, nr50 = metrics_orig_btw$nr50, pc = metrics_orig_btw$pc),
    metrics_betweenness
  )
  
  return(list(
    lcc_random = all_random,
    lcc_betweenness = all_betweenness,
    metrics_random = metrics_random,
    metrics_betweenness = metrics_betweenness
  ))
}

#——————————————————————6. 执行分析——————————————————————
cat("开始分析CRC网络...\n")
crc_results <- perform_analysis(crc_g, n_bootstrap = 100, network_name = "CRC")

cat("\n开始分析CTR网络...\n")
ctr_results <- perform_analysis(ctr_g, n_bootstrap = 100, network_name = "CTR")

#——————————————————————7. 准备绘图数据——————————————————————
# 合并指标数据
metrics_combined <- rbind(
  crc_results$metrics_random %>% mutate(network = "CRC", attack = "Random"),
  crc_results$metrics_betweenness %>% mutate(network = "CRC", attack = "Betweenness"),
  ctr_results$metrics_random %>% mutate(network = "CTR", attack = "Random"),
  ctr_results$metrics_betweenness %>% mutate(network = "CTR", attack = "Betweenness")
)

# 只保留bootstrap样本（不包括原始网络）
metrics_bootstrap <- metrics_combined %>% filter(bootstrap_id > 0)

#——————————————————————8. Wilcoxon检验——————————————————————
cat("\n=== Wilcoxon检验结果 ===\n")

# Random Attack - NR50
wilcox_rand_nr50 <- wilcox.test(
  metrics_bootstrap %>% filter(network == "CRC", attack == "Random") %>% pull(nr50),
  metrics_bootstrap %>% filter(network == "CTR", attack == "Random") %>% pull(nr50)
)
cat("\nRandom Attack - NR50:\n")
print(wilcox_rand_nr50)

# Random Attack - pc
wilcox_rand_pc <- wilcox.test(
  metrics_bootstrap %>% filter(network == "CRC", attack == "Random") %>% pull(pc),
  metrics_bootstrap %>% filter(network == "CTR", attack == "Random") %>% pull(pc)
)
cat("\nRandom Attack - pc:\n")
print(wilcox_rand_pc)

# Betweenness Attack - NR50
wilcox_btw_nr50 <- wilcox.test(
  metrics_bootstrap %>% filter(network == "CRC", attack == "Betweenness") %>% pull(nr50),
  metrics_bootstrap %>% filter(network == "CTR", attack == "Betweenness") %>% pull(nr50)
)
cat("\nBetweenness Attack - NR50:\n")
print(wilcox_btw_nr50)

# Betweenness Attack - pc
wilcox_btw_pc <- wilcox.test(
  metrics_bootstrap %>% filter(network == "CRC", attack == "Betweenness") %>% pull(pc),
  metrics_bootstrap %>% filter(network == "CTR", attack == "Betweenness") %>% pull(pc)
)
cat("\nBetweenness Attack - pc:\n")
print(wilcox_btw_pc)

#——————————————————————9. 绘制云雨图——————————————————————
# 自定义主题
theme_custom <- theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# Random Attack - NR50
p_rand_nr50 <- ggplot(metrics_bootstrap %>% filter(attack == "Random"), 
                      aes(x = network, y = nr50, fill = network)) +
  geom_rain(alpha = 0.5, rain.side = 'f2x2', 
            boxplot.args = list(color = "black", outlier.shape = NA),
            violin.args = list(alpha = 0.3, color = NA)) +
  scale_fill_manual(values = c("CRC" = "#E64B35", "CTR" = "#4DBBD5")) +
  labs(title = "Random Attack - NR50",
       x = "", y = "NR50 (%)") +
  theme_bw()+
  annotate("text", x = 1.5, y = max(metrics_bootstrap$nr50, na.rm = TRUE),
           label = paste0("p = ", format.pval(wilcox_rand_nr50$p.value, digits = 3)),
           size = 4)

# Random Attack - pc
p_rand_pc <- ggplot(metrics_bootstrap %>% filter(attack == "Random"), 
                    aes(x = network, y = pc, fill = network)) +
  geom_rain(alpha = 0.5, rain.side = 'f2x2',
            boxplot.args = list(color = "black", outlier.shape = NA),
            violin.args = list(alpha = 0.3, color = NA)) +
  scale_fill_manual(values = c("CRC" = "#E64B35", "CTR" = "#4DBBD5")) +
  labs(title = "Random Attack - pc",
       x = "", y = "Percolation Threshold (%)") +
  theme_bw()+
  annotate("text", x = 1.5, y = max(metrics_bootstrap$pc, na.rm = TRUE),
           label = paste0("p = ", format.pval(wilcox_rand_pc$p.value, digits = 3)),
           size = 4)

# Betweenness Attack - NR50
p_btw_nr50 <- ggplot(metrics_bootstrap %>% filter(attack == "Betweenness"), 
                     aes(x = network, y = nr50, fill = network)) +
  geom_rain(alpha = 0.5, rain.side = 'f2x2',
            boxplot.args = list(color = "black", outlier.shape = NA),
            violin.args = list(alpha = 0.3, color = NA)) +
  scale_fill_manual(values = c("CRC" = "#E64B35", "CTR" = "#4DBBD5")) +
  labs(title = "Betweenness Attack - NR50",
       x = "", y = "NR50 (%)") +
  theme_bw()+
  annotate("text", x = 1.5, y = max(metrics_bootstrap$nr50, na.rm = TRUE),
           label = paste0("p = ", format.pval(wilcox_btw_nr50$p.value, digits = 3)),
           size = 4)

# Betweenness Attack - pc
p_btw_pc <- ggplot(metrics_bootstrap %>% filter(attack == "Betweenness"), 
                   aes(x = network, y = pc, fill = network)) +
  geom_rain(alpha = 0.5, rain.side = 'f2x2',
            boxplot.args = list(color = "black", outlier.shape = NA),
            violin.args = list(alpha = 0.3, color = NA)) +
  scale_fill_manual(values = c("CRC" = "#E64B35", "CTR" = "#4DBBD5")) +
  labs(title = "Betweenness Attack - pc",
       x = "", y = "Percolation Threshold (%)") +
  theme_bw()+
  annotate("text", x = 1.5, y = max(metrics_bootstrap$pc, na.rm = TRUE),
           label = paste0("p = ", format.pval(wilcox_btw_pc$p.value, digits = 3)),
           size = 4)

# 组合云雨图
raincloud_plot <- (p_rand_nr50 | p_rand_pc) / (p_btw_nr50 | p_btw_pc) +
  plot_annotation(title = "Network Robustness Metrics: CRC vs CTR",
                  theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))

# 保存云雨图
ggsave("raincloud_plots.pdf", raincloud_plot)

#——————————————————————10. 绘制LCC Decay Curves——————————————————————
# 准备标记点数据的函数
prepare_markers <- function(lcc_data, metrics_data) {
  markers <- data.frame()
  
  for (bid in unique(lcc_data$bootstrap_id)) {
    lcc_subset <- lcc_data %>% filter(bootstrap_id == bid)
    metrics_subset <- metrics_data %>% filter(bootstrap_id == bid)
    
    if (nrow(metrics_subset) > 0) {
      # NR50标记
      if (!is.na(metrics_subset$nr50)) {
        nr50_row <- lcc_subset %>% 
          filter(abs(removed_pct - metrics_subset$nr50) == min(abs(removed_pct - metrics_subset$nr50))) %>%
          slice(1)
        if (nrow(nr50_row) > 0) {
          markers <- rbind(markers, data.frame(
            bootstrap_id = bid,
            removed_pct = nr50_row$removed_pct,
            lcc_pct = nr50_row$lcc_pct,
            type = "NR50"
          ))
        }
      }
      
      # pc标记
      if (!is.na(metrics_subset$pc)) {
        pc_row <- lcc_subset %>% 
          filter(abs(removed_pct - metrics_subset$pc) == min(abs(removed_pct - metrics_subset$pc))) %>%
          slice(1)
        if (nrow(pc_row) > 0) {
          markers <- rbind(markers, data.frame(
            bootstrap_id = bid,
            removed_pct = pc_row$removed_pct,
            lcc_pct = pc_row$lcc_pct,
            type = "pc"
          ))
        }
      }
    }
  }
  
  return(markers)
}

# CRC - Random Attack
markers_crc_rand <- prepare_markers(crc_results$lcc_random, crc_results$metrics_random)

p_crc_rand <- ggplot() +
  # Bootstrap网络的LCC曲线（半透明）
  geom_line(data = crc_results$lcc_random %>% filter(bootstrap_id > 0),
            aes(x = removed_pct, y = lcc_pct, group = bootstrap_id),
            color = "#E64B35", alpha = 0.1) +
  # 原始网络的LCC曲线（粗线）
  geom_line(data = crc_results$lcc_random %>% filter(bootstrap_id == 0),
            aes(x = removed_pct, y = lcc_pct),
            color = "#E64B35", linewidth = 1.5) +
  # NR50标记（圆圈）
  geom_point(data = markers_crc_rand %>% filter(type == "NR50"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 1, color = "blue", size = 2, stroke = 1) +
  # pc标记（叉号）
  geom_point(data = markers_crc_rand %>% filter(type == "pc"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 4, color = "red", size = 2, stroke = 1) +
  labs(title = "CRC - Random Attack",
       x = "Removed Nodes (%)", y = "Largest Connected Component (%)") +
  theme_bw() +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100))

# CRC - Betweenness Attack
markers_crc_btw <- prepare_markers(crc_results$lcc_betweenness, crc_results$metrics_betweenness)

p_crc_btw <- ggplot() +
  geom_line(data = crc_results$lcc_betweenness %>% filter(bootstrap_id > 0),
            aes(x = removed_pct, y = lcc_pct, group = bootstrap_id),
            color = "#E64B35", alpha = 0.1) +
  geom_line(data = crc_results$lcc_betweenness %>% filter(bootstrap_id == 0),
            aes(x = removed_pct, y = lcc_pct),
            color = "#E64B35", linewidth = 1.5) +
  geom_point(data = markers_crc_btw %>% filter(type == "NR50"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 1, color = "blue", size = 2, stroke = 1) +
  geom_point(data = markers_crc_btw %>% filter(type == "pc"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 4, color = "red", size = 2, stroke = 1) +
  labs(title = "CRC - Betweenness Attack",
       x = "Removed Nodes (%)", y = "Largest Connected Component (%)") +
  theme_bw() +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100))

# CTR - Random Attack
markers_ctr_rand <- prepare_markers(ctr_results$lcc_random, ctr_results$metrics_random)

p_ctr_rand <- ggplot() +
  geom_line(data = ctr_results$lcc_random %>% filter(bootstrap_id > 0),
            aes(x = removed_pct, y = lcc_pct, group = bootstrap_id),
            color = "#4DBBD5", alpha = 0.1) +
  geom_line(data = ctr_results$lcc_random %>% filter(bootstrap_id == 0),
            aes(x = removed_pct, y = lcc_pct),
            color = "#4DBBD5", linewidth = 1.5) +
  geom_point(data = markers_ctr_rand %>% filter(type == "NR50"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 1, color = "blue", size = 2, stroke = 1) +
  geom_point(data = markers_ctr_rand %>% filter(type == "pc"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 4, color = "red", size = 2, stroke = 1) +
  labs(title = "CTR - Random Attack",
       x = "Removed Nodes (%)", y = "Largest Connected Component (%)") +
  theme_bw() +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100))

# CTR - Betweenness Attack
markers_ctr_btw <- prepare_markers(ctr_results$lcc_betweenness, ctr_results$metrics_betweenness)

p_ctr_btw <- ggplot() +
  geom_line(data = ctr_results$lcc_betweenness %>% filter(bootstrap_id > 0),
            aes(x = removed_pct, y = lcc_pct, group = bootstrap_id),
            color = "#4DBBD5", alpha = 0.1) +
  geom_line(data = ctr_results$lcc_betweenness %>% filter(bootstrap_id == 0),
            aes(x = removed_pct, y = lcc_pct),
            color = "#4DBBD5", linewidth = 1.5) +
  geom_point(data = markers_ctr_btw %>% filter(type == "NR50"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 1, color = "blue", size = 2, stroke = 1) +
  geom_point(data = markers_ctr_btw %>% filter(type == "pc"),
             aes(x = removed_pct, y = lcc_pct),
             shape = 4, color = "red", size = 2, stroke = 1) +
  labs(title = "CTR - Betweenness Attack",
       x = "Removed Nodes (%)", y = "Largest Connected Component (%)") +
  theme_bw() +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100))

# 组合LCC Decay曲线
lcc_plot <- (p_crc_rand | p_crc_btw) / (p_ctr_rand | p_ctr_btw) +
  plot_annotation(
    title = "LCC Decay Curves with Bootstrap Resampling",
    subtitle = "Thick line: original network; Thin lines: 100 bootstrap samples; O: NR50; X: Percolation threshold",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5)
    )
  )

lcc_plot

# 保存LCC Decay图

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/lcc_decay_curves_Betweenness_Random.pdf", lcc_plot)



###————————————————————————————————————————###
######比较crc和ctr网络的Network robustness，Degree Attack######
###————————————————————————————————————————###
# 加载必要的包
library(igraph)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggdist)
library(gghalves)
library(patchwork)

# 设置随机种子以保证结果可重复
set.seed(123)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

#——————————————————————2. 定义核心函数——————————————————————

# 计算LCC大小的函数
calc_lcc_size <- function(g) {
  if (vcount(g) == 0) return(0)
  comps <- components(g)
  return(max(comps$csize))
}

# Degree attack函数：返回LCC decay curve
degree_attack <- function(g) {
  n <- vcount(g)
  if (n == 0) return(data.frame(removed_pct = 0, lcc_size = 0, lcc_pct = 0))
  
  # 按度数排序节点
  degrees <- degree(g)
  sorted_nodes <- order(degrees, decreasing = TRUE)
  
  # 记录结果
  removed_pct <- seq(0, 100, by = 1)
  lcc_sizes <- numeric(length(removed_pct))
  
  g_temp <- g
  initial_size <- vcount(g)
  
  for (i in seq_along(removed_pct)) {
    pct <- removed_pct[i]
    n_remove <- floor(initial_size * pct / 100)
    
    if (n_remove == 0) {
      lcc_sizes[i] <- calc_lcc_size(g_temp)
    } else if (n_remove >= initial_size) {
      lcc_sizes[i] <- 0
    } else {
      nodes_to_remove <- sorted_nodes[1:n_remove]
      g_temp <- delete_vertices(g, nodes_to_remove)
      lcc_sizes[i] <- calc_lcc_size(g_temp)
    }
  }
  
  lcc_pct <- (lcc_sizes / initial_size) * 100
  
  return(data.frame(
    removed_pct = removed_pct,
    lcc_size = lcc_sizes,
    lcc_pct = lcc_pct
  ))
}

# 计算NR50的函数
calc_nr50 <- function(decay_df) {
  initial_lcc <- decay_df$lcc_pct[1]
  target <- initial_lcc / 2
  
  idx <- which(decay_df$lcc_pct <= target)
  if (length(idx) == 0) return(100)
  
  return(decay_df$removed_pct[min(idx)])
}

# 计算渗流阈值pc的函数（LCC降到1%以下）
calc_pc <- function(decay_df) {
  idx <- which(decay_df$lcc_pct <= 1)
  if (length(idx) == 0) return(100)
  
  return(decay_df$removed_pct[min(idx)])
}

# Bootstrap采样函数
bootstrap_sample <- function(g, sample_frac = 0.8) {
  n <- vcount(g)
  sampled_nodes <- sample(1:n, size = floor(n * sample_frac), replace = FALSE)
  return(induced_subgraph(g, sampled_nodes))
}

#——————————————————————3. Bootstrap分析——————————————————————
n_bootstrap <- 100

# 存储结果
results_list <- list()

# 对CRC网络进行bootstrap
cat("Processing CRC network...\n")
for (i in 1:n_bootstrap) {
  if (i %% 10 == 0) cat("  Bootstrap iteration:", i, "\n")
  
  g_boot <- bootstrap_sample(crc_g, 0.8)
  decay_df <- degree_attack(g_boot)
  nr50 <- calc_nr50(decay_df)
  pc <- calc_pc(decay_df)
  
  results_list[[paste0("CRC_", i)]] <- list(
    group = "CRC",
    iteration = i,
    decay_df = decay_df,
    nr50 = nr50,
    pc = pc
  )
}

# 对CTR网络进行bootstrap
cat("Processing CTR network...\n")
for (i in 1:n_bootstrap) {
  if (i %% 10 == 0) cat("  Bootstrap iteration:", i, "\n")
  
  g_boot <- bootstrap_sample(ctr_g, 0.8)
  decay_df <- degree_attack(g_boot)
  nr50 <- calc_nr50(decay_df)
  pc <- calc_pc(decay_df)
  
  results_list[[paste0("CTR_", i)]] <- list(
    group = "CTR",
    iteration = i,
    decay_df = decay_df,
    nr50 = nr50,
    pc = pc
  )
}

#——————————————————————4. 整理数据——————————————————————

# 提取NR50和pc的数据框
metrics_df <- do.call(rbind, lapply(results_list, function(x) {
  data.frame(
    group = x$group,
    iteration = x$iteration,
    nr50 = x$nr50,
    pc = x$pc
  )
}))

#——————————————————————5. 统计检验 (Wilcoxon test)——————————————————————
cat("\n===== Statistical Tests =====\n")

# NR50比较
wilcox_nr50 <- wilcox.test(nr50 ~ group, data = metrics_df)
cat("\nNR50 Wilcoxon test:\n")
print(wilcox_nr50)

# pc比较
wilcox_pc <- wilcox.test(pc ~ group, data = metrics_df)
cat("\nPercolation threshold (pc) Wilcoxon test:\n")
print(wilcox_pc)

# 描述性统计
cat("\n===== Descriptive Statistics =====\n")
summary_stats <- metrics_df %>%
  group_by(group) %>%
  summarise(
    NR50_mean = mean(nr50),
    NR50_sd = sd(nr50),
    NR50_median = median(nr50),
    pc_mean = mean(pc),
    pc_sd = sd(pc),
    pc_median = median(pc)
  )
print(summary_stats)

#——————————————————————6. 云雨图 (Raincloud plots)——————————————————————

# NR50云雨图
p_nr50 <- ggplot(metrics_df, aes(x = group, y = nr50, fill = group)) +
  # 半小提琴图
  ggdist::stat_halfeye(
    adjust = 0.5,
    width = 0.6,
    .width = 0,
    justification = -0.2,
    point_colour = NA
  ) +
  # 箱线图
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    alpha = 0.5
  ) +
  # 散点
  geom_point(
    size = 1.3,
    alpha = 0.3,
    position = position_jitter(seed = 1, width = 0.1)
  ) +
  scale_fill_manual(values = c("CRC" = "#E69F00", "CTR" = "#56B4E9")) +
  labs(
    title = "NR50 Distribution",
    subtitle = paste0("Wilcoxon p = ", format.pval(wilcox_nr50$p.value, digits = 3)),
    x = "Group",
    y = "NR50 (%)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# pc云雨图
p_pc <- ggplot(metrics_df, aes(x = group, y = pc, fill = group)) +
  ggdist::stat_halfeye(
    adjust = 0.5,
    width = 0.6,
    .width = 0,
    justification = -0.2,
    point_colour = NA
  ) +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    alpha = 0.5
  ) +
  geom_point(
    size = 1.3,
    alpha = 0.3,
    position = position_jitter(seed = 1, width = 0.1)
  ) +
  scale_fill_manual(values = c("CRC" = "#E69F00", "CTR" = "#56B4E9")) +
  labs(
    title = "Percolation Threshold (pc) Distribution",
    subtitle = paste0("Wilcoxon p = ", format.pval(wilcox_pc$p.value, digits = 3)),
    x = "Group",
    y = "pc (%)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# 组合云雨图
combined_raincloud <- p_nr50 + p_pc + 
  plot_annotation(
    title = "Network Robustness Metrics (Bootstrap n=100)",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
  )

ggsave("raincloud_plots.pdf", combined_raincloud)
print(combined_raincloud)

#——————————————————————7. LCC Decay Curves——————————————————————

# 计算原始网络的decay curve
cat("\nCalculating decay curves for original networks...\n")
crc_original_decay <- degree_attack(crc_g)
crc_original_decay$group <- "CRC"
crc_original_decay$type <- "Original"
crc_original_nr50 <- calc_nr50(crc_original_decay)
crc_original_pc <- calc_pc(crc_original_decay)

ctr_original_decay <- degree_attack(ctr_g)
ctr_original_decay$group <- "CTR"
ctr_original_decay$type <- "Original"
ctr_original_nr50 <- calc_nr50(ctr_original_decay)
ctr_original_pc <- calc_pc(ctr_original_decay)

# 整理bootstrap的decay curves
bootstrap_decay_list <- lapply(results_list, function(x) {
  df <- x$decay_df
  df$group <- x$group
  df$iteration <- x$iteration
  df$type <- "Bootstrap"
  return(df)
})

bootstrap_decay_df <- do.call(rbind, bootstrap_decay_list)

# 合并原始网络和bootstrap网络的decay curves
original_decay_df <- rbind(crc_original_decay, ctr_original_decay)
all_decay_df <-bind_rows(
  bootstrap_decay_df,
  original_decay_df
)

# 准备标记点数据（NR50和pc）
# Bootstrap的标记点
bootstrap_markers <- do.call(rbind, lapply(results_list, function(x) {
  decay_df <- x$decay_df
  
  # NR50点
  nr50_idx <- which.min(abs(decay_df$removed_pct - x$nr50))
  nr50_point <- data.frame(
    group = x$group,
    iteration = x$iteration,
    type = "Bootstrap",
    marker_type = "NR50",
    removed_pct = decay_df$removed_pct[nr50_idx],
    lcc_pct = decay_df$lcc_pct[nr50_idx]
  )
  
  # pc点
  pc_idx <- which.min(abs(decay_df$removed_pct - x$pc))
  pc_point <- data.frame(
    group = x$group,
    iteration = x$iteration,
    type = "Bootstrap",
    marker_type = "pc",
    removed_pct = decay_df$removed_pct[pc_idx],
    lcc_pct = decay_df$lcc_pct[pc_idx]
  )
  
  rbind(nr50_point, pc_point)
}))

# 原始网络的标记点
original_markers <- rbind(
  # CRC NR50
  data.frame(
    group = "CRC",
    iteration = NA,
    type = "Original",
    marker_type = "NR50",
    removed_pct = crc_original_nr50,
    lcc_pct = crc_original_decay$lcc_pct[which.min(abs(crc_original_decay$removed_pct - crc_original_nr50))]
  ),
  # CRC pc
  data.frame(
    group = "CRC",
    iteration = NA,
    type = "Original",
    marker_type = "pc",
    removed_pct = crc_original_pc,
    lcc_pct = crc_original_decay$lcc_pct[which.min(abs(crc_original_decay$removed_pct - crc_original_pc))]
  ),
  # CTR NR50
  data.frame(
    group = "CTR",
    iteration = NA,
    type = "Original",
    marker_type = "NR50",
    removed_pct = ctr_original_nr50,
    lcc_pct = ctr_original_decay$lcc_pct[which.min(abs(ctr_original_decay$removed_pct - ctr_original_nr50))]
  ),
  # CTR pc
  data.frame(
    group = "CTR",
    iteration = NA,
    type = "Original",
    marker_type = "pc",
    removed_pct = ctr_original_pc,
    lcc_pct = ctr_original_decay$lcc_pct[which.min(abs(ctr_original_decay$removed_pct - ctr_original_pc))]
  )
)

all_markers <- rbind(bootstrap_markers, original_markers)

#——————————————————————8. 绘制LCC Decay Curves——————————————————————

# CRC网络的LCC decay curve
p_decay_crc <- ggplot() +
  # Bootstrap曲线（半透明）
  geom_line(
    data = subset(all_decay_df, group == "CRC" & type == "Bootstrap"),
    aes(x = removed_pct, y = lcc_pct, group = iteration),
    alpha = 0.1,
    color = "#E69F00"
  ) +
  # 原始网络曲线（加粗）
  geom_line(
    data = subset(all_decay_df, group == "CRC" & type == "Original"),
    aes(x = removed_pct, y = lcc_pct),
    color = "#E69F00",
    size = 1.5
  ) +
  # Bootstrap的NR50标记（小圆圈）
  geom_point(
    data = subset(all_markers, group == "CRC" & type == "Bootstrap" & marker_type == "NR50"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 1,
    color = "#E69F00",
    alpha = 0.3,
    size = 1.5
  ) +
  # Bootstrap的pc标记（小叉号）
  geom_point(
    data = subset(all_markers, group == "CRC" & type == "Bootstrap" & marker_type == "pc"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 4,
    color = "#E69F00",
    alpha = 0.3,
    size = 1.5
  ) +
  # 原始网络的NR50标记（大圆圈）
  geom_point(
    data = subset(all_markers, group == "CRC" & type == "Original" & marker_type == "NR50"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 1,
    color = "#E69F00",
    size = 4,
    stroke = 1.5
  ) +
  # 原始网络的pc标记（大叉号）
  geom_point(
    data = subset(all_markers, group == "CRC" & type == "Original" & marker_type == "pc"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 4,
    color = "#E69F00",
    size = 4,
    stroke = 1.5
  ) +
  labs(
    title = "CRC Network - LCC Decay Curve",
    subtitle = paste0("Original NR50 = ", round(crc_original_nr50, 2), 
                      "%, pc = ", round(crc_original_pc, 2), "%"),
    x = "Removed Nodes (%)",
    y = "Largest Connected Component (%)"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# CTR网络的LCC decay curve
p_decay_ctr <- ggplot() +
  geom_line(
    data = subset(all_decay_df, group == "CTR" & type == "Bootstrap"),
    aes(x = removed_pct, y = lcc_pct, group = iteration),
    alpha = 0.1,
    color = "#56B4E9"
  ) +
  geom_line(
    data = subset(all_decay_df, group == "CTR" & type == "Original"),
    aes(x = removed_pct, y = lcc_pct),
    color = "#56B4E9",
    size = 1.5
  ) +
  geom_point(
    data = subset(all_markers, group == "CTR" & type == "Bootstrap" & marker_type == "NR50"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 1,
    color = "#56B4E9",
    alpha = 0.3,
    size = 1.5
  ) +
  geom_point(
    data = subset(all_markers, group == "CTR" & type == "Bootstrap" & marker_type == "pc"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 4,
    color = "#56B4E9",
    alpha = 0.3,
    size = 1.5
  ) +
  geom_point(
    data = subset(all_markers, group == "CTR" & type == "Original" & marker_type == "NR50"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 1,
    color = "#56B4E9",
    size = 4,
    stroke = 1.5
  ) +
  geom_point(
    data = subset(all_markers, group == "CTR" & type == "Original" & marker_type == "pc"),
    aes(x = removed_pct, y = lcc_pct),
    shape = 4,
    color = "#56B4E9",
    size = 4,
    stroke = 1.5
  ) +
  labs(
    title = "CTR Network - LCC Decay Curve",
    subtitle = paste0("Original NR50 = ", round(ctr_original_nr50, 2), 
                      "%, pc = ", round(ctr_original_pc, 2), "%"),
    x = "Removed Nodes (%)",
    y = "Largest Connected Component (%)"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# 组合decay curves
combined_decay <- p_decay_crc / p_decay_ctr +
  plot_annotation(
    title = "LCC Decay Curves under Degree Attack",
    caption = "Circles: NR50; Crosses: Percolation threshold (pc)\nBold line: Original network; Thin lines: Bootstrap samples",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.caption = element_text(hjust = 0.5)
    )
  )
print(combined_decay)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/lcc_decay_curves_Degree.pdf", combined_decay,width = 5, height = 8)



###————————————————————————————————————————###
######100次80%抽样比较crc和ctr网络的模块度，无显著差异，这块的结果不放######
###————————————————————————————————————————###
library(igraph)        # 网络分析
library(tidyverse)     # 数据处理
library(ggplot2)       # 绘图
library(ggrain)        # 云雨图
library(ggdist)        # 分布可视化
library(rstatix)       # 统计检验

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

cat("CRC网络节点数:", vcount(crc_g), ", 边数:", ecount(crc_g), "\n")
cat("CTR网络节点数:", vcount(ctr_g), ", 边数:", ecount(ctr_g), "\n\n")


# 2. Bootstrap函数：随机抽样80%并计算模块度
bootstrap_modularity_louvain <- function(graph, n_bootstrap = 100, sample_prop = 0.8) {
  modularity_values <- numeric(n_bootstrap)
  n_nodes <- vcount(graph)
  
  cat("开始Bootstrap分析，共", n_bootstrap, "次迭代\n")
  
  for (i in 1:n_bootstrap) {
    # 随机抽取80%的节点
    sampled_nodes <- sample(1:n_nodes, size = floor(n_nodes * sample_prop))
    
    # 构建子图
    subgraph <- induced_subgraph(graph, sampled_nodes)
    
    # 确保子图是连通的或处理孤立节点
    # 移除孤立节点（度为0的节点）
    degrees <- degree(subgraph)
    connected_nodes <- which(degrees > 0)
    
    if (length(connected_nodes) > 0) {
      subgraph_clean <- induced_subgraph(subgraph, connected_nodes)
      
      # 使用Louvain算法进行社区检测
      communities <- cluster_louvain(subgraph_clean)
      modularity_values[i] <- modularity(communities)
    } else {
      modularity_values[i] <- NA
      warning(paste("第", i, "次迭代：子图无连通节点"))
    }
    
    # 进度提示
    if (i %% 10 == 0) {
      cat("完成", i, "/", n_bootstrap, "次bootstrap (", 
          round(i/n_bootstrap*100, 1), "%)\n")
    }
  }
  
  # 移除NA值
  modularity_values <- modularity_values[!is.na(modularity_values)]
  
  cat("完成！有效结果数:", length(modularity_values), "\n\n")
  
  return(modularity_values)
}


# 3. 执行Bootstrap分析
set.seed(123)  # 设置随机种子以保证可重复性

cat("=" %>% rep(50) %>% paste(collapse = ""), "\n")
cat("开始CRC网络Bootstrap分析\n")
cat("=" %>% rep(50) %>% paste(collapse = ""), "\n")
crc_modularity <- bootstrap_modularity_louvain(crc_g, n_bootstrap = 100, sample_prop = 0.8)

cat("=" %>% rep(50) %>% paste(collapse = ""), "\n")
cat("开始CTR网络Bootstrap分析\n")
cat("=" %>% rep(50) %>% paste(collapse = ""), "\n")
ctr_modularity <- bootstrap_modularity_louvain(ctr_g, n_bootstrap = 100, sample_prop = 0.8)


# 4. 整理数据
results_df <- data.frame(
  Group = c(rep("CRC", length(crc_modularity)), 
            rep("CTR", length(ctr_modularity))),
  Modularity = c(crc_modularity, ctr_modularity)
)


# 5. 统计分析
wilcox_result <- wilcox.test(crc_modularity, ctr_modularity, paired = FALSE)

cat("\n=== Wilcoxon检验结果 ===\n")
print(wilcox_result)

summary_stats <- results_df %>%
  group_by(Group) %>%
  summarise(
    N = n(),
    Mean = mean(Modularity),
    Median = median(Modularity),
    SD = sd(Modularity),
    Min = min(Modularity),
    Max = max(Modularity)
  )

cat("\n=== 描述性统计 ===\n")
print(summary_stats)

# 显著性标注
sig_label <- case_when(
  wilcox_result$p.value < 0.001 ~ "***",
  wilcox_result$p.value < 0.01 ~ "**",
  wilcox_result$p.value < 0.05 ~ "*",
  TRUE ~ "ns"
)


# 6. 使用ggrain绘制云雨图

# 方法1: 标准云雨图（推荐）
p1 <- ggplot(results_df, aes(x = Group, y = Modularity, fill = Group)) +
  geom_rain(
    alpha = 0.5,
    rain.side = 'f1x1',      # 雨点在两侧
    boxplot.args = list(color = "black", outlier.shape = NA),
    violin.args = list(color = NA, alpha = 0.7)
  ) +
  scale_fill_manual(values = c("CRC" ="#f6b5c6", "CTR" = "#A8D5BA")) +
  labs(
    title = "CRC vs CTR 网络模块度比较 (Louvain算法)",
    subtitle = paste0("Wilcoxon检验: p = ", 
                      format.pval(wilcox_result$p.value, digits = 3),
                      " (", sig_label, ")"),
    y = "Modularity"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black")
  )



###————————————————————————————————————————###
######不抽样比较crc和ctr网络的模块度、模块数量与规模（中观视角）######
###————————————————————————————————————————###
setwd("D:/crc/")
# 安装必要的包（如果尚未安装）
# install.packages(c("igraph", "Matrix", "ggplot2"))
library(igraph)
library(Matrix)
library(ggplot2)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

cat("疾病网络 (CRC) 节点数:", vcount(crc_g), "边数:", ecount(crc_g), "\n")
cat("对照网络 (CTR) 节点数:", vcount(ctr_g), "边数:", ecount(ctr_g), "\n")


# 2.1 模块度与社区划分 (Louvain 算法)
# 设置随机种子保证结果可重复
set.seed(123) 

# 使用 Louvain 算法
comm_crc <- cluster_louvain(crc_g)
comm_ctr <- cluster_louvain(ctr_g)

# 如果你的 igraph 版本较新，也可以使用更先进的 Leiden 算法：
# comm_crc <- cluster_leiden(crc_g, objective_function = "modularity")

# 提取并比较最大模块度 (Modularity)
mod_crc <- modularity(comm_crc)
mod_ctr <- modularity(comm_ctr)

cat("\n--- 模块度比较 ---\n")
cat("CRC 模块度:", mod_crc, "\n")
cat("CTR 模块度:", mod_ctr, "\n")
# 解读：分数越高，模块化越清晰。疾病状态下分数骤降代表模块崩溃（系统混乱）。


# 2.2 群落数量与规模比较 (寻找碎裂或超大群落)

sizes_crc <- sizes(comm_crc)
sizes_ctr <- sizes(comm_ctr)

cat("\n--- 群落规模比较 ---\n")
cat("CRC 群落数量:", length(sizes_crc), "最大群落包含节点数:", max(sizes_crc), "\n")
cat("CTR 群落数量:", length(sizes_ctr), "最大群落包含节点数:", max(sizes_ctr), "\n")

# 可视化群落大小分布（直方图对比）
df_sizes <- data.frame(
  Size = c(as.numeric(sizes_crc), as.numeric(sizes_ctr)),
  Group = c(rep("CRC", length(sizes_crc)), rep("CTR", length(sizes_ctr)))
)

library(ggplot2)
library(ggpubr)  # 用于添加显著性检验

# 小提琴图版本
comm_size <- ggplot(df_sizes, aes(x = Group, y = Size, fill = Group)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_boxplot(width = 0.1, fill = "white") +
  geom_jitter(width = 0.1, alpha = 0.5, size = 2) +
  stat_compare_means(method = "wilcox.test", 
                     comparisons = list(c("CRC", "CTR")),  # 修改为你的组名
                     label = "p.signif") +  # 或使用 label = "p.format" 显示具体p值
  theme_bw() +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA"))+
  labs(title = "Network Community Sizes Comparison", 
       y = "Number of Nodes in Community", 
       x = "Network") +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"))  
comm_size

ggsave(filename = "15_crc_ctr_network/01_species_sparcc_network_compare/crc_ctr_network_community_size.pdf",comm_size)
# 解读：看箱线图。如果 CRC 的点大量集中在底部，说明大模块“碎裂”成了小模块；
# 如果 CRC 出现了一个极高的异常点，说明疾病导致了异常的“超大群落”融合。



###————————————————————————————————————————###
######比较crc和ctr网络的模块重合度(Adjusted Rand Index, ARI)（中观视角）######
###————————————————————————————————————————###
# 首先需要安装和加载必要的包

library(mclust)
library(igraph)

# 或者使用 fossil 包
# if (!require("fossil")) install.packages("fossil")
# library(fossil)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

cat("\n--- 模块重合度分析 (ARI) ---\n")

# 设置随机种子保证结果可重复
set.seed(123) 

# 使用 Louvain 算法
comm_crc <- cluster_louvain(crc_g)
comm_ctr <- cluster_louvain(ctr_g)

# 提取社区成员信息
membership_crc <- membership(comm_crc)
membership_ctr <- membership(comm_ctr)

# 检查两个网络的节点是否一致
nodes_crc <- V(crc_g)$name
nodes_ctr <- V(ctr_g)$name

# 找到共同节点
common_nodes <- intersect(nodes_crc, nodes_ctr)

cat("CRC 网络节点数:", length(nodes_crc), "\n")
cat("CTR 网络节点数:", length(nodes_ctr), "\n")
cat("共同节点数:", length(common_nodes), "\n")

if(length(common_nodes) > 0) {
  # 对齐两个网络的社区成员向量（只保留共同节点）
  membership_crc_aligned <- membership_crc[match(common_nodes, nodes_crc)]
  membership_ctr_aligned <- membership_ctr[match(common_nodes, nodes_ctr)]
  
  # 计算 Adjusted Rand Index
  ari_value <- adjustedRandIndex(membership_crc_aligned, membership_ctr_aligned)
  
  cat("\nAdjusted Rand Index (ARI):", round(ari_value, 4), "\n")
  cat("\n解读:\n")
  cat("  ARI = 1.0  : 完全一致\n")
  cat("  ARI = 0.0  : 随机分配\n")
  cat("  ARI < 0.0  : 比随机更差\n")
  cat("  当前 ARI   :", round(ari_value, 4), 
      ifelse(ari_value > 0.5, "(高度一致)", 
             ifelse(ari_value > 0.2, "(中度一致)", "(低一致性)")), "\n")
  
  # 额外计算其他相似性指标
  # Normalized Mutual Information (需要额外包)
  if(require("igraph")) {
    # igraph 的 compare 函数提供多种比较方法
    nmi_value <- compare(membership_crc_aligned, membership_ctr_aligned, method = "nmi")
    vi_value <- compare(membership_crc_aligned, membership_ctr_aligned, method = "vi")
    
    cat("\nNormalized Mutual Information (NMI):", round(nmi_value, 4), "\n")
    cat("Variation of Information (VI):", round(vi_value, 4), "(越小越相似)\n")
  }
  
} else {
  cat("\n警告: 两个网络没有共同节点，无法计算 ARI!\n")
  cat("可能的原因:\n")
  cat("  1. 节点命名不一致\n")
  cat("  2. 两个网络代表完全不同的样本\n")
}

# 2.4 可视化社区对比 (混淆矩阵热图)
if(length(common_nodes) > 0) {
  # 创建混淆矩阵
  confusion_matrix <- table(
    CRC = membership_crc_aligned,
    CTR = membership_ctr_aligned
  )
  
  cat("\n--- 社区对应混淆矩阵 ---\n")
  print(confusion_matrix)
  
  # 可视化混淆矩阵
  library(ggplot2)
  library(reshape2)
  library(gridExtra)  # 用于组合多个图形
  library(grid)       # 用于调整图形布局
  
  confusion_df <- melt(confusion_matrix)
  
  # 计算每个社区的节点数
  crc_community_sizes <- as.data.frame(table(membership_crc_aligned))
  colnames(crc_community_sizes) <- c("CRC", "Count")
  crc_community_sizes$CRC <- as.numeric(as.character(crc_community_sizes$CRC))
  
  ctr_community_sizes <- as.data.frame(table(membership_ctr_aligned))
  colnames(ctr_community_sizes) <- c("CTR", "Count")
  ctr_community_sizes$CTR <- as.numeric(as.character(ctr_community_sizes$CTR))
  
  # 主热图
  p_main <- ggplot(confusion_df, aes(x = CTR, y = CRC, fill = value)) +
    geom_tile(color = "white") +
    geom_text(aes(label = value), color = "black", size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(
      title = "CRC vs CTR Module Adjusted Rand Index",
      subtitle = paste("ARI =", round(ari_value, 4)),
      x = "CTR Module",
      y = "CRC Module",
      fill = "Number of common nodes"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 20, face = "bold", color = "black"),
      axis.text = element_blank()
    )
  
  print(p_main)
  
  # 顶部柱状图 (CTR 社区大小) - 横向
  p_top <- ggplot(ctr_community_sizes, aes(x = CTR, y = Count)) +
    geom_bar(stat = "identity", fill = "#A8D5BA", alpha = 0.7) +
    geom_text(aes(label = Count), vjust = -0.5, size = 3) +
    scale_x_continuous(breaks = ctr_community_sizes$CTR) +
    labs(
      y = "nodes number"
    ) +
    theme_minimal() +
    theme(
      axis.title.x = element_blank(),
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.margin = margin(5, 5, 0, 5)
    )
  
  # 右侧柱状图 (CRC 社区大小) - 纵向
  p_right <- ggplot(crc_community_sizes, aes(x = CRC, y = Count)) +
    geom_bar(stat = "identity", fill = "#f6b5c6", alpha = 0.7) +
    geom_text(aes(label = Count), hjust = -0.2, size = 3) +
    scale_x_continuous(breaks = crc_community_sizes$CRC) +
    labs(x = "nodes number") +
    theme_minimal() +
    coord_flip()+
    theme(
      axis.title.y = element_blank(),
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(5, 5, 5, 0)
    )
  
  # 创建空白图用于占位
  p_empty <- ggplot() + theme_void()
  
  # 使用 gridExtra 组合图形
  # 布局: 2x2 网格
  # 左上: 顶部柱状图, 右上: 空白
  # 左中: 主热图, 右中: 右侧柱状图
  # 左下: 底部标签, 右下: 空白
  
  library(cowplot)  # 更好的图形组合包
  
  # 方法1: 使用 cowplot (推荐)
  p_combined <- plot_grid(
    plot_grid(p_top, p_empty, ncol = 2, rel_widths = c(4, 1)),
    plot_grid(
      plot_grid(p_main,ncol = 1, rel_heights = c(4, 0.5), align = "v"),
      p_right, 
      ncol = 2, 
      rel_widths = c(4, 1)
    ),
    ncol = 1,
    rel_heights = c(1, 4)
  )
  
  print(p_combined)
  
  # 保存图形
  ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/community_ARI_comparison_heatmap_with_nodes_bars.pdf", p_combined, 
         width = 6.5, height = 8)

}

# 2.5 计算每个社区的稳定性（可选）
cat("\n--- 社区稳定性分析 ---\n")

# 计算每个 CRC 社区与 CTR 社区的最大重叠比例
if(length(common_nodes) > 0) {
  for(i in 1:max(membership_crc_aligned)) {
    crc_comm_nodes <- which(membership_crc_aligned == i)
    if(length(crc_comm_nodes) > 0) {
      ctr_comms <- membership_ctr_aligned[crc_comm_nodes]
      most_common_ctr <- names(sort(table(ctr_comms), decreasing = TRUE))[1]
      overlap_ratio <- max(table(ctr_comms)) / length(crc_comm_nodes)
      
      cat(sprintf("CRC 社区 %d: %d 个节点, %.1f%% 映射到 CTR 社区 %s\n", 
                  i, length(crc_comm_nodes), overlap_ratio*100, most_common_ctr))
    }
  }
}



###————————————————————————————————————————###
######比较crc和ctr网络的图小包距离(Graphlet Degree Distance, GDD)（中观视角），解释不了先不做了######
###————————————————————————————————————————###
library(igraph)
library(ggplot2)
library(reshape2)

# 读取网络
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")


# 计算motif
compare_motifs <- function(g1, g2, size = 4, names = c("CRC", "CTR")) {
  m1 <- motifs(g1, size = size)
  m2 <- motifs(g2, size = size)
  
  # 创建数据框
  df <- data.frame(
    Graphlet = paste0("G", 1:length(m1)),
    Network1 = m1,
    Network2 = m2
  )
  names(df)[2:3] <- names
  
  # 替换NA
  df[is.na(df)] <- 0
  
  return(df)
}

# 比较3节点和4节点motif
motif_comparison_3 <- compare_motifs(crc_g, ctr_g, size = 3)
motif_comparison_4 <- compare_motifs(crc_g, ctr_g, size = 4)

print(motif_comparison_3)
print(motif_comparison_4)

# 可视化
df_long <- melt(motif_comparison_4, id.vars = "Graphlet")

p <- ggplot(df_long, aes(x = Graphlet, y = value, fill = variable)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  labs(title = "4节点Graphlet频率比较",
       y = "频率",
       fill = "网络") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)

# 保存图片
ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/graphlet_comparison.pdf", p, width = 10, height = 6)



###————————————————————————————————————————###
######比较crc和ctr网络的图相似度算法，不太懂先不做了######
###————————————————————————————————————————###
# 2. 读取网络数据
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 5.0 节点对齐 (关键前置步骤)
# 获取两个网络所有节点的名称并集
all_nodes <- unique(c(V(crc_g)$name, V(ctr_g)$name))

# 补充缺失节点（确保两个网络有完全相同的节点和顺序）
# 如果 crc_g 缺了某些节点，就加上去（作为孤立点）
crc_g_aligned <- add_vertices(crc_g, 
                              nv = length(setdiff(all_nodes, V(crc_g)$name)), 
                              name = setdiff(all_nodes, V(crc_g)$name))
ctr_g_aligned <- add_vertices(ctr_g, 
                              nv = length(setdiff(all_nodes, V(ctr_g)$name)), 
                              name = setdiff(all_nodes, V(ctr_g)$name))

# 按照相同的字母顺序对节点进行排序，保证矩阵一一对应
crc_g_aligned <- permute(crc_g_aligned, match(V(crc_g_aligned)$name, sort(all_nodes)))
ctr_g_aligned <- permute(ctr_g_aligned, match(V(ctr_g_aligned)$name, sort(all_nodes)))


# 5.1 谱距离 (Spectral Distance)
# 提取归一化拉普拉斯矩阵 (Normalized Laplacian Matrix)
L_crc <- laplacian_matrix(crc_g_aligned, normalized = TRUE, sparse = FALSE)
L_ctr <- laplacian_matrix(ctr_g_aligned, normalized = TRUE, sparse = FALSE)

# 计算特征值 (Eigenvalues)
eig_crc <- eigen(L_crc, symmetric = TRUE, only.values = TRUE)$values
eig_ctr <- eigen(L_ctr, symmetric = TRUE, only.values = TRUE)$values

# 对特征值进行排序（尽管 eigen 默认会排序）
eig_crc <- sort(eig_crc)
eig_ctr <- sort(eig_ctr)

# 计算欧氏距离 (Euclidean distance of eigenvalue distributions)
spectral_distance <- sqrt(sum((eig_crc - eig_ctr)^2))

cat("\n--- 图相似度量化 ---\n")
cat("谱距离 (Spectral Distance):", spectral_distance, "\n")
# 解读：值越大，说明两个网络在宏观信息扩散能力和深层拓扑结构上的差异越剧烈。


# 5.2 结构差异距 (Adjacency Matrix Frobenius Norm)
# DeltaCon在R中实现较复杂，这里提供数学上同样严谨的 Frobenius 范数距离
# 用于衡量两个网络在具体连边上的绝对差异

A_crc <- as_adjacency_matrix(crc_g_aligned, sparse = FALSE)
A_ctr <- as_adjacency_matrix(ctr_g_aligned, sparse = FALSE)

# 计算 Frobenius 范数距离
frob_distance <- norm(A_crc - A_ctr, type = "F")
cat("连边结构差异 (Frobenius Distance):", frob_distance, "\n")

# 计算 Jaccard 边相似度 (Edge Jaccard Similarity)
# 共有边 / (共有边 + CRC独有边 + CTR独有边)
intersection_edges <- sum(A_crc == 1 & A_ctr == 1)
union_edges <- sum(A_crc == 1 | A_ctr == 1)
jaccard_sim <- intersection_edges / union_edges

cat("连边 Jaccard 相似度:", jaccard_sim, "\n")
# 解读：Jaccard 越接近 0，说明疾病导致网络发生了彻底的重布线 (Rewiring)。



###————————————————————————————————————————###
######比较crc和ctr网络的模块内连通度Zi和模块间连通度Pi######
###————————————————————————————————————————###
library(igraph)
library(ggplot2)
library(gridExtra)
library(dplyr)
library(reshape2)

# 第一步：加载网络并计算Zi和Pi
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 设置随机种子
set.seed(123)

# 第二步：计算Zi和Pi的函数
calculate_zi_pi <- function(g, network_name = "Network") {
  set.seed(123)
  
  # 社区检测
  communities <- cluster_fast_greedy(g)
  comm_membership <- membership(communities)
  
  # 计算每个节点的度
  node_degree <- degree(g)
  
  # 计算每个模块的平均度和标准差
  module_mean <- tapply(node_degree, comm_membership, mean)
  module_sd <- tapply(node_degree, comm_membership, sd)
  
  # 计算Zi，并处理标准差为0的情况
  Zi <- ifelse(module_sd[comm_membership] != 0,
               (node_degree - module_mean[comm_membership]) / module_sd[comm_membership],
               0)
  
  # 创建一个矩阵来存储每个节点与每个模块的连接数
  module_connections <- matrix(0, nrow = length(V(g)), ncol = max(comm_membership))
  
  # 计算每个节点与每个模块的连接数
  for (v in V(g)) {
    neighbors_of_v <- neighbors(g, v)
    modules_of_neighbors <- comm_membership[neighbors_of_v]
    module_connections[v, ] <- table(factor(modules_of_neighbors, 
                                            levels = 1:max(comm_membership)))
  }
  
  # 计算Pi（处理度数为0的情况）
  Pi <- ifelse(node_degree > 0,
               1 - rowSums((module_connections / node_degree)^1.7),
               0)
  
  # 将结果整合到一个数据框
  zi_pi_metrics <- data.frame(
    node_name = V(g)$name %||% paste0("Node_", 1:length(V(g))),
    community = comm_membership,
    degree = node_degree,
    Zi = Zi,
    Pi = Pi,
    network = network_name
  )
  
  # 节点分类
  zi_pi_metrics$type <- ifelse(
    zi_pi_metrics$Zi > 2.5 & zi_pi_metrics$Pi < 0.62, "Module hubs",
    ifelse(zi_pi_metrics$Zi < 2.5 & zi_pi_metrics$Pi > 0.62, "Connectors",
           ifelse(zi_pi_metrics$Zi > 2.5 & zi_pi_metrics$Pi > 0.62, "Network hubs",
                  "Peripherals")))
  
  return(zi_pi_metrics)
}

# 第三步：计算两个网络的Zi和Pi
crc_metrics <- calculate_zi_pi(crc_g, "CRC")
ctr_metrics <- calculate_zi_pi(ctr_g, "CTR")

# 合并数据用于对比分析
combined_metrics <- rbind(crc_metrics, ctr_metrics)

# 导出CSV文件
write.csv(crc_metrics, "15_crc_ctr_network/01_species_sparcc_network_compare/zi_pi_metrics_CRC.csv", row.names = FALSE)
write.csv(ctr_metrics, "15_crc_ctr_network/01_species_sparcc_network_compare/zi_pi_metrics_CTR.csv", row.names = FALSE)
write.csv(combined_metrics, "15_crc_ctr_network/01_species_sparcc_network_compare/zi_pi_metrics_combined_CRC_CTR.csv", row.names = FALSE)

# 第四步：单个网络的Zi-Pi散点图

# CRC网络
p_crc <- ggplot(crc_metrics, aes(x = Pi, y = Zi, color = type)) +
  geom_point(alpha = 0.6, size = 3) +
  theme_bw() +
  # 添加四个象限背景色
  annotate("rect", xmin = 0.62, xmax = Inf, ymin = 2.5, ymax = Inf, 
           fill = "#e74c3c", alpha = 0.1) +  # Network hubs - 红色
  annotate("rect", xmin = -Inf, xmax = 0.62, ymin = 2.5, ymax = Inf, 
           fill = "#3498db", alpha = 0.1) +  # Module hubs - 蓝色
  annotate("rect", xmin = 0.62, xmax = Inf, ymin = -Inf, ymax = 2.5, 
           fill = "#f39c12", alpha = 0.1) +  # Connectors - 橙色
  annotate("rect", xmin = -Inf, xmax = 0.62, ymin = -Inf, ymax = 2.5, 
           fill = "#95a5a6", alpha = 0.1) +  # Peripherals - 灰色
  labs(
    title = "CRC Network: Node Role Distribution",
    x = "Among-module connectivities (Pi)",
    y = "Within-module connectivities (Zi)",
    color = "Node Type"
  ) +
  geom_vline(xintercept = 0.62, linetype = "dashed", alpha = 0.5, color = "gray50") +
  geom_hline(yintercept = 2.5, linetype = "dashed", alpha = 0.5, color = "gray50") +
  
  # 添加象限标签
  annotate("text", x = 0.95, y = 3.5, label = "Network hubs", 
           size = 4, alpha = 0.5, fontface = "bold") +
  annotate("text", x = 0.3, y = 3.5, label = "Module hubs", 
           size = 4, alpha = 0.5, fontface = "bold") +
  annotate("text", x = 0.95, y = -1.5, label = "Connectors", 
           size = 4, alpha = 0.5, fontface = "bold") +
  annotate("text", x = 0.3, y = -1.5, label = "Peripherals", 
           size = 4, alpha = 0.5, fontface = "bold") +
  
  scale_color_manual(values = c(
    "Network hubs" = "#e74c3c",
    "Module hubs" = "#3498db",
    "Connectors" = "#f39c12",
    "Peripherals" = "#95a5a6"
  )) +
  theme(
    legend.position = "right", 
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  )
print(p_crc)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/crc_zi_pi_Scatter.pdf", 
       p_crc, 
       width = 7, height = 5.5)

# CTR网络
p_ctr <- ggplot(ctr_metrics, aes(x = Pi, y = Zi, color = type)) +
  geom_point(alpha = 0.7, size = 3) +
  theme_bw() +
  # 添加四个象限背景色
  annotate("rect", xmin = 0.62, xmax = Inf, ymin = 2.5, ymax = Inf, 
           fill = "#e74c3c", alpha = 0.1) +  # Network hubs - 红色
  annotate("rect", xmin = -Inf, xmax = 0.62, ymin = 2.5, ymax = Inf, 
           fill = "#3498db", alpha = 0.1) +  # Module hubs - 蓝色
  annotate("rect", xmin = 0.62, xmax = Inf, ymin = -Inf, ymax = 2.5, 
           fill = "#f39c12", alpha = 0.1) +  # Connectors - 橙色
  annotate("rect", xmin = -Inf, xmax = 0.62, ymin = -Inf, ymax = 2.5, 
           fill = "#95a5a6", alpha = 0.1) +  # Peripherals - 灰色
  labs(
    title = "CTR Network: Node Role Distribution",
    x = "Among-module connectivities (Pi)",
    y = "Within-module connectivities (Zi)",
    color = "Node Type"
  ) +
  geom_vline(xintercept = 0.62, linetype = "dashed", alpha = 0.5, color = "gray50") +
  geom_hline(yintercept = 2.5, linetype = "dashed", alpha = 0.5, color = "gray50") +
  
  annotate("text", x = 0.95, y = 3.5, label = "Network hubs", 
           size = 4, alpha = 0.5, fontface = "bold") +
  annotate("text", x = 0.3, y = 3.5, label = "Module hubs", 
           size = 4, alpha = 0.5, fontface = "bold") +
  annotate("text", x = 0.95, y = -1.5, label = "Connectors", 
           size = 4, alpha = 0.5, fontface = "bold") +
  annotate("text", x = 0.3, y = -1.5, label = "Peripherals", 
           size = 4, alpha = 0.5, fontface = "bold") +
  
  scale_color_manual(values = c(
    "Network hubs" = "#e74c3c",
    "Module hubs" = "#3498db",
    "Connectors" = "#f39c12",
    "Peripherals" = "#95a5a6"
  )) +
  theme(
    legend.position = "right", 
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  )
print(p_ctr)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/ctr_zi_pi_Scatter.pdf", 
       p_ctr, 
       width = 7, height = 5.5)

# 第五步：并排对比图
p_comparison <- gridExtra::grid.arrange(p_crc, p_ctr, ncol = 2)
print(p_comparison)

#ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/zi_pi_Scatter_crc_ctr_comparison.pdf", p_comparison, width = 16, height = 8,)

# 第六步：Zi和Pi的分布对比

# Zi分布
p_zi_dist <- ggplot(combined_metrics, aes(x = Zi, fill = network, alpha = 0.6)) +
  geom_density(position = "identity", size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    legend.position = "top",
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  ) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA"),
                    name = "Network") +
  scale_alpha(guide = "none") +
  labs(title = "Within-module connectivities (Zi) Distribution",
       x = "Zi",
       y = "Density")

print(p_zi_dist)
ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/zi_distribution.pdf", 
       p_zi_dist, 
       width = 4.2, height = 3.2)

# Pi分布
p_pi_dist <- ggplot(combined_metrics, aes(x = Pi, fill = network, alpha = 0.6)) +
  geom_density(position = "identity", size = 1) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    legend.position = "top",
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  ) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA"),
                    name = "Network") +
  scale_alpha(guide = "none") +
  labs(title = "Among-module connectivities (Pi) Distribution",
       x = "Pi",
       y = "Density")
print(p_pi_dist)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/pi_distribution.pdf", 
       p_pi_dist,
       width = 4.2, height = 3.2)

# 第七步：节点类型分布对比

type_count <- combined_metrics %>%
  group_by(network, type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(network) %>%
  mutate(percentage = count / sum(count) * 100)

p_type_dist <- ggplot(type_count, aes(x = network, y = percentage, fill = type)) +
  geom_bar(stat = "identity", position = "stack", color = "black", width = 0.5, alpha = 0.5) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")), 
            position = position_stack(vjust = 0.5),
            fontface = "bold", size = 3.5, color = "white") +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  ) +
  scale_fill_manual(values = c(
    "Network hubs" = "#e74c3c",
    "Module hubs" = "#3498db",
    "Connectors" = "#f39c12",
    "Peripherals" = "#95a5a6"
  ), name = "Node Type") +
  labs(title = "Node Type Distribution Comparison",
       y = "Percentage (%)")
print(p_type_dist)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/zipi_node_type_distribution.pdf",
       p_type_dist,
       width = 4.5, height = 6)

# 第八步：蜂巢图
library(ggpubr)
library(ggbeeswarm)

p_beeswarm_box <- combined_metrics %>%
  select(network, Zi, Pi) %>%
  melt(id.vars = "network") %>%
  ggplot(aes(x = network, y = value, fill = network)) +
  geom_beeswarm(
    alpha = 0.6,
    cex = 0.8,
    size = 2,
    shape = 21,
    color = "black",
    stroke = 0
  ) +
  geom_boxplot(
    width = 0.4,
    outlier.shape = NA,
    coef = 0,            # 将须线设为 IQR 端点（不延长到 1.5*IQR）
    color = "black",
    fill = NA,           # 无填充
    alpha = 0            # 完全透明，也可以保留半透明箱体
  ) +
  # 空心圆代替箱体
  stat_summary(
    fun = median,
    geom = "point",
    shape = 21,
    size = 7,
    fill = "white",
    colour = "black",
    stroke = 0.4
  )+
  facet_wrap(~variable, scales = "free_y") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    legend.position = "none",
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  ) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA"), 
                    name = "Network") +
  labs(title = "Zi and Pi Distribution Comparison",
       y = "Value") +
  stat_compare_means(method = "wilcox.test",
                     comparisons = list(c("CRC", "CTR")),
                     label = "p.signif",
                     size = 5)
print(p_beeswarm_box)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/zi_pi_beeswarm.pdf", p_beeswarm_box,
       width = 7.5, height = 7)



p_violin <- combined_metrics %>%
  select(network, Zi, Pi) %>%
  melt(id.vars = "network") %>%
  ggplot(aes(x = network, y = value, fill = network)) +
  geom_violin(alpha = 0.5, color = NA) +
  geom_boxplot(width = 0.2, alpha = 0.7) +
  facet_wrap(~variable, scales = "free_y") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    legend.position = "none",
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    axis.ticks.length = unit(0.15, "cm")
  ) +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA"), 
                    name = "Network") +
  labs(title = "Zi and Pi Distribution Comparison",
       y = "Value")+
  stat_compare_means(method = "wilcox.test",
                     comparisons = list(c("CRC", "CTR")),
                     label = "p.signif",  # 显示p值
                     size =5)  # 调整文字大小

print(p_violin)
#ggsave("zi_pi_violin.pdf", p_violin, width = 12, height = 6)

# 第九步：统计汇总

# 统计指标对比
stats_summary <- combined_metrics %>%
  group_by(network) %>%
  summarise(
    Zi_mean = mean(Zi, na.rm = TRUE),
    Zi_sd = sd(Zi, na.rm = TRUE),
    Zi_median = median(Zi, na.rm = TRUE),
    Pi_mean = mean(Pi, na.rm = TRUE),
    Pi_sd = sd(Pi, na.rm = TRUE),
    Pi_median = median(Pi, na.rm = TRUE),
    .groups = "drop"
  )

print("统计摘要:")
print(stats_summary)

# 节点类型统计
cat("\n========== CRC网络节点类型分布 ==========\n")
print(table(crc_metrics$type))
cat("\n========== CTR网络节点类型分布 ==========\n")
print(table(ctr_metrics$type))

# 导出统计汇总
write.csv(stats_summary, "15_crc_ctr_network/01_species_sparcc_network_compare/zipi_statistics_summary.csv", row.names = FALSE)



###————————————————————————————————————————###
######比较crc和ctr网络，计算两个网络中节点邻域变化并筛选Top 100，三元相图######
###————————————————————————————————————————###
library(igraph)

#——————————————————————1. 读取网络数据——————————————————————
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 获取两个网络的共同节点
common_nodes <- intersect(V(crc_g)$name, V(ctr_g)$name)

# 创建结果数据框
result <- data.frame(
  node = common_nodes,
  ctr_degree = numeric(length(common_nodes)),
  crc_degree = numeric(length(common_nodes)),
  common_neighbors = numeric(length(common_nodes)),
  jaccard_similarity = numeric(length(common_nodes)),
  neighborhood_change = numeric(length(common_nodes)),
  stringsAsFactors = FALSE
)

# 对每个共同节点计算指标
for (i in 1:length(common_nodes)) {
  node <- common_nodes[i]
  
  # 获取邻居节点
  ctr_neighbors <- neighbors(ctr_g, node)$name
  crc_neighbors <- neighbors(crc_g, node)$name
  
  # 计算度数
  ctr_deg <- length(ctr_neighbors)
  crc_deg <- length(crc_neighbors)
  
  # 计算共同邻居数
  common_neigh <- length(intersect(ctr_neighbors, crc_neighbors))
  
  # 计算Jaccard相似系数
  if (ctr_deg + crc_deg - common_neigh == 0) {
    # 两个节点都没有邻居的情况
    jaccard <- 1
  } else {
    jaccard <- common_neigh / (ctr_deg + crc_deg - common_neigh)
  }
  
  # 计算邻域变化率
  neighborhood_change_rate <- 1 - jaccard
  
  # 存储结果
  result$ctr_degree[i] <- ctr_deg
  result$crc_degree[i] <- crc_deg
  result$common_neighbors[i] <- common_neigh
  result$jaccard_similarity[i] <- jaccard
  result$neighborhood_change[i] <- neighborhood_change_rate
}

# 按邻域变化率排序
result <- result[order(result$neighborhood_change, decreasing = TRUE), ]

# 保存结果
write.csv(result, "15_crc_ctr_network/01_species_sparcc_network_compare/nodes_neighborhood_change_analysis.csv", row.names = FALSE)

library(ggplot2)
library(hexbin) 

p_hex <- ggplot(result, aes(x = ctr_degree, y = crc_degree)) +
  stat_summary_hex(
    aes(z = jaccard_similarity),
    fun  = mean,      # 每个六边形内 Jaccard 的均值
    bins = 40,        # 可按图面疏密改成 20~40
    alpha =1
  ) +
  scale_fill_gradientn(
    colours = c("#d73027", "#fee08b", "#1a9850"),
    name    = "Jaccard\nsimilarity"
  ) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  coord_equal() +
  labs(
    title    = "CTR vs CRC degree (hexbin)",
    subtitle = paste0("n = ", nrow(result), " nodes; colour = mean Jaccard"),
    x = "CTR degree",
    y = "CRC degree"
  ) +
  theme_bw() +
  theme(
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black")
  )
print(p_hex)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/nodes_neighborhood_change_hexbin_jaccard.pdf",
       p_hex, width = 7.5, height = 6)



###————————————————————————————————————————###
######比较crc和ctr网络，计算两个网络中节点degree的变化，堆积柱状图######
###————————————————————————————————————————###
setwd("D:/crc/")

library(igraph)

# 读取网络
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 计算每个网络的degree
crc_degree <- degree(crc_g)
ctr_degree <- degree(ctr_g)

# 获取两个网络的共同节点
common_nodes <- intersect(names(crc_degree), names(ctr_degree))

# 计算degree变化（绝对值）
degree_change <- data.frame(
  node = common_nodes,
  crc_degree = crc_degree[common_nodes],
  ctr_degree = ctr_degree[common_nodes],
  degree_diff = crc_degree[common_nodes] - ctr_degree[common_nodes],
  degree_diff_abs = abs(crc_degree[common_nodes] - ctr_degree[common_nodes])
)

# 按绝对变化值排序
degree_change <- degree_change[order(degree_change$degree_diff_abs, decreasing = TRUE), ]

# 保存结果
write.csv(degree_change, "15_crc_ctr_network/01_species_sparcc_network_compare/degree_change_nodes.csv", row.names = FALSE)

library(ggplot2)
library(tidyr)
library(dplyr)

# 计算比例并排序
degree_change <- degree_change %>%
  mutate(ratio = crc_degree / ctr_degree) %>%
  arrange(desc(ratio))

# 将node转换为有序因子，保持排序
degree_change$node <- factor(degree_change$node, 
                             levels = degree_change$node)
# 将数据转换为长格式
degree_change_long <- degree_change %>%
  pivot_longer(cols = c(crc_degree, ctr_degree),
               names_to = "degree_type",
               values_to = "value")

# 绘制堆积柱状图
p <- ggplot(degree_change_long, aes(x = node, y = value, fill = degree_type)) +
  geom_col(position = "fill", linewidth =0.2, width = 1, alpha =0.5) +
  scale_y_continuous(expand = c(0, 0))+
  scale_fill_manual(values = c("crc_degree" = "#f6b5c6", 
                               "ctr_degree" = "#A8D5BA"),
                    labels = c("CRC Degree", "CTR Degree")) +
  labs(title =  "Node Degree Distribution",
       x = "Node",
       y = "Degree",
       fill = "Degree Type") +
  theme_bw() +
  theme(axis.ticks.x = element_blank(),  # 去掉横坐标刻度线
        legend.position = "right",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_blank(),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10))
print(p)

ggsave(filename = "15_crc_ctr_network/01_species_sparcc_network_compare/degree_change_nodes_stack_bar.pdf",
       p, width = 7,height = 5)



###————————————————————————————————————————###
######分别画crc和ctr网络每个模块的网络图，一个11个，一个10个######
###————————————————————————————————————————###
setwd("D:/crc/")

library(igraph)
library(ggraph)
library(tidygraph)
library(dplyr)
library(patchwork)

# 读取网络
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

set.seed(123)

# 定义绘图函数
plot_module_network <- function(graph, graph_name, layout_type = "fr") {
  
  # 检测模块（社区）
  if(!"module" %in% vertex_attr_names(graph)) {
    modules <- cluster_louvain(graph)
    V(graph)$module <- membership(modules)
  }
  
  # 计算节点度
  V(graph)$degree <- degree(graph)
  
  # 获取边权重
  if(!"weight" %in% edge_attr_names(graph)) {
    E(graph)$weight <- 1
  }
  
  # 获取模块数量
  module_list <- unique(V(graph)$module)
  n_modules <- length(module_list)
  
  cat("网络:", graph_name, "共有", n_modules, "个模块\n")
  
  # 为每个模块创建子图并绘制
  plot_list <- list()
  
  for(i in seq_along(module_list)) {
    module_id <- module_list[i]
    
    # 提取模块子图
    module_vertices <- V(graph)[V(graph)$module == module_id]
    subgraph <- induced_subgraph(graph, module_vertices)
    
    # 获取节点数和边数
    n_nodes <- vcount(subgraph)
    n_edges <- ecount(subgraph)
    
    cat("  模块", module_id, ": ", n_nodes, "个节点,", n_edges, "条边\n")
    
    # 如果模块太小，跳过
    if(n_nodes < 2) {
      next
    }
    
    # 转换为tidygraph对象
    tg <- as_tbl_graph(subgraph)
    
    # 绘图
    p <- ggraph(tg, layout = layout_type) +
      geom_edge_link(aes(width = abs(weight), 
                         color = ifelse(weight > 0, "Positive", "Negative")),
                     alpha = 0.6) +
      geom_node_point(aes(size = degree), 
                      color = "#2E86AB", 
                      alpha = 0.8) +
      scale_edge_width_continuous(range = c(0.3, 3), name = "Edge Weight") +
      scale_edge_color_manual(values = c("Positive" = "#A23B72", 
                                         "Negative" = "#F18F01"),
                              name = "Edge Type") +
      scale_size_continuous(range = c(2, 10), name = "Degree") +
      labs(title = paste0(graph_name, " - Module ", module_id),
           subtitle = paste0("Nodes: ", n_nodes, " | Edges: ", n_edges)) +
      theme_graph(base_family = "sans") +
      theme(legend.position = "right",
            plot.title = element_text(size = 14, face = "bold"),
            plot.subtitle = element_text(size = 10))
    
    plot_list[[i]] <- p
  }
  
  return(plot_list)
}

# 绘制CRC网络的所有模块
crc_plots <- plot_module_network(crc_g, "CRC", layout_type = "fr")

# 绘制CTR网络的所有模块
ctr_plots <- plot_module_network(ctr_g, "CTR", layout_type = "fr")

# 保存单个模块图
# CRC模块
for(i in seq_along(crc_plots)) {
  ggsave(filename = paste0("15_crc_ctr_network/01_species_sparcc_network_compare/CRC_module_", i, ".pdf"),
         plot = crc_plots[[i]],
         width = 10, height = 8)
}

# CTR模块
for(i in seq_along(ctr_plots)) {
  ggsave(filename = paste0("15_crc_ctr_network/01_species_sparcc_network_compare/CTR_module_", i, ".pdf"),
         plot = ctr_plots[[i]],
         width = 10, height = 8)
}

# 如果想组合多个模块在一起展示
if(length(crc_plots) > 0) {
  combined_crc <- wrap_plots(crc_plots, ncol = 6)
  ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/CRC_all_modules.pdf", combined_crc, 
         width = 48, height = 8 * ceiling(length(crc_plots)/6))
}

if(length(ctr_plots) > 0) {
  combined_ctr <- wrap_plots(ctr_plots, ncol = 6)
  ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/CTR_all_modules.pdf", combined_ctr, 
         width = 48, height = 8 * ceiling(length(ctr_plots)/6))
}



###————————————————————————————————————————###
######分别画crc和ctr网络中共同邻域为0的63个物种的子网络图######
###————————————————————————————————————————###
setwd("D:/crc/")

library(igraph)
library(ggraph)
library(ggplot2)


# 读取网络
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 邻域分析结果
neighborhood_result <-read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/nodes_neighborhood_change_analysis.csv")

subnetwork_species <- neighborhood_result$node[neighborhood_result$jaccard_similarity == 0]

# 函数：提取物种名称（只保留s__之后的内容）
extract_species_name <- function(full_name) {
  # 使用正则表达式提取s__之后的内容
  species_name <- sub(".*s__", "", full_name)
  # 可选：替换下划线为空格，使标签更美观
  # species_name <- gsub("_", " ", species_name)
  return(species_name)
}

# 函数：提取子网络（只提取目标物种之间的连接）
extract_subnetwork <- function(graph, species_list) {
  # 获取所有节点名称
  all_nodes <- V(graph)$name
  
  # 找到目标物种的节点索引
  target_nodes <- which(all_nodes %in% species_list)
  
  # 只提取这些节点之间的连接
  subgraph <- induced_subgraph(graph, target_nodes)
  
  # 添加简化的物种名称作为新属性
  V(subgraph)$species_label <- sapply(V(subgraph)$name, extract_species_name)
  
  return(subgraph)
}

# 提取CRC和CTR的子网络
crc_subnet <- extract_subnetwork(crc_g, subnetwork_species)
ctr_subnet <- extract_subnetwork(ctr_g, subnetwork_species)


# 导入CRC和CTR的子网络
crc_subnet <- read_graph("15_crc_ctr_network/01_species_sparcc_network_compare/crc_subnetwork.graphml", format = "graphml")
ctr_subnet <- read_graph("15_crc_ctr_network/01_species_sparcc_network_compare/ctr_subnetwork.graphml", format = "graphml")


# === 关键：创建统一的布局 ===
# 方法1: 基于合并网络创建统一布局
create_unified_layout <- function(graph1, graph2) {
  # 获取两个网络的所有节点
  nodes1 <- V(graph1)$name
  nodes2 <- V(graph2)$name
  all_nodes <- union(nodes1, nodes2)
  
  # 创建包含所有节点的合并网络
  combined_edges <- rbind(
    if(ecount(graph1) > 0) as_data_frame(graph1, "edges")[, c("from", "to")] else data.frame(from=character(), to=character()),
    if(ecount(graph2) > 0) as_data_frame(graph2, "edges")[, c("from", "to")] else data.frame(from=character(), to=character())
  )
  
  # 去重
  combined_edges <- unique(combined_edges)
  
  # 创建合并图
  if(nrow(combined_edges) > 0) {
    combined_graph <- graph_from_data_frame(combined_edges, 
                                            directed = is_directed(graph1),
                                            vertices = all_nodes)
  } else {
    combined_graph <- make_empty_graph(n = length(all_nodes), directed = is_directed(graph1))
    V(combined_graph)$name <- all_nodes
  }
  
  # 基于合并图计算布局
  layout_combined <- layout_with_fr(combined_graph)  # 可选: layout_with_kk
  rownames(layout_combined) <- V(combined_graph)$name
  
  return(layout_combined)
}

# 创建统一布局
unified_layout <- create_unified_layout(crc_subnet, ctr_subnet)

# 函数：为特定子网络提取对应的布局坐标
get_layout_for_subgraph <- function(subgraph, unified_layout) {
  node_names <- V(subgraph)$name
  layout_subset <- unified_layout[node_names, , drop = FALSE]
  return(layout_subset)
}

# 为两个子网络分配相同的布局坐标
crc_layout <- get_layout_for_subgraph(crc_subnet, unified_layout)
ctr_layout <- get_layout_for_subgraph(ctr_subnet, unified_layout)

# 使用ggraph可视化函数（使用固定布局）
plot_subnetwork_fixed_layout <- function(subgraph, layout_coords, title, output_file = NULL, node_color) {
  
  # 计算节点的度
  V(subgraph)$degree <- degree(subgraph)
  
  # 如果没有权重属性，设置默认权重
  if(!"weight" %in% edge_attr_names(subgraph)) {
    E(subgraph)$weight <- 1
  }
  
  # 将布局坐标添加到图中
  V(subgraph)$x <- layout_coords[, 1]
  V(subgraph)$y <- layout_coords[, 2]
  
  # 创建ggraph图，使用手动布局
  p <- ggraph(subgraph, layout = "manual", x = V(subgraph)$x, y = V(subgraph)$y) +
    # 绘制边
    geom_edge_link(aes(width = abs(weight), color = weight), 
                   alpha = 0.7,
                   show.legend = TRUE) +
    scale_edge_width(limits = c(0, 0.02),range = c(0.15, 0.6), name = "Edge Weight") +
    scale_edge_color_gradient2(low = "grey80", mid = "#ff9393", high = "red",
                               limits = c(0, 0.02),
                               midpoint = 0.01, name = "Correlation") +
    # 绘制节点
    geom_node_point(aes(size = degree), color = node_color, alpha = 0.7) +
    scale_size(range = c(5, 15), name = "Degree") +
    # 添加节点标签
    geom_node_text(aes(label = species_label), repel = TRUE, size = 4, 
                   fontface = "bold", color = "black",
                   max.overlaps = 20) +
    # 主题设置
    theme_graph(base_family = "sans") +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.margin = margin(10, 10, 10, 10)) +
    labs(title = title)
  
  # 保存图片
  if(!is.null(output_file)) {
    ggsave(output_file, p, width = 12, height = 10, dpi = 300)
  }
  
  return(p)
}

# 绘制CRC子网络（使用固定布局）
p_crc <- plot_subnetwork_fixed_layout(crc_subnet, 
                                      crc_layout,
                                      "CRC Subnetwork", 
                                      "15_crc_ctr_network/01_species_sparcc_network_compare/crc_subnetwork.pdf",
                                      "#f6b5c6")
print(p_crc)

# 绘制CTR子网络（使用相同的固定布局）
p_ctr <- plot_subnetwork_fixed_layout(ctr_subnet, 
                                      ctr_layout,
                                      "CTR Subnetwork", 
                                      "15_crc_ctr_network/01_species_sparcc_network_compare/ctr_subnetwork.pdf",
                                      "#A8D5BA")
print(p_ctr)

# 输出子网络的基本信息
cat("=== CRC子网络信息 ===\n")
cat("节点数:", vcount(crc_subnet), "\n")
cat("边数:", ecount(crc_subnet), "\n")
cat("原始节点名称 -> 简化标签:\n")
for(i in 1:vcount(crc_subnet)) {
  cat(V(crc_subnet)$name[i], "->", V(crc_subnet)$species_label[i], "\n")
}
cat("节点度:\n")
print(setNames(degree(crc_subnet), V(crc_subnet)$species_label))
cat("\n")

cat("=== CTR子网络信息 ===\n")
cat("节点数:", vcount(ctr_subnet), "\n")
cat("边数:", ecount(ctr_subnet), "\n")
cat("原始节点名称 -> 简化标签:\n")
for(i in 1:vcount(ctr_subnet)) {
  cat(V(ctr_subnet)$name[i], "->", V(ctr_subnet)$species_label[i], "\n")
}
cat("节点度:\n")
print(setNames(degree(ctr_subnet), V(ctr_subnet)$species_label))

# 保存子网络文件
#write_graph(crc_subnet, "15_crc_ctr_network/01_species_sparcc_network_compare/crc_subnetwork.graphml", format = "graphml")
#write_graph(ctr_subnet, "15_crc_ctr_network/01_species_sparcc_network_compare/ctr_subnetwork.graphml", format = "graphml")

# 并排显示（使用patchwork）
library(patchwork)

p_combined <- p_crc + p_ctr + 
  plot_annotation(title = 'CRC vs CTR Subnetwork Comparison',
                  theme = theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold")))

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/crc_ctr_combined_subnetworks.pdf", 
       p_combined, width = 25, height = 13)

print(p_combined)



###————————————————————————————————————————###
######crc和ctr网络中共同邻域为0的63个物种的子网络图，crc和ctr的边画在一个子网络图中######
###————————————————————————————————————————###
setwd("D:/crc/")

library(igraph)
library(ggraph)
library(ggplot2)
library(dplyr)


# 读取网络
crc_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/crc_species_network.graphml", format = "graphml")
ctr_g <- read_graph("15_crc_ctr_network/00_species_sparcc_network/ctr_species_network.graphml", format = "graphml")

# 邻域分析结果
neighborhood_result <-read.csv("15_crc_ctr_network/01_species_sparcc_network_compare/nodes_neighborhood_change_analysis.csv")

# ---------- 1. 提取 common_neighbors == 0 的节点 ----------
zero_nodes <- neighborhood_result %>%
  filter(common_neighbors == 0) %>%
  pull(node) %>%
  as.character()

length(zero_nodes)

# ---------- 2. 保证两个网络都有 name 属性 ----------
# graphml 读入后,节点名通常在 name 中;如果没有,则用 id
fix_name <- function(g) {
  if (is.null(V(g)$name) && !is.null(V(g)$id)) V(g)$name <- V(g)$id
  g
}
crc_g <- fix_name(crc_g)
ctr_g <- fix_name(ctr_g)

# ---------- 3. 提取这些节点之间的边 ----------
get_sub_edges <- function(g, nodes, source_label) {
  nodes_in <- intersect(nodes, V(g)$name)
  sub_g <- induced_subgraph(g, vids = which(V(g)$name %in% nodes_in))
  edf <- igraph::as_data_frame(sub_g, what = "edges")
  if (nrow(edf) == 0) return(NULL)
  edf$source <- source_label
  edf
}

crc_edges <- get_sub_edges(crc_g, zero_nodes, "CRC")
ctr_edges <- get_sub_edges(ctr_g, zero_nodes, "CTR")

# 合并(只保留共有列,避免两个网络边属性不一致导致报错)
common_cols <- Reduce(intersect, list(names(crc_edges), names(ctr_edges)))
edges_all <- bind_rows(
  crc_edges[, common_cols, drop = FALSE],
  ctr_edges[, common_cols, drop = FALSE]
)

table(edges_all$source)

# ---------- 4. 构建整合网络 ----------
# 是否去掉没有边的孤立节点:TRUE 去掉,FALSE 保留
remove_isolated <- TRUE

if (remove_isolated) {
  node_df <- data.frame(name = unique(c(edges_all$from, edges_all$to)))
} else {
  node_df <- data.frame(name = zero_nodes)
}

g_comb <- graph_from_data_frame(edges_all, directed = FALSE, vertices = node_df)
V(g_comb)$degree <- degree(g_comb)

# ---------- 5. ggraph 作图 ----------
edge_cols <- c("CRC" = "#f6b5c6", "CTR" = "#A8D5BA")

set.seed(123)
p <- ggraph(g_comb, layout = "fr") +
  # fan 可以让两个网络中相同节点对之间的重复边分开显示
  geom_edge_fan(aes(edge_colour = source, edge_width = abs(weight)),
                alpha = 0.9) +
  geom_node_point(aes(size = degree), colour = "grey30", fill = "white",
                  shape = 21, stroke = 0.8) +
  #geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  # 只给名字包含 Fusobacterium_nucleatum 的节点加标签
  geom_node_text(aes(label = ifelse(grepl("Fusobacterium_nucleatum", name),
                                    name, "")),
                 repel = TRUE, size = 3) +
  scale_edge_colour_manual(values = edge_cols, name = "Network") +
  scale_edge_width_continuous(range = c(0.3, 2.5), name = "Weight") +
  scale_size_continuous(range = c(5, 15), name = "Degree") +
  theme_void() +
  theme(legend.position = "right")

print(p)

ggsave("15_crc_ctr_network/01_species_sparcc_network_compare/zero_common_neighbors_network.pdf",
       p, width = 12, height = 7)



