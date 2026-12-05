###—————————————————————————————————###
######画species-metacyc双层网络图?热图？都画不了，1802个节点，画也什么都看不出来，直接展示网络的各种统计量######
###—————————————————————————————————###

setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(tidyverse)
library(reshape2)
library(ggplot2)

# 读取边文件
edges <- read.csv("network_edges.csv", header = TRUE)


# 绘制热力图
ggplot(edges, aes(x = to, y = from, fill = r)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "white", high = "red", 
                       mid = "pink", midpoint = median(edges$r)) +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank()) 



###—————————————————————————————————###
######species-metacyc双层网络的网络拓扑统计量，表格形式######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(igraph)

#————————————————————
# 1. 读取节点和边文件
#————————————————————
# ⚠️ 把路径改成你自己的文件路径
nodes <- read.csv("network_nodes.csv", stringsAsFactors = FALSE)
edges <- read.csv("network_edges.csv", stringsAsFactors = FALSE)

# 先看一下数据长什么样
cat("=== 节点文件 ===\n")
print(head(nodes))
cat("\n=== 边文件 ===\n")
print(head(edges))
cat("\n节点数:", nrow(nodes), "\n")
cat("边数:", nrow(edges), "\n")

#————————————————————
# 2. 构建网络
#————————————————————
# ⚠️ 把 "source" 和 "target" 改成你边文件里实际的列名
g <- graph_from_data_frame(
  d = edges,          # 边文件（必须包含 source/target 两列）
  vertices = nodes,   # 节点文件（第一列必须是 ID）
  directed = FALSE    # 无向图；有向图改成 TRUE
)

# 去掉自环和重复边
g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

#————————————————————
# 3. 导出为 graphml 文件（可选）
#————————————————————
write_graph(g, "species_metacyc_sparcc_network.graphml", format = "graphml")

#—————————————————————————
# 4. 读取 graphml 文件
#—————————————————————————
g <- read_graph("species_metacyc_sparcc_network.graphml", format = "graphml")

set.seed(123)

# 定义函数：计算网络拓扑参数（简洁版）
calculate_network_properties <- function(graph, network_name) {
  # 节点数
  n_nodes <- vcount(graph)
  
  # 边数
  n_edges <- ecount(graph)
  
  # 平均度
  avg_degree <- mean(degree(graph))
  
  # 聚类系数
  clustering_coef <- transitivity(graph, type = "global")
  
  # 密度
  density_val <- edge_density(graph)
  
  # 平均最短路径（unconnected=TRUE会忽略不可达的节点对）
  if(n_nodes > 0 && n_edges > 0) {
    avg_path_length <- average.path.length(graph, directed = FALSE, unconnected = TRUE)
  } else {
    avg_path_length <- NA
  }
  
  # 模块数（使用louvain算法）
  if(n_nodes > 0 && n_edges > 0) {
    modules <- cluster_louvain(graph)
    n_modules <- length(unique(membership(modules)))
  } else {
    n_modules <- 0
  }
  
  # 返回结果
  return(data.frame(
    Network = network_name,
    Nodes = n_nodes,
    Edges = n_edges,
    Average_Degree = round(avg_degree, 3),
    Clustering_Coefficient = round(clustering_coef, 3),
    Density = round(density_val, 3),
    Average_Path_Length = round(avg_path_length, 3),
    Modules = n_modules
  ))
}

# 1. 整个网络的参数
whole_network <- calculate_network_properties(g, "Whole Network")

# 2. 物种层网络（提取species节点的子图）
species_nodes <- V(g)[V(g)$type == "species"]
g_species <- induced_subgraph(g, species_nodes)
species_network <- calculate_network_properties(g_species, "Species Layer")

# 3. 通路层网络（提取pathway节点的子图）
pathway_nodes <- V(g)[V(g)$type == "pathway"]
g_pathway <- induced_subgraph(g, pathway_nodes)
pathway_network <- calculate_network_properties(g_pathway, "Pathway Layer")

# 合并结果
network_topology_table <- rbind(whole_network, species_network, pathway_network)

# 保存为CSV文件
write.csv(network_topology_table, "species_metacyc_sparcc_network_topology_parameters.csv", row.names = FALSE)



###—————————————————————————————————###
######species-metacyc双层网络的中心性和度分布，幂律分布######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(igraph)
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(poweRlaw)

#—————————————————————————
# 1. 读取 graphml 文件
#—————————————————————————
g <- read_graph("species_metacyc_sparcc_network.graphml", format = "graphml")

# 去掉自环和重复边
g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

#—————————————————————————
# 2. 计算中心性
#—————————————————————————
node_id <- if ("name" %in% vertex_attr_names(g)) V(g)$name else as.character(seq_len(vcount(g)))

deg <- degree(g, mode = "all")
pr  <- page_rank(g, directed = FALSE)$vector

# 介数中心性：如果图很大，这一步可能比较慢
btw <- betweenness(g, directed = FALSE, normalized = FALSE)

closeness <- closeness(g, normalized = FALSE)

#ev <- eigen_centrality(g, directed = FALSE, scale = TRUE)

transitivity <- transitivity(g, type = "local", vids = V(g))

cen_df <- data.frame(
  node = node_id,
  degree = deg,
  pagerank = pr,
  betweenness = btw,
  closeness = closeness,
  #eigenvector = ev,
  local_transitivity = transitivity
)

# 给节点注明type列
cen_df <- cen_df %>%
  mutate(type = if_else(grepl("s__", node), "species", "pathway"))

write.csv(cen_df, "network_centrality_metrics.csv", row.names = FALSE)


#—————————————————————————
# 4. 度分布双对数图（P(k)），不太懂先不做
#—————————————————————————
deg_dist <- cen_df %>%
  count(degree, name = "count") %>%
  mutate(pk = count / sum(count))

p_loglog <- ggplot(filter(deg_dist, degree > 0, pk > 0),
                   aes(x = degree, y = pk)) +
  geom_point(size = 1, color = "#e6550d") +
  geom_line(color = "#e6550d", alpha = 0.7) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "度分布双对数图",
       x = "度 k（log10）",
       y = "P(k)（log10）") +
  theme_minimal(base_size = 14)+
  theme(
    panel.grid.major = element_blank(), # 去掉主网格线
    panel.grid.minor = element_blank(),  # 去掉次网格线
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1) # 添加四周黑框
  )

print(p_loglog)

ggsave("network_degree_loglog.pdf", p_loglog)

#—————————————————————————
# 5. CCDF 双对数图（更适合看长尾），不太懂先不做
#—————————————————————————
deg_ccdf <- data.frame(
  degree = sort(unique(deg[deg > 0]))
) %>%
  mutate(ccdf = sapply(degree, function(k) mean(deg >= k)))

p_ccdf <- ggplot(deg_ccdf, aes(x = degree, y = ccdf)) +
  geom_point(size = 1, color = "#756bb1") +
  geom_line(color = "#756bb1", alpha = 0.7) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "度分布 CCDF 双对数图",
       x = "度 k（log10）",
       y = "P(K ≥ k)（log10）") +
  theme_minimal(base_size = 14)+
  theme(
    panel.grid.major = element_blank(), # 去掉主网格线
    panel.grid.minor = element_blank(),  # 去掉次网格线
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1) # 添加四周黑框
  )


print(p_ccdf)

ggsave("network_degree_ccdf_loglog.pdf", p_ccdf)

#—————————————————————————
# 6. 幂律分布拟合（可选，但更严谨），不太懂先不做
#—————————————————————————
deg_pos <- deg[deg > 0]

m_pl <- displ$new(deg_pos)
est <- estimate_xmin(m_pl)
m_pl$setXmin(est$xmin)
m_pl$setPars(est$pars)

cat("幂律拟合结果：\n")
cat("xmin =", est$xmin, "\n")
cat("alpha =", round(est$pars, 3), "\n")

# 如需正式 bootstrap 检验，可取消注释（会较慢）
set.seed(123)
bs <- bootstrap_p(m_pl, no_of_sims = 200, threads = 1)
cat("bootstrap p-value =", bs$p, "\n")

#—————————————————————————
# 7. 中心性散点图：PageRank vs Betweenness，这个之后要是需要可以保存
#—————————————————————————
p_scatter <- ggplot(cen_df, aes(x = pagerank, y = betweenness, color = degree)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_x_continuous(trans = pseudo_log_trans(base = 10)) +
  scale_y_continuous(trans = pseudo_log_trans(base = 10)) +
  scale_color_gradient(low = "#9ecae1", high = "#4a4f7e") +
  labs(title = "PageRank_vs_Betweenness",
       x = "PageRank",
       y = "Betweenness",
       color = "Degree") +
  theme_minimal()+
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 20, face = "bold", color = "black"),
    axis.text = element_text(size = 20,color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1) # 添加四周黑框
  )
print(p_scatter)

ggsave("network_pagerank_vs_betweenness.pdf", p_scatter,
       width = 7, height = 5.5)



###—————————————————————————————————###
######species-metacyc双层网络的节点度、中心性分布小提琴图，物种点和通路点分别展示，横坐标为物种和通路######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(ggplot2)
library(ggpubr)
library(dplyr)

cen_df <- read.csv("network_centrality_metrics.csv")

# 物种点和通路点的度分布
p_degree <- ggplot(cen_df, aes(x = type, y = degree)) +
  geom_jitter(color = "#dce9ed",width = 0.2)+
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 22,
    size = 7,
    fill = "#8db3d0",
    colour = "#8db3d0",
    stroke = 0.4
  )+
  stat_summary(
    fun.data = mean_sdl,   # mean ± sd；用 mean_se 就是均值±标准误
    geom = "errorbar",
    width = 0.15,
    color = "#8db3d0",
    linewidth = 0.8
  )+
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +  # 隐藏图例
  labs(title = "Degree distribution",
       x = "",
       y = "Degree")+
  stat_compare_means(
    comparisons = list(c("species","pathway")), 
    method = "wilcox.test", # wilcox.test / t.test
    label = "p.signif"      # "p.signif"星号；"p.value"显示p数值
  )
print(p_degree)

p_pagerank <- ggplot(cen_df, aes(x = type, y = pagerank)) +
  geom_jitter(color = "#dce9ed",width = 0.2)+
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 22,
    size = 7,
    fill = "#8db3d0",
    colour = "#8db3d0",
    stroke = 0.4
  )+
  stat_summary(
    fun.data = mean_sdl,   # mean ± sd；用 mean_se 就是均值±标准误
    geom = "errorbar",
    width = 0.15,
    color = "#8db3d0",
    linewidth = 0.8
  )+
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +  # 隐藏图例
  labs(title = "Pagerank distribution",
       x = "",
       y = "Pagerank")+
  stat_compare_means(
    comparisons = list(c("species","pathway")), 
    method = "wilcox.test", # wilcox.test / t.test
    label = "p.signif"      # "p.signif"星号；"p.value"显示p数值
  )
print(p_pagerank)


p_betweenness <- ggplot(cen_df, aes(x = type, y = betweenness)) +
  geom_jitter(color = "#dce9ed",width = 0.2)+
  # 均值点 + 均值±标准差误差棒
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 22,
    size = 7,
    fill = "#8db3d0",
    colour = "#8db3d0",
    stroke = 0.4
  )+
  stat_summary(
    fun.data = mean_sdl,   # mean ± sd；用 mean_se 就是均值±标准误
    geom = "errorbar",
    width = 0.15,
    color = "#8db3d0",
    linewidth = 0.8
  )+
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +  # 隐藏图例
  labs(title = "Betweenness distribution",
       x = "",
       y = "Betweenness")+
  stat_compare_means(
    comparisons = list(c("species","pathway")), 
    method = "wilcox.test", # wilcox.test / t.test
    label = "p.signif"      # "p.signif"星号；"p.value"显示p数值
  )
print(p_betweenness)


p_closeness <- ggplot(cen_df, aes(x = type, y = closeness)) +
  geom_jitter(color = "#dce9ed",width = 0.2)+
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 22,
    size = 7,
    fill = "#8db3d0",
    colour = "#8db3d0",
    stroke = 0.4
  )+
  stat_summary(
    fun.data = mean_sdl,   # mean ± sd；用 mean_se 就是均值±标准误
    geom = "errorbar",
    width = 0.15,
    color = "#8db3d0",
    linewidth = 0.8
  )+
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +  # 隐藏图例
  labs(title = "Closeness distribution",
       x = "",
       y = "Closeness")+
  stat_compare_means(
    comparisons = list(c("species","pathway")), 
    method = "wilcox.test", # wilcox.test / t.test
    label = "p.signif"      # "p.signif"星号；"p.value"显示p数值
  )
print(p_closeness)

p_local_transitivity<- ggplot(cen_df, aes(x = type, y = local_transitivity)) +
  geom_jitter(color = "#dce9ed",width = 0.2)+
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 22,
    size = 7,
    fill = "#8db3d0",
    colour = "#8db3d0",
    stroke = 0.4
  )+
  stat_summary(
    fun.data = mean_sdl,   # mean ± sd；用 mean_se 就是均值±标准误
    geom = "errorbar",
    width = 0.15,
    color = "#8db3d0",
    linewidth = 0.8
  )+
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 20, face = "bold", color = "black"),
        axis.text = element_text(size = 20,color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)) +  # 隐藏图例
  labs(title = "Local_transitivity distribution",
       x = "",
       y = "Local_transitivity")+
  stat_compare_means(
    comparisons = list(c("species","pathway")), 
    method = "wilcox.test", # wilcox.test / t.test
    label = "p.signif"      # "p.signif"星号；"p.value"显示p数值
  )
print(p_local_transitivity)


library(patchwork)

p_network <- p_degree+p_betweenness+p_closeness+p_pagerank+p_local_transitivity
print(p_network)

ggsave(filename = "species_metacyc_network_metric_distribution.pdf",
       p_network,width = 10,height = 8.5)



###—————————————————————————————————###
######species-metacyc双层网络的边分布山脊图######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

edges <- read.csv("network_edges.csv", stringsAsFactors = FALSE)

library(ggridges)
library(ggplot2)

p_ridge <- ggplot(edges, aes(x = r, y = layer, fill = layer,color = layer)) +
  geom_density_ridges(alpha = 0.6, scale = 1.5, rel_min_height = 0, bandwidth = 0.1) + 
  theme_ridges() +
  theme_bw()+
  theme(legend.position = "none",
        # 去除背景网格线（主网格和次网格）
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        
        # 确保边框存在（通常 theme_bw 已包含，这里可以自定义颜色和粗细）
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        
        # 保留并设置坐标轴主刻度线
        axis.ticks = element_line(colour = "black"),
        axis.ticks.length = unit(0.1, "cm") # 可选：调整刻度线长度
        ) 
p_ridge

ggsave(filename = "edges_distribution_ridge.pdf", p_ridge)



###—————————————————————————————————###
######模块化网络######
###—————————————————————————————————###
setwd("D:/crc/14_species_metacyc_sparcc_network/")

library(igraph)

g <- read_graph("species_metacyc_sparcc_network.graphml", format = "graphml")










