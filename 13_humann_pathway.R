setwd("D:/crc/")

###——————将metadata提取出crc+ctr两组的metadata——————###

metadata <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025.csv", check.names = FALSE)

meta <- metadata[metadata$Study.condition == "CRC" | metadata$Study.condition == "CTR", ]

write.csv(meta,file = "01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv")

meta <- read.csv("01_batch_abundance/all.batch.metadata.delete0_2025_no_adenoma.csv", check.names = FALSE)

library(limma)

pathway <- read.delim("13_humann_result/humann2_pathabundance_cpm.txt",sep = "\t", header = T,row.names = 1)

# 获取meta数据框中SampleID列的值
sample_ids <- meta$SampleID

# 保留pathway中列名在sample_ids中的列
pathway_filtered <- pathway[, colnames(pathway) %in% sample_ids]

pathway_cols <- colnames(pathway_filtered)
meta_samples <- meta$SampleID

# 找出在meta$SampleID中但不在pathway_filtered中的样本
extra_in_pathway <- setdiff(meta_samples,pathway_cols) # 四个

meta_humann <- meta[meta$SampleID %in% pathway_cols, ]

write.csv(meta_humann,"13_humann_result/meta_humann_no_adenoma_2204.csv",quote = FALSE,row.names = FALSE)
write.table(pathway_filtered,"13_humann_result/pathway_abundance_no_adenoma_2204.txt",quote = FALSE,sep = "\t")
###——————pathway_filtered和meta_humann是后续分析用的，2204个样本
# 2. 创建设计矩阵 (例如：Group: Case vs Control)
# group <- factor(c(rep("Case", 5), rep("Control", 5))) # 示例分组
# 在分析前过滤掉低方差的基因

# 1. 计算每个基因的方差
gene_vars <- apply(pathway_filtered, 1, var)

# 2. 设置一个过滤阈值。例如，保留方差大于全基因方差第一分位数的基因
# (即保留方差排在top50%的基因)
threshold <- quantile(gene_vars, 0.5)
keep_genes <- gene_vars > threshold


# 3. 过滤表达矩阵
filtered_pathway <- pathway_filtered[keep_genes, ]


design <- model.matrix(~ 0+Study.condition, data=meta_humann)

fit <- lmFit(filtered_pathway, design)

con  <- makeContrasts(Study.conditionCRC - Study.conditionCTR, levels = design)   #结果中 logFC > 0 表示 CRC高于Control，logFC < 0 表示CRC低于Control

fit2 <- contrasts.fit(fit, con)
fit3 <- eBayes(fit2)
colnames(fit3$coefficients)
# 查看模型结果概览
summary(decideTests(fit3))
de_results <- topTable(fit3, number = Inf, adjust.method = "fdr")

# 将adj.P.Val 小于0.05的通路导出保存

de_results_sig <- de_results[de_results$adj.P.Val < 0.05, ]


write.csv(de_results_sig,file = "13_humann_result/path__limma_diff.csv",quote = FALSE)
write.table(de_results_sig,file = "13_humann_result/path__limma_diff.txt",sep = "\t",quote = FALSE)

###——————HUMAnN的MetaCyc通路与Fn丰度做偏相关（partial）分析——————###
# 加载必要的包
library(tidyverse)
library(ppcor)  # 偏相关分析
library(igraph)
library(ggraph)
library(clusterProfiler)
library(fgsea)
library(ComplexHeatmap)
library(circlize)

# 读取数据
# 假设数据格式：
# fn_abundance: 样本中Fn的丰度
# pathway_abundance: HUMAnN输出的MetaCyc通路丰度矩阵
# metadata: 样本元数据（包含协变量）

fn_data <- read.csv("04_filter_abundance_data(include_adenoma)/Fn_species_relative_abundance_filter.csv",row.names = 1)
metadata <- read.csv("13_humann_result/meta_humann_no_adenoma_2204.csv")

library(data.table)
pathway_data <- fread("13_humann_result/pathway_abundance_no_adenoma_2204.txt")

row.names(pathway_data) <- pathway_data$V1
pathway_data$V1 <- NULL

sample <- metadata$SampleID

fn <- fn_data[ ,colnames(fn_data) %in% sample]
t_fn <- t(fn)
t_fn <- as.data.frame(t_fn)
t_fn$SampleID <-rownames(t_fn)

t_pathway_data <-t(pathway_data)
t_pathway_data <- as.data.frame(t_pathway_data)
colnames(t_pathway_data) <- rownames(pathway_data)

###——————2. 偏相关分析（控制混杂因素）——————###
# 偏相关函数
calculate_partial_cor <- function(fn_abundance, pathway_matrix, covariates) {
  
  results <- data.frame(
    pathway = character(),
    partial_cor = numeric(),
    pvalue = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(i in 1:ncol(pathway_matrix)) {
    # 构建数据框
    df <- data.frame(
      fn = fn_abundance,
      pathway = pathway_matrix[, i],
      covariates
    )
    
    # 删除BMI为NA的行
    df <- subset(df, !is.na(BMI))
    
    # 计算偏相关
    tryCatch({
      pcor_result <- pcor.test(
        df$fn, 
        df$pathway, 
        df[, 3:ncol(df)], # 协变量
        method = "spearman" 
      )
      
      results <- rbind(results, data.frame(
        pathway = colnames(pathway_matrix)[i],
        partial_cor = pcor_result$estimate,
        pvalue = pcor_result$p.value
      ))
    }, error = function(e) {
      print(paste("Error in pathway:", colnames(pathway_matrix)[i]))
    })
  }
  
  # FDR校正
  results$padj <- p.adjust(results$pvalue, method = "BH")
  
  return(results)
}

# 执行偏相关分析
# 假设控制年龄、性别、BMI等协变量
covariates <- metadata[, c("Age", "BMI")]

partial_cor_results <- calculate_partial_cor(
  t_fn$`k__Bacteria|p__Fusobacteria|c__Fusobacteriia|o__Fusobacteriales|f__Fusobacteriaceae|g__Fusobacterium|s__Fusobacterium_nucleatum`,
  t_pathway_data,
  covariates
)

# 筛选显著相关的通路
sig_pathways <- partial_cor_results %>%
  filter(padj < 0.05) %>%
  arrange(desc(abs(partial_cor)))

write.csv(sig_pathways,file = "13_humann_result/fn_pathway_sig_correlation.csv",quote = FALSE,row.names = FALSE)
write.table(sig_pathways,file = "13_humann_result/fn_pathway_sig_correlation.txt",quote = FALSE,row.names = FALSE,sep = "\t")

# 看看和两组显著差异的通路重合多少，both_pathways是显著差异和显著相关的交集
de_results_sig <- read.csv("13_humann_result/path__limma_diff.csv")

both_pathways <- merge(sig_pathways, de_results_sig, by.x = "pathway", by.y = "X")

# 保留和fn负相关的通路

negative_both_pathways <- both_pathways[both_pathways$partial_cor < 0, ]

# 保留和fn负相关的通路，保留在crc中显著减少的通路

negative_negative_both_pathways <- negative_both_pathways[negative_both_pathways$logFC < 0, ]

write.csv(negative_negative_both_pathways,"13_humann_result/和fn负相关且在crc中显著减少的通路.csv",row.names = FALSE)


#########################以下还没有尝试
# 4. 构建双层网络
# 创建网络数据
create_bilayer_network <- function(cor_results, gsea_results, cor_threshold = 0.3) {
  
  # 节点数据
  # Layer 1: Fn节点
  fn_node <- data.frame(
    name = "Fn",
    type = "bacterium",
    layer = 1
  )
  
  # Layer 2: 功能节点
  sig_functions <- gsea_results %>%
    filter(padj < 0.05)
  
  function_nodes <- data.frame(
    name = sig_functions$pathway,
    type = "function",
    layer = 2,
    NES = sig_functions$NES,
    size = sig_functions$size
  )
  
  # 合并节点
  nodes <- rbind(
    fn_node,
    function_nodes[, c("name", "type", "layer")]
  )
  
  # 边数据（Fn到功能的连接）
  edges <- data.frame(
    from = "Fn",
    to = sig_functions$pathway,
    weight = abs(sig_functions$NES),
    correlation = ifelse(sig_functions$NES > 0, "positive", "negative")
  )
  
  # 添加功能间的相关性（功能桥）
  function_cor <- cor(pathway_clr[, cor_results$pathway[cor_results$padj < 0.05]])
  
  # 提取强相关的功能对
  function_edges <- data.frame()
  for(i in 1:(nrow(function_cor)-1)) {
    for(j in (i+1):ncol(function_cor)) {
      if(abs(function_cor[i,j]) > cor_threshold) {
        function_edges <- rbind(function_edges, data.frame(
          from = rownames(function_cor)[i],
          to = colnames(function_cor)[j],
          weight = abs(function_cor[i,j]),
          correlation = ifelse(function_cor[i,j] > 0, "co-occurrence", "mutual-exclusion")
        ))
      }
    }
  }
  
  # 合并所有边
  all_edges <- rbind(edges, function_edges)
  
  return(list(nodes = nodes, edges = all_edges))
}

# 构建网络
network_data <- create_bilayer_network(partial_cor_results, gsea_results)

# 5. 网络可视化
# 使用igraph创建网络对象
g <- graph_from_data_frame(
  d = network_data$edges,
  vertices = network_data$nodes,
  directed = FALSE
)

# 设置节点属性
V(g)$color <- ifelse(V(g)$type == "bacterium", "red", "lightblue")
V(g)$size <- ifelse(V(g)$type == "bacterium", 20, 10)

# 设置边属性
E(g)$color <- ifelse(
  E(g)$correlation %in% c("positive", "co-occurrence"),
  "red",
  "blue"
)

# 使用ggraph绘制双层网络
library(ggraph)
library(tidygraph)

# 转换为tidygraph对象
tg <- as_tbl_graph(g)

# 绘制网络
p_network <- ggraph(tg, layout = 'fr') +
  geom_edge_link(aes(color = correlation, width = weight), alpha = 0.6) +
  geom_node_point(aes(color = type, size = ifelse(type == "bacterium", 10, 5))) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  scale_edge_color_manual(values = c(
    "positive" = "red",
    "negative" = "blue",
    "co-occurrence" = "orange",
    "mutual-exclusion" = "purple"
  )) +
  scale_color_manual(values = c(
    "bacterium" = "darkred",
    "function" = "steelblue"
  )) +
  theme_graph() +
  labs(title = "Fn-Function Bilayer Network",
       subtitle = "Showing functional modules associated with Fn abundance")

ggsave("fn_function_network.pdf", p_network, width = 12, height = 10)

# 6. 功能模块分析和可视化
# 热图展示主要功能类别
plot_function_heatmap <- function(cor_results, top_n = 30) {
  
  # 选择top功能
  top_pathways <- cor_results %>%
    arrange(desc(abs(partial_cor))) %>%
    head(top_n)
  
  # 创建矩阵
  cor_matrix <- matrix(
    top_pathways$partial_cor,
    nrow = 1,
    ncol = nrow(top_pathways)
  )
  colnames(cor_matrix) <- top_pathways$pathway
  rownames(cor_matrix) <- "Fn"
  
  # 注释
  ha <- HeatmapAnnotation(
    significance = ifelse(top_pathways$padj < 0.001, "***",
                          ifelse(top_pathways$padj < 0.01, "**",
                                 ifelse(top_pathways$padj < 0.05, "*", ""))),
    col = list(significance = c("***" = "red", "**" = "orange", "*" = "yellow", "" = "white"))
  )
  
  # 绘制热图
  ht <- Heatmap(
    cor_matrix,
    name = "Partial\nCorrelation",
    col = colorRamp2(c(-0.5, 0, 0.5), c("blue", "white", "red")),
    top_annotation = ha,
    column_title = "Fn-associated Metabolic Pathways",
    show_row_names = TRUE,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 8),
    column_names_rot = 45
  )
  
  pdf("fn_pathway_heatmap.pdf", width = 12, height = 4)
  draw(ht)
  dev.off()
}

plot_function_heatmap(partial_cor_results)
# 7. 功能桥识别
# 识别功能桥（连接正负相关功能的通路）
identify_functional_bridges <- function(network_data, cor_results) {
  
  # 获取正负相关的功能
  pos_functions <- cor_results %>%
    filter(partial_cor > 0, padj < 0.05) %>%
    pull(pathway)
  
  neg_functions <- cor_results %>%
    filter(partial_cor < 0, padj < 0.05) %>%
    pull(pathway)
  
  # 查找连接正负功能的边
  bridges <- network_data$edges %>%
    filter(
      (from %in% pos_functions & to %in% neg_functions) |
        (from %in% neg_functions & to %in% pos_functions)
    )
  
  return(bridges)
}

# 识别功能桥
functional_bridges <- identify_functional_bridges(network_data, partial_cor_results)

# 输出结果摘要
cat("Functional Analysis Summary:\n")
cat("===========================\n")
cat("Positively correlated functions:\n")
print(head(positive_functions))
cat("\nNegatively correlated functions:\n")
print(head(negative_functions))
cat("\nFunctional bridges identified:", nrow(functional_bridges), "\n")
# 8. 导出结果
# 保存所有结果
write.csv(partial_cor_results, "fn_pathway_correlations.csv", row.names = FALSE)
write.csv(gsea_results, "fn_gsea_results.csv", row.names = FALSE)
write.csv(network_data$nodes, "network_nodes.csv", row.names = FALSE)
write.csv(network_data$edges, "network_edges.csv", row.names = FALSE)
write.csv(functional_bridges, "functional_bridges.csv", row.names = FALSE)

# 创建结果报告
create_report <- function() {
  library(rmarkdown)
  
  # 生成报告模板...
  # 包含所有分析结果和图表
}



###——————根据humann的结果看看双歧杆菌对什么通路贡献最大——————###
###————————————###

genus_contribution <- read.csv("13_humann_result/genus_contribution_matrix.csv")

genus_contribution_sorted <- genus_contribution[order(-genus_contribution$Bifidobacterium), ]
# 将贡献文件按照

negative_negative_both_pathways <-read.csv("13_humann_result/和fn负相关且在crc中显著减少的通路.csv")

# 保留Pathway列不包含"|"的行
target_pathway <- negative_negative_both_pathways[!grepl("\\|", negative_negative_both_pathways$pathway), ]

target_pathway_name <- target_pathway$pathway

target_pathway_genus_contribution <- genus_contribution[genus_contribution$Pathway %in% target_pathway_name, ]

# 按照双歧杆菌的贡献排列顺序
target_pathway_genus_contribution_sorted <- target_pathway_genus_contribution[order(-target_pathway_genus_contribution$Bifidobacterium), ]


# 通路-属的样本平均丰度的宽数据
pathway_genus_abundance <- read.csv("13_humann_result/pathway_genus_abundance_wide.csv")


target_pathway_genus_abundance <- pathway_genus_abundance[pathway_genus_abundance$Pathway %in% target_pathway_name, ]

top_15_genus <- c(
  "Bacteroides","Prevotella","Blautia","Faecalibacterium","Escherichia",
  "Roseburia","Parabacteroides","Eubacterium","Alistipes","Firmicutes_unclassified",
  "Ruminococcus","Bifidobacterium","Clostridium","Lachnospiraceae_unclassified","Klebsiella",
  "Pathway")
target_pathway_15genus_abundance <- target_pathway_genus_abundance[,top_15_genus]

target_pathway_15genus_abundance_long <- melt(target_pathway_15genus_abundance ,
                                            id.vars = "Pathway",        # 标识变量
                                            variable.name = "genus",  # 变量名列
                                            value.name = "abundance") 

target_pathway_15genus_abundance_long<- target_pathway_15genus_abundance_long[target_pathway_15genus_abundance_long$abundance != 0, ]

# 所有样本中每个通路在哪个单位属中最多

result_abundance <- target_pathway_15genus_abundance_long  %>%
  group_by(Pathway) %>%
  filter(abundance == max(abundance)) %>%
  ungroup()

###——————target_pathway_15genus_relative_long做桑基图
# 修改为符合networkD3包要求的数据格式
# 创建节点名称数据框
nodes <- data.frame(name = c(as.character(target_pathway_15genus_abundance_long$Pathway), 
                             as.character(target_pathway_15genus_abundance_long$genus)) %>% unique())
# 把source、target转换为数字
target_pathway_15genus_abundance_long$IDPathway = match(target_pathway_15genus_abundance_long$Pathway, nodes$name)-1
target_pathway_15genus_abundance_long$IDgenus = match(target_pathway_15genus_abundance_long$genus, nodes$name)-1

library(networkD3)
# 正式绘图
p1 <- sankeyNetwork(Links = target_pathway_15genus_abundance_long, # 输入数据1
                    Nodes = nodes, # 输入数据2
                    Source = "IDPathway", # 来源变量
                    Target = "IDgenus", # 接受变量
                    Value = "abundance", # 关系权重
                    NodeID = "name", #节点名称
                    LinkGroup = 'Pathway', # 颜色分组
                    sinksRight = FALSE, # 设置最后一层标签位置在左/右
                    nodeWidth = 5, #节点格子宽度
                    fontSize = 5, #文本标签字体的大小
                    nodePadding = 4) #节点格子间空隙宽度
p1

saveNetwork(p1,"13_humann_result/abundance_sankey.html")

library(webshot)
webshot::install_phantomjs() # 安装 PhantomJS
webshot("13_humann_result/abundance_sankey.html" , "13_humann_result/abundance_sankey.png")
webshot("13_humann_result/abundance_sankey.html" , "13_humann_result/abundance_sankey.pdf")

###——————计算通路在单位属的丰度——————###
genus_abundance <-read.table("13_humann_result/genus_level_abundance.tsv",sep = "\t",header = T)

genus_mean_abundance <- data.frame(
  genus = genus_abundance$X,
  mean_abundance = genus_abundance$Mean_Abundance
)

t_pathway_genus_abundance <- t(pathway_genus_abundance) 

# 将第一行设置为列名
colnames(t_pathway_genus_abundance) <- as.character(unlist(t_pathway_genus_abundance[1, ]))

# 删除第一行
t_pathway_genus_abundance <- t_pathway_genus_abundance[-1, ]
t_pathway_genus_abundance <-as.data.frame(t_pathway_genus_abundance)

t_pathway_genus_abundance$genus <- row.names(t_pathway_genus_abundance)

pathway_genus_mean <-merge(genus_mean_abundance,t_pathway_genus_abundance,by="genus")

# 计算方法
library(dplyr)
# 方法1：基础R的向量化操作（最安全）
result_pathway_genus_mean <- pathway_genus_mean

# 将总丰度转换为数值向量
total_vec <- as.numeric(pathway_genus_mean[[2]])

# 对每个通路列进行计算
for(i in 3:ncol(pathway_genus_mean)) {
  # 转换为数值
  pathway_vec <- as.numeric(pathway_genus_mean[[i]])
  # 计算相对丰度
  relative <- pathway_vec / total_vec
  # 处理异常值
  relative[is.na(relative) | is.infinite(relative)] <- 0
  # 替换原列
  result_pathway_genus_mean[[i]] <- relative
}

result_pathway_genus_mean$mean_abundance <- NULL

rownames(result_pathway_genus_mean) <- result_pathway_genus_mean$genus
target_pathway_genus_relative <- result_pathway_genus_mean[,colnames(result_pathway_genus_mean) %in% target_pathway_name]

t_target_pathway_genus_relative <-t(target_pathway_genus_relative)

write.csv(t_target_pathway_genus_relative,file = "13_humann_result/target_pathway_genus_relative.csv")

t_target_pathway_genus_relative <- read.csv("13_humann_result/target_pathway_genus_relative.csv")

library(reshape2)

top_15_genus <- c(
  "Bacteroides","Prevotella","Blautia","Faecalibacterium","Escherichia",
  "Roseburia","Parabacteroides","Eubacterium","Alistipes","Firmicutes_unclassified",
  "Ruminococcus","Bifidobacterium","Clostridium","Lachnospiraceae_unclassified","Klebsiella",
  "X")

rownames(t_target_pathway_genus_relative) <- t_target_pathway_genus_relative$X
t_target_pathway_15genus_relative <- t_target_pathway_genus_relative[,top_15_genus]

# 转换为长数据
target_pathway_15genus_relative_long <- melt(t_target_pathway_15genus_relative ,
                  id.vars = "X",        # 标识变量
                  variable.name = "genus",  # 变量名列
                  value.name = "relative")     # 值列名

target_pathway_15genus_relative_long <- target_pathway_15genus_relative_long[target_pathway_15genus_relative_long$relative != 0, ]

# 所有样本中每个通路在哪个单位属中最多

result_relative <- target_pathway_15genus_relative_long  %>%
  group_by(X) %>%
  filter(relative == max(relative)) %>%
  ungroup()

genus_result_relative <- target_pathway_15genus_relative_long %>%
  group_by(genus) %>%
  summarise(
    relative = sum(relative, na.rm = TRUE),
    # ... 其他列
    .groups = 'drop'
  )

###——————target_pathway_15genus_relative_long做桑基图
# 修改为符合networkD3包要求的数据格式
# 创建节点名称数据框
nodes <- data.frame(name = c(as.character(target_pathway_15genus_relative_long$X), 
                             as.character(target_pathway_15genus_relative_long$genus)) %>% unique())
# 把source、target转换为数字
target_pathway_15genus_relative_long$IDPathway = match(target_pathway_15genus_relative_long$X, nodes$name)-1
target_pathway_15genus_relative_long$IDgenus = match(target_pathway_15genus_relative_long$genus, nodes$name)-1

library(networkD3)
# 正式绘图
p2 <- sankeyNetwork(Links = target_pathway_15genus_relative_long, # 输入数据1
                    Nodes = nodes, # 输入数据2
                    Source = "IDPathway", # 来源变量
                    Target = "IDgenus", # 接受变量
                    Value = "relative", # 关系权重
                    NodeID = "name", #节点名称
                    LinkGroup = 'X', # 颜色分组
                    sinksRight = FALSE, # 设置最后一层标签位置在左/右
                    nodeWidth = 10,#节点格子宽度
                    fontSize = 7, #文本标签字体的大小
                    nodePadding = 4) #节点格子间空隙宽度
p2

saveNetwork(p2,"13_humann_result/relative_sankey.html")

library(webshot)
webshot::install_phantomjs() # 安装 PhantomJS
webshot("13_humann_result/relative_sankey.html" , "13_humann_result/relative_sankey.png")
webshot("13_humann_result/relative_sankey.html" , "13_humann_result/relative_sankey.pdf")





library(reshape2)

long_data <- melt(target_pathway_genus_abundance,
                  # 标识变量，这些列保持不变
                  id.vars = c("Pathway"),
                  # 新列的名称
                  variable.name = "genus",
                   value.name = "abundance")

long_data_clean <- long_data[long_data$abundance != 0, ]


long_data_clean <- subset(long_data_clean, genus != "unclassified")

# 修改为符合networkD3包要求的数据格式
# 创建节点名称数据框
nodes <- data.frame(name = c(as.character(long_data_clean$Pathway), 
                             as.character(long_data_clean$genus)) %>% unique())
# 把source、target转换为数字
long_data_clean$IDPathway = match(long_data_clean$Pathway, nodes$name)-1
long_data_clean$IDgenus = match(long_data_clean$genus, nodes$name)-1

library(networkD3)
# 正式绘图
p1 <- sankeyNetwork(Links = long_data_clean, # 输入数据1
                    Nodes = nodes, # 输入数据2
                    Source = "IDPathway", # 来源变量
                    Target = "IDgenus", # 接受变量
                    Value = "abundance", # 关系权重
                    NodeID = "name", #节点名称
                    LinkGroup = 'Pathway', # 颜色分组
                    sinksRight = FALSE, # 设置最后一层标签位置在左/右
                    nodeWidth = 5, #节点格子宽度
                    fontSize = 15, #文本标签字体的大小
                    nodePadding = 4) #节点格子间空隙宽度
p1

library(dplyr)

# 在长数据中看每个通路中丰度最大的属
result <- long_data_clean %>%
  group_by(Pathway) %>%
  filter(abundance == max(abundance)) %>%
  ungroup()

###不要单独拿CTR的出来，结果还不如所有的###
library(data.table)
meta_humann <- read.csv("13_humann_result/meta_humann_no_adenoma_2204.csv")

meta_humann_ctr <- subset(meta_humann, Study.condition == "CTR")
ctr_sample <- meta_humann_ctr$SampleID
pathway_filtered <- fread("13_humann_result/pathway_abundance_no_adenoma_2204.txt")
pathway_filtered <- as.data.frame(pathway_filtered)
rownames(pathway_filtered) <- pathway_filtered$V1
pathway_filtered$V1 <- NULL


pathway_ctr <- pathway_filtered[ , ctr_sample]

write.csv(pathway_ctr,"13_humann_result/pathway_abundance_ctr_1053.csv")

library(stringr)
pathway_ctr <- read.csv("13_humann_result/pathway_abundance_ctr_1053.csv",row.names = 1)

# 将目标通路保留
target_pathway_ctr <- pathway_ctr[str_detect(rownames(pathway_ctr), 
                                 paste(target_pathway_name, collapse = "|")), ]

# 将目标通路|物种保留
target_pathway_ctr_species <- target_pathway_ctr[grepl("\\|", rownames(target_pathway_ctr)), ]

target_pathway_ctr_species$pathway <-rownames(target_pathway_ctr_species)

library(tidyr)

# 将pathway列按"|"分割成多行（长格式）
target_pathway_ctr_species <- target_pathway_ctr_species %>%
  separate(pathway, into = c("pathway", "genus"), sep = "\\|", extra = "merge")

# 按照物种计算平均值
target_pathway_ctr_species$mean <- rowMeans(target_pathway_ctr_species[, 1:(ncol(target_pathway_ctr_species)-2)], na.rm = TRUE)

target_pathway_ctr_species_mean <- data.frame(
  pathway = target_pathway_ctr_species$pathway,
  genus = target_pathway_ctr_species$genus,
  mean_abundance = target_pathway_ctr_species$mean
)

target_pathway_ctr_species_mean <- subset(target_pathway_ctr_species_mean, genus != "unclassified")
ctr_species_result <- target_pathway_ctr_species_mean %>%
  group_by(pathway) %>%
  filter(mean_abundance == max(mean_abundance)) %>%
  ungroup()


# 按照通路、属合并丰度，合并的单元格丰度相加
target_pathway_ctr_genus <- target_pathway_ctr_species %>%
  mutate(genus_name = gsub(".*g__([^.]+).*", "\\1", genus)) %>%
  group_by(pathway,genus_name) %>%
  summarise(across(where(is.numeric), sum), .groups = "drop") %>%
  ungroup()
# 计算平均值
target_pathway_ctr_genus$mean <- rowMeans(target_pathway_ctr_genus[, 3:ncol(target_pathway_ctr_genus)], na.rm = TRUE)

# 提取通路、属、丰度均值
target_pathway_ctr_genus_mean <- data.frame(
  pathway = target_pathway_ctr_genus$pathway,
  genus = target_pathway_ctr_genus$genus_name,
  mean_abundance = target_pathway_ctr_genus$mean
)


# 去掉unclassified
target_pathway_ctr_genus_mean <- subset(target_pathway_ctr_genus_mean, genus != "unclassified")
# ctr样本中每个通路贡献最大的属
ctr_result <- target_pathway_ctr_genus_mean %>%
  group_by(pathway) %>%
  filter(mean_abundance == max(mean_abundance)) %>%
  ungroup()

# 看一下每个单位属对通路的贡献
# 用平均通路-属丰度除以平均属的丰度
target_pathway_ctr_genus_relative <-merge(target_pathway_ctr_genus_mean,genus_mean_abundance,by = "genus")

target_pathway_ctr_genus_relative$relative <-target_pathway_ctr_genus_relative$mean_abundance.x / target_pathway_ctr_genus_relative$mean_abundance.y

# 去掉unclassified
target_pathway_ctr_genus_relative <- subset(target_pathway_ctr_genus_relative, genus != "unclassified")

# ctr样本中每个通路在哪个单位属中最多
ctr_result_relative <-target_pathway_ctr_genus_relative %>%
  group_by(pathway) %>%
  filter(relative == max(relative)) %>%
  ungroup()
####—————————————以上做的目前全部作废————————————####



######所有pathway的热图，展示通路的分布和个数，表达我们是用这些通路构建的网络######

#pathway <- read.delim("13_humann_result/humann2_pathabundance_cpm.txt",sep = "\t", header = T,row.names = 1)

# 去掉有|物种注释的行
#pathway <- pathway[!grepl("\\|", rownames(pathway)), ]

# 删除行名为 UNMAPPED 和 UNINTEGRATED 的行
#only_pathway <- pathway[!rownames(pathway) %in% c("UNMAPPED", "UNINTEGRATED"), ]

#write.csv(only_pathway, file = "13_humann_result/humann2_only_pathway_abundance_cpm.csv")

only_pathway <- read.csv("13_humann_result/humann2_only_pathway_abundance_cpm.csv", row.names = 1)

# 计算每行（通路）的平均值，按平均值降序排序
only_pathway <- only_pathway[order(-rowMeans(only_pathway, na.rm = TRUE)), ]

library(pheatmap)
library(tidyverse)
library(ggplot2)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv", check.names = FALSE)

sample_humann <- data.frame(SampleID =colnames(only_pathway))

metadata_humann <- left_join(sample_humann, metadata, by="SampleID")

# 转换为矩阵
only_pathway <- log2(only_pathway+1)

col_annotation <- data.frame(
  country = metadata_humann$country,
  condition = metadata_humann$Study.condition,
  continent = metadata_humann$continent,
  row.names = metadata_humann$SampleID
)

metacyc_group <- read_tsv("13_humann_result/pathway.level.ID.txt", na = c("", "NA", "."), comment = "#", name_repair = "minimal",col_names = FALSE)

metacyc_group$X1 <- paste0("|", metacyc_group$X1, "|")

pathway_level <- data.frame(
  ID = metacyc_group$X1,
  category = metacyc_group$X4
)

pathway_level$category[is.na(pathway_level$category)] <- "none"

# 将pathway_level ID列内容中的|删除
pathway_level$ID <- gsub("\\|", "", pathway_level$ID)

pathway <- data.frame(
  ID = row.names(only_pathway)
)

# 将pathway ID列:以及后面的部分删除
pathway$ID <- sub(":.*", "", pathway$ID)

row_annotation <- left_join(pathway, pathway_level, by="ID")

row_annotation$category[is.na(row_annotation$category)] <- "none"

row_annotation <- unique(row_annotation)

rownames(row_annotation) <- rownames(only_pathway)

row_annotation$ID <- NULL

# category列只保留Amino Acid Biosynthesis、Nucleoside and Nucleotide Biosynthesis、Cofactor, Carrier, and Vitamin Biosynthesis、Fatty Acid and Lipid Biosynthesis和Carbohydrate Biosynthesis

# 定义需要保留的分类
keep_cats <- c(
  "Amino Acid Biosynthesis",
  "Nucleoside and Nucleotide Biosynthesis",
  "Cofactor, Carrier, and Vitamin Biosynthesis",
  "Fatty Acid and Lipid Biosynthesis",
  "Carbohydrate Biosynthesis"
)

# 不在列表里的 category 全部改为 others
row_annotation$category[!row_annotation$category %in% keep_cats] <- "others"

# === 定义注释颜色 ===
annotation_colors <- list(
  category = c("Amino Acid Biosynthesis" = "#2ecc71", 
               "Nucleoside and Nucleotide Biosynthesis" = "#9b59b6", 
               "Cofactor, Carrier, and Vitamin Biosynthesis" = "#f39c12",
               "Fatty Acid and Lipid Biosynthesis" = "#e74c3c",
               "Carbohydrate Biosynthesis" = "#3498db",
               "others" = "grey80")
)

# 进阶热图（带聚类、标准化等）
pathway1 <- pheatmap(only_pathway,
         #annotation_col = col_annotation,
         annotation_row = row_annotation,
         annotation_colors = annotation_colors, # 注释颜色
         scale = "none",              # 按行标准化 ("row", "column", "none")
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         show_rownames = FALSE,       # 显示行名
         show_colnames = FALSE,       # 显示列名
         fontsize = 10,              # 字体大小
         fontsize_row = 8,
         fontsize_col = 8,
         color = colorRampPalette(c("lightgrey", "#fee3ce", "#b7282e"))(100),
         border_color = NA)          # 去除边框
pathway1

ggsave(filename = "13_humann_result/all_pathway_pheatmap.pdf",pathway1)



######通路出现率分布（prevalence）直方图/累积分布######
library(ggplot2)
library(dplyr)

only_pathway <- read.csv("13_humann_result/humann2_only_pathway_abundance_cpm.csv", row.names = 1)

# 计算每个通路的出现率（prevalence）
calculate_prevalence <- function(pathway_data) {
  # 计算每个通路在多少比例的样本中出现
  prevalence <- apply(pathway_data, 1, function(x) {
    sum(x > 0, na.rm = TRUE) / length(x)
  })
  return(prevalence)
}

prevalence <- calculate_prevalence(only_pathway)

# 转换为数据框
prevalence_df <- data.frame(
  pathway = names(prevalence),
  prevalence = prevalence
)

# 方法1：直方图（Histogram）
p1 <- ggplot(prevalence_df, aes(x = prevalence)) +
  geom_histogram(bins = 30, fill = "#69b3a2", color = "black", alpha = 0.7) +
  labs(
    x = "prevalence",
    y = "pathway number"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

p1

# 方法2：累积分布图（Cumulative Distribution）
prevalence_sorted <- sort(prevalence)
cumulative_df <- data.frame(
  prevalence = prevalence_sorted,
  cumulative_count = 1:length(prevalence_sorted)
)

p2 <- ggplot(cumulative_df, aes(x = prevalence, y = cumulative_count)) +
  geom_line(color = "#404080", size = 1.2) +
  geom_point(color = "#404080", size = 0.5, alpha = 0.5) +
  labs(
    x = "Prevalence",
    y = "Cumulative number of pathways"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

p2

# 方法3：组合图（直方图 + 累积分布）
library(gridExtra)
grid.arrange(p1, p2, ncol = 2)

# 方法4：密度图
p3 <- ggplot(prevalence_df, aes(x = prevalence)) +
  geom_density(fill = "#69b3a2", alpha = 0.6, color = "black") +
  geom_rug(alpha = 0.5) +
  labs(
    x = "Prevalence",
    y = "density"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

p3

# 输出基本统计信息
cat("\n===== 通路出现率统计摘要 =====\n")
print(summary(prevalence))

cat("\n通路总数:", length(prevalence), "\n")
cat("出现率 > 50%的通路数:", sum(prevalence > 0.5), "\n")
cat("出现率 > 80%的通路数:", sum(prevalence > 0.8), "\n")
cat("出现率 < 20%的通路数:", sum(prevalence < 0.2), "\n")

# 保存图片
ggsave("13_humann_result/pathway_prevalence_histogram.pdf", plot = p1)
ggsave("13_humann_result/pathway_prevalence_cumulative.pdf", plot = p2)
ggsave("13_humann_result/pathway_prevalence_density.pdf", plot = p3)



######pathway的堆叠柱状图######
setwd("D:/crc")

library(ggplot2)
library(reshape2)
library(tidyverse)
library(RColorBrewer)

only_pathway <- read.csv("13_humann_result/humann2_only_pathway_abundance_cpm.csv", row.names = 1)

# 数据转换为长格式
only_pathway$Pathway <- rownames(only_pathway)
only_pathway_long <- melt(only_pathway, id.vars = "Pathway", 
                  variable.name = "Sample", 
                  value.name = "abundance")

only_pathway_long$ID <- only_pathway_long$Pathway

# 导入metacyc层级分类表
metacyc_group <- read_tsv("13_humann_result/pathway.level.ID.txt", na = c("", "NA", "."), comment = "#", name_repair = "minimal",col_names = FALSE)

metacyc_group$X1 <- paste0("|", metacyc_group$X1, "|")

pathway_level <- data.frame(
  ID = metacyc_group$X1,
  category = metacyc_group$X4
)

pathway_level$category[is.na(pathway_level$category)] <- "none"

# 将pathway_level ID列内容中的|删除
pathway_level$ID <- gsub("\\|", "", pathway_level$ID)

# 将only_pathway_long ID列:以及后面的部分删除
only_pathway_long$ID <- sub(":.*", "", only_pathway_long$ID)

long <- left_join(only_pathway_long,pathway_level, by="ID")

long <- unique(long)

# 将同一个样本中同属于一个category的通路的丰度相加
category_long <- long %>%
  group_by(Sample, category) %>%  # 按这两列分组
  summarise(abundance = sum(abundance, na.rm = TRUE))  # 求和，na.rm=TRUE 忽略空值

# 取所有sample的平均丰度最高的前10个category，保留前10个category的名字，剩下的变为others

library(dplyr)  # 加载数据处理包，没有的话先安装：install.packages("dplyr")

# 计算所有样本的category平均丰度
avg_abundance <- category_long %>%
  group_by(category) %>%        # 按分类分组
  summarise(mean_abun = mean(abundance, na.rm = TRUE)) %>%  # 计算每个分类的平均丰度
  arrange(desc(mean_abun)) %>%  # 按平均丰度降序排列
  ungroup()

#3. 提取平均丰度最高的前10个category
top10_category <- head(avg_abundance$category, 11)
top10_category <- c("Amino Acid Biosynthesis",
                    "Nucleoside and Nucleotide Biosynthesis",     
                    "Cofactor, Carrier, and Vitamin Biosynthesis",
                    "Fatty Acid and Lipid Biosynthesis",          
                    "Carbohydrate Biosynthesis",                  
                    "Cell Structure Biosynthesis",                
                    "Glycolysis",                                 
                    "Carbohydrate Degradation",                   
                    "Nucleoside and Nucleotide Degradation",      
                    "Secondary Metabolite Biosynthesis")

#4. 生成新分类列：Top10保留原名，其余改为others
category_long$new_category <- ifelse(category_long$category %in% top10_category, category_long$category, "others")

# 绘制堆叠柱状图
#p_stack <- ggplot(category_long, aes(x = Sample, y = abundance, fill = new_category)) +
#  geom_bar(stat = "identity",width = 1.0) +
#  theme_bw() +
#  scale_y_continuous(expand = c(0, 0))+
#  labs(x = "Sample", y = "relative_abundance", fill = "Pathway_category") +
#  theme(axis.text.x = element_blank(),
#        axis.ticks.x = element_blank()  # 去掉横坐标刻度线
#        )
#p_stack

# 2. 指定通路（堆叠）顺序
category_order <- c("Amino Acid Biosynthesis",
                   "Nucleoside and Nucleotide Biosynthesis",     
                   "Cofactor, Carrier, and Vitamin Biosynthesis",
                   "Fatty Acid and Lipid Biosynthesis",          
                   "Carbohydrate Biosynthesis",                  
                   "Cell Structure Biosynthesis",                
                   "Glycolysis",                                 
                   "Carbohydrate Degradation",                   
                   "Nucleoside and Nucleotide Degradation",      
                   "Secondary Metabolite Biosynthesis",
                   "others")  # 你想要的顺序
category_long$new_category <- factor(category_long$new_category, levels = category_order)

# Set3前11个颜色，和上面顺序一一对应
my_colors <- c(
  "Amino Acid Biosynthesis" = "#8DD3C7",
  "Nucleoside and Nucleotide Biosynthesis" = "#FFFFB3",
  "Cofactor, Carrier, and Vitamin Biosynthesis" = "#BEBADA",
  "Fatty Acid and Lipid Biosynthesis" = "#FB8072",
  "Carbohydrate Biosynthesis" = "#80B1D3",
  "Cell Structure Biosynthesis" = "#FDB462",
  "Glycolysis" = "#B3DE69",
  "Carbohydrate Degradation" = "#FCCDE5",
  "Nucleoside and Nucleotide Degradation" = "#CCEBC5",
  "Secondary Metabolite Biosynthesis" = "#BC80BD",
  "others" = "#D9D9D9"
)

# 给横坐标Sample排序，按照Amino Acid Biosynthesis category的丰度从高到低排序
sample_order <- category_long %>%
  filter(new_category == "Amino Acid Biosynthesis") %>%
  arrange(desc(abundance)) %>%
  pull(Sample)

category_long$Sample <- factor(category_long$Sample, levels = sample_order)

p_stack <- ggplot(category_long, aes(x = Sample, y = abundance, fill = new_category)) +
  geom_col(position = "fill", linewidth =0.2, width = 1, alpha =0.5) +
  theme_bw() +
  scale_y_continuous(expand = c(0, 0))+
  scale_fill_manual(values = my_colors) +
  labs(x = "Sample", y = "relative_abundance", fill = "Pathway_category") +
  theme(axis.ticks.x = element_blank(),  # 去掉横坐标刻度线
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
print(p_stack)

ggsave(filename = "13_humann_result/pathway_category_stack_bar.pdf", 
       p_stack, width = 11, height = 7)



######展示物种-通路关联矩阵：行为物种，列为通路，颜色深浅是humann丰度值######
setwd("D:/crc/")

pathway <- read.delim("13_humann_result/humann2_pathabundance_cpm.txt",sep = "\t", header = T,row.names = 1)

# 原始数据框 pathway
known_pathway <- pathway[!grepl("UNMAPPED|UNINTEGRATED|unclassified", rownames(pathway)), ]

# 保留行名含有 | 的行；! 代表取反：删除不包含 |
known_pathway_with_species <- known_pathway[grepl("\\|", rownames(known_pathway)), ]

library(tidyverse)

known_pathway_with_species <- known_pathway_with_species %>%
  rownames_to_column("rn") %>%
  separate(rn, into = c("pathway", "species"), sep = "\\|", remove = TRUE)

known_pathway_with_species$mean_cpm <- rowMeans(known_pathway_with_species[, 3:2281], na.rm = TRUE)

pathway_species_abun <- data.frame(
  pathway = known_pathway_with_species$pathway,
  species = known_pathway_with_species$species,
  mean_cpm = known_pathway_with_species$mean_cpm
)

pathway_species_abun$log_mean_cpm <-log10(pathway_species_abun$mean_cpm)


library(pheatmap)
library(tidyr)
library(dplyr)

# 将数据框转换为矩阵格式
heatmap_data <- pathway_species_abun %>%
  select(species, pathway, log_mean_cpm) %>%
  pivot_wider(names_from = pathway, 
              values_from = log_mean_cpm,
              values_fill = 0) %>%
  column_to_rownames("species")

# 绘制热图
p_heat <- pheatmap(heatmap_data,
         color = colorRampPalette(c("#B6B3D6", "white", "#E9687A"))(100),
         scale = "none",
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         clustering_method = "ward.D2",
         treeheight_row = 0,
         treeheight_col = 0,
         show_rownames = FALSE,
         show_colnames = FALSE,
         fontsize = 20,
         cutree_rows = 3,
         main = "Pathway-Species Heatmap (log mean CPM)")
print(p_heat)

ggsave(filename = "13_humann_result/Pathway_Species_log_mean_CPM_Heatmap.pdf",
       p_heat, width = 9.5, height = 10)


















