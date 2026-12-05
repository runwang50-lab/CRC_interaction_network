library(ggplot2)
library(dplyr)

######很久之前开题的，作废了######
metadata <- read.table("all.去批次.metadata.delete0.txt",header = T,sep = "\t")
# 填补空白
metadata [metadata  == ""] <- "unknown"  # 填补空字符串
metadata [is.na(metadata)] <- "unknown"  # 填补NA值

metadata_graph <- metadata %>%
  group_by(country, Group) %>%
  summarise(count = n()) %>%
  ungroup()

metadata_graph <- metadata_graph %>% mutate(country=factor(country),
                                            Group=factor(Group))

p1 <- ggplot(metadata_graph, aes(x = country, y = count, fill = Group)) +
  geom_bar(stat = "identity",width = 0.5,
           position = "stack")+
  scale_y_continuous(expand = c(0,0),limits = c(0,600))+
  theme(panel.background = element_blank(),
        axis.line = element_line(),
        legend.position = "bottom")+
  scale_fill_manual(values = c("#f7a895","#fbf398","#d7e698"))

p1

ggsave(p1,filename = "sample_distribution.pdf")

# 性别分布圆环图
metadata_circle <- metadata %>%
  group_by(Gender) %>%
  summarise(count = n()) %>%
  ungroup()

# 计算比例和标签位置
metadata_circle $percentage <- metadata_circle $count / sum(metadata_circle $count) * 100
metadata_circle $ymax <- cumsum(metadata_circle $count)  # 计算累积值
metadata_circle $ymin <- c(0, head(metadata_circle $ymax, n = -1))  # 计算每个扇区的起始位置
metadata_circle $label_position <- (metadata_circle $ymax + metadata_circle $ymin) / 2  # 标签位置

p2 <- ggplot(metadata_circle, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = Gender)) +
  geom_rect() +  # 绘制矩形（用于极坐标系）
  coord_polar(theta = "y") +  # 转换为极坐标系
  xlim(c(2, 4)) +  # 设置x轴范围，中间留出空白区域
  theme_void() +  # 去除背景和坐标轴
  geom_text(aes(x = 3.5, y = label_position, label = paste0(round(percentage, 1), "%")),  # 添加标签
            color = "white", size = 5) +  # 设置标签样式
  scale_fill_manual(values = c("#decbe4","#fed9a6","#b3cde3"))
p2
ggsave(p2,filename = "sample_gender.pdf")

metadata <- read.table("all.去批次.metadata.delete0.txt",header = T,sep = "\t")

metadata [metadata  == ""] <- "unknown"  # 填补空字符串
metadata [is.na(metadata)] <- "unknown"  # 填补NA值

metadata_graph <- metadata %>%
  group_by(Group) %>%
  summarise(count = n()) %>%
  ungroup()



###————————————————————————————————————————###
######样本分布世界地图，按照大洲上色######
###————————————————————————————————————————###
setwd("D:/crc/")

library(ggplot2)
library(rnaturalearth)
library(rnaturalearthdata)
library(dplyr)
library(sf)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

# 统计每个大洲的样本数量
continent_counts <- metadata  %>%
  group_by(continent) %>%
  summarise(sample_count = n())

# 获取世界地图数据
world <- ne_countries(scale = "medium", returnclass = "sf")

# 合并样本数据到地图数据
# 注意：需要匹配大洲名称
world_data <- world %>%
  left_join(continent_counts, by = c("continent" = "continent"))

# 绘制地图
map1 <- ggplot() +
  geom_sf(data = world_data,aes(fill = sample_count), 
          color = "white", size = 0.2, alpha = 0.7) +
  scale_fill_gradient(low = "#d7e0ed", high = "#7f9cc5", 
                      na.value = "lightgrey",
                      name = "Sample count") +
  theme_void() +
  labs(title = "Sample distribution maps") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "right"
  )
map1

# 保存图片 (可选)
ggsave("03_sample_condition/continent_map.pdf", 
       map1, width = 9,height = 7)



###————————————————————————————————————————###
######每个国家的crc，腺瘤和ctr样本分布饼图，圆饼的大小表示国家的样本总数######
###————————————————————————————————————————###
setwd("D:/crc/")

library(scatterpie)
library(ggplot2)
library(dplyr)
library(maps)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

# 1. 统计每个国家每种健康状况的样本数
country_condition <- metadata %>%
  group_by(country, Study.condition) %>%
  summarise(count = n(), .groups = 'drop') %>%
  tidyr::pivot_wider(names_from = Study.condition, 
                     values_from = count, 
                     values_fill = 0)

# 2. 计算每个国家的总样本数（用于设置饼图大小）
country_total <- metadata %>%
  group_by(country) %>%
  summarise(total = n())

# 3. 合并数据
plot_data <- country_condition %>%
  left_join(country_total, by = "country")

# 4. 获取国家的经纬度坐标
world_cities <- world.cities %>%
  filter(capital == 1) %>%
  select(country = country.etc, long, lat) %>%
  distinct(country, .keep_all = TRUE)

# 国家名称映射（处理命名差异）
# "AUS", "CHN", "Canada", "FRA", "GER", "ITA", "JAP", "USA"
# "Australia", "China", "Canada", "France", "Germany", "Italy", "Japan", "USA"
plot_data  <- plot_data  %>%
  mutate(
    country = recode(
      country,
      "AUS" = "Australia",
      "CHN" = "China",
      "Canada" = "Canada",
      "FRA" = "France",
      "GER" = "Germany",
      "ITA" = "Italy",
      "JAP" = "Japan",
      "USA" = "USA"
    )
  )

country_mapping <- data.frame(
  country_data = c("AUS", "CHN", "Canada", "FRA", "GER", "ITA", "JAP", "USA"),
  country_map = c("Australia", "China", "Canada", "France", "Germany", "Italy", "Japan", "USA")
)

plot_data <- plot_data %>%
  left_join(world_cities, by = "country")

# 5. 绘制地图上的散点饼图
world_map <- map_data("world")

# 获取健康状况列名（用于饼图分类）
condition_cols <- setdiff(names(plot_data), c("country", "total", "long", "lat"))

pie1 <- ggplot() +
  geom_map(data = world_map, map = world_map,
           aes(long, lat, map_id = region),
           fill = "lightgray", color = "white", size = 0.1) +
  geom_scatterpie(aes(x = long, y = lat, r = log10(total + 1)*3),  # r控制饼图大小
                  data = plot_data,
                  cols = condition_cols,
                  alpha = 1) +
  scale_fill_brewer(palette = "Set3", name = "study condition") +
  coord_fixed(1) +
  theme_void() +
  labs(title = "Distribution of health conditions in various countries") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "right"
  )
pie1

ggsave(filename = "03_sample_condition/study_condition_pie1.pdf", pie1)




# 去掉地图上的位置
library(scatterpie)
library(ggplot2)
library(svglite)

# 设置位置
plot_data$x <- c(1, 21, 41, 61, 1, 21, 41, 61)
plot_data$y <- c(21, 21, 21, 21, 1, 1, 1, 1)

# 标准化饼图大小（可以调整缩放因子）
plot_data$radius <- log10(plot_data$total + 1)*3

# 绘制
pie3 <- ggplot() + 
  geom_scatterpie(aes(x = x, y = y, r = radius), 
                  data = plot_data,
                  cols = c("CRC", "CTR", "Adenoma"),
                  color = NA) + 
  coord_equal() +
  theme_void() +
  scale_fill_manual(values = c("CRC" = "#f6b5c6", 
                               "CTR" = "#A8D5BA", 
                               "Adenoma" = "#FFE66D")) +
  geom_text(data = plot_data, aes(x = x, y = y + radius + 0.3, label = country),
            size = 4, fontface = "bold") +
  geom_text(data = plot_data, aes(x = x, y = y - radius - 0.3, label = paste0("n=", total)),
            size = 3) +
  labs(fill = "Type",
       title = "Distribution of CRC, CTR and Adenoma by Country\n(Pie size proportional to total)") +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
pie3

ggsave(filename = "03_sample_condition/study_condition_pie3.svg", pie3)




###————————————————————————————————————————###
######每个国家的crc，腺瘤和ctr样本分布饼图，圆饼的大小一样，有颜色的面积表示国家的样本总数######
###————————————————————————————————————————###

library(ggplot2)
library(dplyr)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

# 统计数据
country_condition_summary <- metadata %>%
  group_by(country, Study.condition) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(country) %>%
  mutate(
    total = sum(count),
    percentage = count / total * 100,
    label = paste0(Study.condition, "\n", count, " (", round(percentage, 1), "%)")
  )

# 绘制分面饼图
pie2 <- ggplot(country_condition_summary, 
       aes(x = "", y = count, fill = Study.condition)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 0) +
  facet_wrap(~ paste0(country, "\ncounts:", total), ncol = 3) +
  scale_fill_brewer(palette = "Set3", name = "study condition") +
  theme_void() +
  labs(title = "Distribution of health conditions in various countries") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    strip.text = element_text(size = 10, face = "bold"),
    legend.position = "bottom"
  )
pie2

ggsave(filename = "03_sample_condition/study_condition_pie2.pdf", pie2)



###————————————————————————————————————————###
######环形图展示sample信息######
###————————————————————————————————————————###


library(circlize)
library(ggplot2)


# BMI的箱线散点图

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

metadata$BMI[metadata$BMI == "unknown"] <- NA
metadata$BMI <- as.numeric(metadata$BMI)

bmi <- metadata$BMI #获取BMI数据

bmi_label <- data.frame("x" = rep('class',3),
                        "y" = c(median(na.omit(bmi)),
                                quantile(na.omit(bmi), 0.25),
                                quantile(na.omit(bmi), 0.75)))

bmi_data <-
  metadata$BMI %>% #提取BMI数据构建数据框plot
  data.frame(class = "class", value = .)

plot_bmi <- ggplot(bmi_data,aes(x = class, y = value)) +
  geom_boxplot(outlier.shape = NA,width = 0.4) + #箱线图
  geom_dotplot(binaxis = "y",color = "#FF0000",
               fill = "#FF0000",binwidth = 0.18,
               stackdir = "center") + #plot散点
  theme_bw() +
  labs(x = "", y = "", title = "BMI") +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))+
  geom_label(data = bmi_label, aes(x=x,y=y,label=y),
             label.size=NA,
             colour = "white",fill=alpha('grey80',0.8),size=4)
plot_bmi

ggsave(filename = "03_sample_condition/BMI_boxplot.pdf",plot_bmi)


# Age的箱线散点图

library(circlize)
library(ggplot2)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

metadata$Age[metadata$Age == "unknown"] <- NA
metadata$Age <- as.numeric(metadata$Age)

#age散点箱线图和前面的bmi一样的操作
age <- metadata$Age #获取age数据
age_label <- data.frame("x" = rep('class',3),
                        "y" = c(median(na.omit(age)),
                                quantile(na.omit(age), 0.25),
                                quantile(na.omit(age), 0.75)))
plot_age <-
  metadata$Age %>% #提取数据构建数据框plot
  data.frame(class = "class", value = .) %>%
  ggplot(aes(x = class, y = value)) +
  geom_boxplot(outlier.shape = NA, width = 0.4) + #箱线图
  geom_dotplot(binaxis = "y",color = "#332288",
               fill = "#332288",binwidth = 0.18,
               stackdir = "center",dotsize = 2) + #plot散点
  theme_bw() +
  labs(x = "", y = "", title = "Age\n(year)") +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))+
  geom_label(data = age_label, aes(x=x,y=y,label=sprintf("%.1f", y)),
             label.size=NA,
             colour = "white",fill=alpha('grey80',0.8),size=4)
plot_age

ggsave(filename = "03_sample_condition/Age_boxplot.pdf", plot_age)


# 性别，患病阶段，发病位置堆叠柱状图
# 性别堆叠柱状图
library(ggplot2)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

sex <- metadata$Sex#获取性别数据

sex_label <- data.frame("x" = rep('class',3),#构建比例数据
                        "y" = c(prop.table(table(sex))[1] * 100, #计算占比
                                prop.table(table(sex))[2] * 100,
                                prop.table(table(sex))[3] * 100))

sex_label$gender <- rownames(sex_label)#设置分组

plot_sex <- ggplot(sex_label, aes(x = x, y = y, fill = gender))+
  geom_col(color='black')+  #堆叠图
  geom_text(aes(label = sprintf("%.1f", y)),angle=90,
            color='white',size=8,fontface='bold',
            position = position_stack(vjust = 0.5))+
  scale_fill_manual(values = c("female"='#F2300F',"male"='#E1BD6D','unknown'='grey60')) +
  theme_void()+
  labs(x = "", y = "",title = 'Gender (%)') +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5,angle = 45,vjust = 0.5),
        plot.margin = margin(t=10,r=0,b=3,l=0,unit = "mm"))
plot_sex


# 患病阶段堆叠柱状图

# 假设你的数据框叫 df，列名叫 stage
#metadata <- metadata %>%
#  mutate(Stage_grouped = case_when(
#    Stage == "CTR" ~ "CTR",
#    Stage == "Adenoma" ~ "Adenoma",
#    Stage %in% c("CRC_stage_0", "CRC_stage_I", "CRC_stage_II", "Early") ~ "Early_CRC",
#    Stage %in% c("CRC_stage_III", "CRC_stage_IV", "Advanced") ~ "Advanced_CRC",
#    TRUE ~ "Unknown_CRC"  # 将 unknown 归为 Unknown
#  ))

#write.csv(metadata,file = "00_origin_abundance/00_Metadata_2025_final.csv",row.names = FALSE)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

stage <- metadata$Stage_grouped # 获取性别数据

stage_label <- data.frame("x" = rep('class',5), # 构建比例数据
                       "y" = c(prop.table(table(stage))[1] * 100, # 计算占比
                               prop.table(table(stage))[2] * 100,
                               prop.table(table(stage))[3] * 100,
                               prop.table(table(stage))[4] * 100,
                               prop.table(table(stage))[5] * 100))
stage_label$stage <- rownames(stage_label)#设置分组

plot_stage <- ggplot(stage_label, aes(x = x, y = y, fill = stage))+
  geom_col(color='black')+
  geom_text(aes(label = sprintf("%.1f", y)),angle=90,
            color='white',size=6,fontface='bold',
            position = position_stack(vjust = 0.5))+
  scale_fill_manual(values = c("CTR"='#046C9A',"Adenoma"='#ABDDDE',
                               'Early_CRC'='#ECCBAE','Advanced_CRC'='#D69C4E','Unknown_CRC'='grey60')) +
  theme_void()+
  labs(x = "", y = "",title = 'Disease stage') +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5,angle = 45,vjust = 0.5),
        plot.margin = margin(t=10,r=0,b=3,l=0,unit = "mm"))
plot_stage


# 发病位置堆叠柱状图

location <- metadata$Primary.Tumor.Location

location_label <- data.frame("x" = rep('class',4), # 构建比例数据
                         "y" = c(prop.table(table(location))[1] * 100, # 计算占比
                                 prop.table(table(location))[2] * 100,
                                 prop.table(table(location))[3] * 100,
                                 prop.table(table(location))[4] * 100))

location_label$location <- rownames(location_label) # 设置分组

plot_location <- ggplot(location_label, aes(x = x, y = y, fill = location))+
  geom_col(color='black')+
  geom_text(aes(label = sprintf("%.1f", y)),angle=90,
            color='white',size=8,fontface='bold',
            position = position_stack(vjust = 0.5))+
  scale_fill_manual(values = c("left_sided"='#3B9AB2',"right_sided"='#F21A00',"multiple_sites"= '#e49832','unknown'='grey60')) +
  theme_void()+
  labs(x = "", y = "",title = 'IRIS (%)') +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5,angle = 45,vjust = 0.5),
        plot.margin = margin(t=10,r=0,b=3,l=0,unit = "mm"))

plot_location

#把后面三个拼起来，便于collect legend
library(patchwork)

bar_combine <- plot_sex+plot_stage+plot_location+plot_layout(ncol = 3, widths = c(1,1,1),guides='collect')
bar_combine

ggsave(filename = "03_sample_condition/sex_stage_location_stacked_bar.pdf", bar_combine)


# 画环形图，样本太多没办法画，会聚集在一起，看不清每个样本
# plot circle
setwd("D:/crc/")
library(circlize)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

metadata$BMI[metadata$BMI == "unknown"] <- NA
metadata$BMI <- as.numeric(metadata$BMI)
metadata$Age[metadata$Age == "unknown"] <- NA
metadata$Age <- as.numeric(metadata$Age)

df <- metadata
df$subject_id_random <- rownames(df)

#修饰数据，按照Age从小到大排列
df <- data.frame(factors = df$subject_id_random,x = 1,y = 1,df,stringsAsFactors = TRUE) %>%
  dplyr::arrange(Age) %>%
  dplyr::mutate(factors = factor(factors, levels = factors))

#circle 布局
circos.clear()
circos.par("track.height" = 0.2,
                         start.degree = 90,
                         clock.wise = TRUE,
                         gap.after = c(rep(0, nrow(df) - 1), 90),
                         cell.padding = c(0, 0, 0, 0),
                         circle.margin = c(0.1, 0.1, 0.1, 0.1))

#初始化Circos 图
circos.initialize(factors = df$factors,
                  x = df$x,
                  xlim = c(0.5, 1.5))

##plot最外圈第一层age
#原文中展示的图显示，这部分采取的是棒棒糖图的展示方式
#那么在circle中就需要plot line和point组合
#需要使用circos.track添加轨道，绘制文本，点和线，分别使用circlize的circos.text，circos.lines，circos.point函数
# range(df$Age, na.rm = TRUE)
temp_value <- df$Age

circos.track(
  factors = df$factors,
  x = df$x,
  y = temp_value,
  ylim = c(20, 80),
  bg.border = "black",
  track.height = 0.2,
               
  #前面内容都是对轨道的
               
  panel.fun = function(x, y) {
    
                 name = get.cell.meta.data("sector.index")
                 i = get.cell.meta.data("sector.numeric.index")
                 xlim = get.cell.meta.data("xlim")
                 ylim = get.cell.meta.data("ylim")
                 
                 circos.yaxis(
                   side = "left",
                   at = c(20,40,60,80),
                   sector.index = get.all.sector.index()[1],
                   labels.cex = 0.4,
                   labels.niceFacing = FALSE)
                 
                 circos.lines(
                   x = mean(xlim, na.rm = TRUE),
                   y =  temp_value[i],
                   pch = 16,
                   cex = 8,
                   type = "h",
                   col = ggsci::pal_aaas()(n = 10)[4],
                   lwd = 2)
                 
                 circos.points(#绘制点
                   x = mean(xlim),
                   y =  temp_value[i],
                   pch = 16,
                   cex = 0.8,
                   col = ggsci::pal_aaas()(n = 10)[4]
                   )
                 })



###————————————————————————————————————————###
######每个国家的crc、ctr、adenoma分布数量表格######
###————————————————————————————————————————###
library(dplyr)
library(tidyr)

metadata <- read.csv("00_origin_abundance/00_Metadata_2025_final.csv")

wide_tbl <- metadata %>%
  count(country, Study.condition) %>%
  pivot_wider(names_from = Study.condition,
              values_from = n,
              values_fill = 0)   # 没有的填0

wide_tbl

write.csv(wide_tbl, file = "03_sample_condition/8country_study.condition_distribution.csv",
          row.names = FALSE)