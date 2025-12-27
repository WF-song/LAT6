rm(list=ls())
# 调用R包
library(tidyverse)
library(microeco)
library(magrittr)
# install.packages("ape")  # 如果你还没有安装ape包
library(ape)

# 设置工作路径
setwd("F:/qiime2/capsicum/analysis/53476/betadiversity/")
OTU <- read.table("asvtab.txt", sep = "\t",  row.names = 1,stringsAsFactors =FALSE, check.names =FALSE,header=1)
metadata <- read.delim(file = "metadata.txt", row.names = 1, sep = '\t', stringsAsFactors = FALSE)
tax <- read.table("asv_tax.txt", sep = "\t",  row.names = 1,stringsAsFactors =FALSE, check.names =FALSE,header=1)


# 设置随机变量
set.seed(20250708)

# 设置ggplot主题
library(ggplot2)
theme_set(theme_bw())

# 确保OTU表是data.frame
class(OTU)

# 查看OTU表
OTU[1:5, 1:5]
class(tax)
tax[1:5, 1:3]

# 通常，分类表中有一些杂乱的信息，例如NA，未识别和未知需要清理。
tax %<>% tidy_taxonomy

# 然后，我们创建一个 microtable 类的对象。 
dataset <- microtable$new(otu_table = OTU)
class(dataset)

# 添加 metadata
dataset <- microtable$new(otu_table = OTU, sample_table = metadata)
dataset
# 添加 tax
dataset <- microtable$new(sample_table = metadata, otu_table = OTU, tax_table = tax)
dataset
# 添加进化树（可选）
# dataset <- microtable$new(sample_table = metadata, otu_table = OTU, tax_table = tax, phylo_tree = tree)
# dataset

# 然后，我们删除未在界水平“k__Archaea”或“k__Bacteria”中分配的 OTU。
dataset$tax_table %<>% base::subset(domain == "d__Archaea" | domain == "d__Bacteria")

# 另一种方式
dataset$tax_table %<>% .[grepl("Bacteria|Archaea", .$domain), ]
dataset

# 我们还删除了具有分类分配“线粒体”或“叶绿体”的 OTU。
dataset$filter_pollution(taxa = c("mitochondria", "chloroplast"))
dataset

# 为了使 OTU 和示例信息在数据集对象中的所有文件中保持一致，我们使用 function 来修剪数据集。
dataset$tidy_dataset()
print(dataset)

# PCoA + 箱线图
# 继续使用aplot和microeco包来展示如何在PCoA图上添加坐标得分的箱线图
library(microeco)  # 加载microeco包
library(magrittr)  # 加载magrittr包
library(ggplot2)  # 加载ggplot2包
library(aplot)  # 加载aplot包
theme_set(theme_bw())  # 设置主题为黑白

# 计算PCoA
# 计算 β 多样性（Bray-Curtis 距离）
dataset$cal_betadiv(
  method = "bray",  # 指定计算方法
  unifrac = FALSE   # 关闭 Unifrac 计算（若需UniFrac需设为TRUE）
)
# 验证 β 多样性是否计算成功
beta_list <- dataset$beta_diversity
print(names(beta_list))  # 应输出 "bray"
# 初始化 trans_beta 对象
t1 <- trans_beta$new(
  dataset = dataset,
  group = "group",    # 分组列名需与 sample_table 中的列名一致
  measure = "bray"    # 必须与 cal_betadiv 中的 method 对应
)
# 执行组间距离分析
# t1$cal_group_distance()
t1$cal_ordination(method = "PCoA")
# 提取坐标轴得分
tmp <- t1$res_ordination$scores

# 使用trans_env类进行差异性检验
t2 <- trans_env$new(dataset = dataset, add_data = tmp[, 1:2])
# 使用ANOVA方法进行差异性检验
t2$cal_diff(group = "group", method = "anova")

# 使用t1和t2对象中的绘图函数进行可视化
p1 <- t1$plot_ordination(
  plot_color = "group", 
  # plot_shape = "group", 
  plot_type = c("point", "ellipse"))
p1
# p2是p1中组的顺序相同；使用legend.position = "none"去除多余的图例
p2 <- t2$plot_diff(measure = "PCo1", add_sig = T) + theme_bw() + coord_flip() + 
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
# p3与p1的组顺序相同
p3 <- t2$plot_diff(measure = "PCo2", add_sig = T) + theme_bw() + 
  theme(legend.position = "none", axis.title.y = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())

# 将p2的高度和p3的宽度设置为主图的0.2倍
g <- p1 %>% insert_top(p2, height = 0.2) %>% insert_right(p3, width = 0.2)
g  # 显示组合图

ggsave("pcoa_box.pdf", g,width = 5, height = 4,units = "in")

