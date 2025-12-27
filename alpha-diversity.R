# 安装包
# install.packages("ggplot2")
# install.packages("ggpubr")
# install.packages("ggsignif")
# install.packages("vegan")
# install.packages("ggprism")
# install.packages("picante")
# install.packages("dplyr")
# install.packages("RColorBrewer")
# 加载包
library(ggplot2)
library(ggpubr)
library(ggsignif)
library(ggprism)
library(vegan)
library(picante)
library(dplyr)
library(RColorBrewer)
# 导入数据，所需是数据行名为样本名、列名为OTUxxx的数据表
df <- read.table("ASVtab.txt",header = T, row.names = 1, check.names = F)
#使用vegan包计算多样性指数
Shannon <- diversity(df, index = "shannon", MARGIN = 2, base = exp(1))
Simpson <- diversity(df, index = "simpson", MARGIN = 2, base =  exp(1))
Richness <- specnumber(df, MARGIN = 2)#spe.rich =sobs
# 将以上多样性指数统计成表格
index <- as.data.frame(cbind(Shannon, Simpson, Richness))
tdf <- t(df)#转置表格
tdf<-ceiling(as.data.frame(t(df)))
# 计算obs，chao，ace指数
obs_chao_ace <- t(estimateR(tdf))
obs_chao_ace <- obs_chao_ace[rownames(index),]#统一行名
#将obs，chao，ace指数与前面指数计算结果进行合并
index$Chao <- obs_chao_ace[,2]
index$Ace <- obs_chao_ace[,4]
index$obs <- obs_chao_ace[,1]
#计算Pielou及覆盖度
index$Pielou <- Shannon / log(Richness, 2)
index$Goods_coverage <- 1 - colSums(df ==1) / colSums(df)
#导出表格
write.table(cbind(sample=c(rownames(index)),index),'alpha-diversity.txt', row.names = F, sep = '\t', quote = F)



# 箱线图绘制
# install.packages("ggplot2")
# install.packages("ggpubr")
library(ggplot2)
library(ggpubr)

data=read.table("alpha-diversity.txt", header=T, row.names=1, quote="",sep="\t", check.names=F)
data$group = factor(data$group,levels = c("CK","NaCl","T6"))

P1=ggplot(data, aes(x=group, y=Simpson),fill=group)
P1
P1=ggplot(data, aes(x=group, y=Shannon),fill=group)
P1
P1=ggplot(data, aes(x=group, y=Richness),fill=group)
P1
P1=ggplot(data, aes(x=group, y=Chao),fill=group)
P1
P1=ggplot(data, aes(x=group, y=Ace),fill=group)
P1 
P1=ggplot(data, aes(x=group, y=Pielou),fill=group)
P1 
P1=ggplot(data, aes(x=group, y=Goods_coverage),fill=group)
P1 

P2=P1+geom_boxplot(aes(fill=factor(group))) 
# P2
P3=P2+theme(panel.background=element_rect(fill=NA)) #背景为白色
# P3
P4=P3+theme(legend.position="none") #删除图例 
# P4
P5=P4+theme(panel.grid.major = element_line(colour = "grey95", linewidth = 0.25))#在背景上加主刻度线
# P5
P6=P5+theme(axis.title.x=element_blank()) #去掉X轴标题
P6
# P7=P6+theme(axis.text=element_text(size=rel(2.0))) +    #刻度线字号
#   theme(axis.title.y=element_text(size=rel(2.2)))    #Y轴字号
# P7
# P8=P7+scale_fill_manual(values=c("#CC0033","#009966","#FF9900","#FF99CC","#006699","#87CEEB"))
# P8

# 中间结束命令
# dev.off()结束



