
all_data = read.table("SEM_in1.txt", header = TRUE, sep = "\t", row.names = 1)
library(corrplot)
library(paletteer)

M <- cor (t(all_data), method = "spearman")

my_color = rev(paletteer_d("RColorBrewer::RdYlBu"))
my_color = colorRampPalette(my_color)(10)
testRes = cor.mtest(t(all_data), conf.level = 0.95)
corrplot(M, order = 'original',
         method = "circle",
         tl.pos = 'It',
         p.mat = testRes$p, 
         insig = "label_sig",
         sig.level = c(0.001, 0.01, 0.05),
         pch.cex = 1.5,
         tl.col="black",
         col = my_color,
         diag = FALSE)

write.csv(M, file = "correlation-matrix.csv")
write.csv(testRes[["p"]], file = "111-P.csv")
