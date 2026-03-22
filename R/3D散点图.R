#加载R包
library(plot3D)
library(randomcoloR)#设置颜色

#构建数据集
data<-mtcars[,c(1,3,4,11)]

#以carb分类
data$carb<-factor(data$carb)

set.seed(123)
colormap <-distinctColorPalette(14)
dataset1K1K <- readxl:: read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
#绘图
dataset1K1K$id=paste0(dataset1K1K$phenotype,dataset1K1K$RSID)

# Define the mapping of 1:14 to the provided cell names


# Step 1: Define the cell names in the order corresponding to 1:14
cell_names <- c("Memory B Cell", 
                "CD4 Naive/Central memory T cell", 
                "CD8 Effector memory", 
                "CD8 Naive/Central memory T cell", 
                "Classic Monocyte", 
                "Natural Killer Cell", 
                "CD4 Effector memory/TEMRA", 
                "CD8 S100B T cell", 
                "Natural Killer Recruiting Cell", 
                "Naïve/Immature B Cell", 
                "Non-classic Monocyte", 
                "Plasma Cell", 
                "Dendritic Cell", 
                "CD4 SOX4 T cell")

# Step 2: Create a named vector that maps cell names to numeric values
cell_map <- setNames(1:14, cell_names)

# Step 3: Replace the cell names in the dataset with corresponding numeric values
dataset1K1K$cell_numeric <- as.numeric(cell_map[dataset1K1K$cell])
dataset1K1K=dataset1K1K[dataset1K1K$pval>0,]
dataset1K1K$log=-log10(dataset1K1K$pval)
dataset1K1K$cell=factor(dataset1K1K$cell)


# Add jitter to chr to shake the positions slightly
dataset1K1K$chr_jitter <- jitter(dataset1K1K$chr, factor = 4)  # Adjust the factor for more/less jitter
pdf('3D.SNP.pdf',10,10)
# Plot with jittered `chr` positions
with(dataset1K1K, scatter3D(x = chr_jitter, 
                            y = cell_numeric, 
                            z = log, 
                            pch = 21, 
                            cex = 0.8, 
                            col = 'black',
                            bg = colormap[dataset1K1K$cell],
                            xlab = "chr",
                            ylab = "cell_numeric",
                            zlab = "-log10(P)", 
                            ticktype = "detailed",
                            bty = "b", 
                            box = TRUE,
                            theta = 60, 
                            phi = 20, 
                            d = 3,
                            colkey = FALSE,
                            lwd = 0.00000000000001))

# Adjust font size in the legend
legend("left", 
       title = "Carb", 
       legend = levels(dataset1K1K$cell), 
       pch = 21,
       pt.cex = 2, 
       pt.bg = colormap, 
       bg = "white", 
       bty = "n", 
       cex = 0.5)  # Adjust font size with 'cex'

dev.off()




# Data preparation
info = c(33, 138)
names = c("Cell-specific", "All genes")
cols = c("#b2182b","#2166ac")

# Open a PDF device to save multiple plots
pdf("multiple_pie_charts.pdf", width = 10, height = 6)

# Set up the layout for multiple plots (e.g., 2 rows, 2 columns)
par(mfrow = c(1, 2), mar = c(3, 5, 3, 5))  # 1 row, 2 columns
#1
info = c(33, 138)
i='CD4 SOX4'
  
pie(info, col = cols, labels = NA)  # Generate the pie chart
rect(par("usr")[1] - 0.5, par("usr")[4] + 1, par("usr")[2] + 0.5, par("usr")[4] + 2, border = "black", lwd = 2)  
title(main = i)
rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4], border = "black", lwd = 2)
legend("topright", legend = names, fill = cols, border = "black", bty = "n")

#2
info = c(55, 191)
i='Plasma'

pie(info, col = cols, labels = NA)  # Generate the pie chart
rect(par("usr")[1] - 0.5, par("usr")[4] + 1, par("usr")[2] + 0.5, par("usr")[4] + 2, border = "black", lwd = 2)  
title(main = i)
rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4], border = "black", lwd = 2)
legend("topright", legend = names, fill = cols, border = "black", bty = "n")



#3
info = c(44, 1945)
i='NK R'

pie(info, col = cols, labels = NA)  # Generate the pie chart
rect(par("usr")[1] - 0.5, par("usr")[4] + 1, par("usr")[2] + 0.5, par("usr")[4] + 2, border = "black", lwd = 2)  
title(main = i)
rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4], border = "black", lwd = 2)
legend("topright", legend = names, fill = cols, border = "black", bty = "n")

#4
info = c(67, 353)
i='DC'

pie(info, col = cols, labels = NA)  # Generate the pie chart
rect(par("usr")[1] - 0.5, par("usr")[4] + 1, par("usr")[2] + 0.5, par("usr")[4] + 2, border = "black", lwd = 2)  
title(main = i)
rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4], border = "black", lwd = 2)
legend("topright", legend = names, fill = cols, border = "black", bty = "n")










# Close the PDF device to save the plots
dev.off()
