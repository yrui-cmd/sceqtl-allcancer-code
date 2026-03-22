setwd("PATH_TO_PROJECT_ROOT")

library(data.table)
library(data.table)

# 初始化一个空列表
mkj <- list()
aa=list.files()
# 假设 aa 是一个包含文件名的向量
for (fi in aa) {  # 遍历 aa 中的每个文件
  km <- fread(fi)  # 读取文件
  km=km[km$P<1e-5,]
  
  n <- unique(km$GENE)  # 获取 'GENE' 列的唯一值
  
  # 将结果存入 mkj 列表，使用文件名作为键
  mkj[[fi]] <- data.frame(file = fi, nrow = length(n),sSNP=nrow(km))  # 记录文件名和唯一值的数量
}

# 打印结果
print(mkj)
mkj=rbindlist(mkj)
mkj1=mkj




mkj1$file=unlist(lapply(mkj1$file,function(x){
  cc=strsplit(x,split = "_")[[1]][1]
}))
library(tidyverse)
cell_gene1=mkj1 %>% 
  group_by(file) %>% 
  summarise(total_n = sum(nrow),NSNP= sum(sSNP)) %>%  
  ungroup()


####
file     total_n   NSNP
<chr>      <int>  <int>

2 bin         1008 239730
3 bmem         802 201882
4 cd4et        990 176231
5 cd4nc       3279 588277
6 cd4sox4      138 130841
7 cd8et       1903 291578
8 cd8nc       1581 277440
9 cd8s100b     622 220642
10 dc           354 173207
12 monoc        632 160360
13 mononc       525 151730
15 nk          1949 376689
16 nkr          293 112106
17 plasma       191 104143









setwd("PATH_TO_PROJECT_ROOT")
aa=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE')




library(tidyverse)
cell_gene1=aa %>% 
  group_by(cell) %>% 
  summarise(total_snp = n(),GENE=length(unique(phenotype))) %>% 
  ungroup()

cell                            total_snp  GENE
<chr>                               <int> <int>
  1 CD4 Effector memory/TEMRA            2489   989
2 CD4 Naive/Central memory T cell      8848  3272
3 CD4 SOX4 T cell                      1100   138
4 CD8 Effector memory                  4516  1900
5 CD8 Naive/Central memory T cell      3821  1576
6 CD8 S100B T cell                     2261   621
7 Classic Monocyte                     1942   630
8 Dendritic Cell                       1616   353
9 Memory B Cell                        2454   798
10 Natural Killer Cell                  5309  1945
11 Natural Killer Recruiting Cell       1066   293
12 Naïve/Immature B Cell                2881  1006
13 Non-classic Monocyte                 1861   524
14 Plasma Cell                           919   191





C1=SNP
T=gene
befor=1
afr=ter-2
















library(circlize)
setwd("PATH_TO_PROJECT_ROOT")
# 读取数据
data  = readxl::read_xlsx("data.xlsx")

# 保存原始数据
data$original_value <- data$value

# 对数据进行 log 变换
data$value <- log(data$value)


data$category <- factor(data$category, levels = c("bin", "bmem",  "cd4et","cd4nc"  ,"cd4sox4"  ,"cd8et" ,  "cd8nc"   ,
                                                    "cd8s100b" , "dc"    ,  
                                                 "monoc",   "mononc"  , "nk"       
                                            ,   "nkr"  ,  "plasma"  , "plasma1",  "nkr1"  
                                            , "nk1"   ,
                                             "mononc1"   ,  "monoc1"  ,"dc1" ,"cd8s100b1", 
                                            "cd8nc1" ,"cd8et1" ,"cd4sox41",
                                            "cd4nc1"  ,"cd4et1" , "bmem1"      , 
                                            "bin1"
                                           ))





# 定义颜色
colors <- c("T1" ="#ADD8E6" , "C1" ="#DDA0DD", "T2" ="#1F77B4" ,	
            'C2'=  'purple')
category_colors <- c("Forks" = "#fdf2c5", 
                     "Crossings" = "#ffeff9", 
                     "Length" = "#fab8cb", 
                     "SurfArea" = "#e6387e", 
                     "AvgDiam" = "#5aa82d", 
                     "RootVolume" = "#a1ca9e", 
                     "Tips" = "#e1eada")

# 设置全局字体家族为 Times New Roman
par(family = "Times")

# 初始化circlize
pdf("plot_circos.pdf", width = 10, height = 10, family = "Times")
circos.clear()
circos.par(start.degree = 75, 
           gap.degree = c(5,5,5,5,5,5,5,5,5,5,5,5,5,30,5,5,5,5,5,5,5,5,5,5,5,5,5,30), 
           track.margin = c(0, 0.12), 
           cell.padding = c(0, 0, 0, 0)
)
circos.initialize(factors = data$category, xlim = c(0, 1))
overall_max_value <- max(data$value)  # 整个数据集的最大值

# 根据之前的逻辑调整 max_value
if (overall_max_value < 10) {
  max_value <- ceiling(overall_max_value * 1.2)   # 调整最大值
} else if (overall_max_value >= 10 & overall_max_value < 100) {
  max_value <- ceiling(overall_max_value * 1.2 / 10) * 10   # 调整为 10 的整倍数
} else if (overall_max_value >= 100 & overall_max_value < 1000) {
  max_value <- ceiling(overall_max_value * 1.1 / 40) * 40  # 调整为 40 的整倍数
} else if (overall_max_value >= 1000) {
  max_value <- ceiling(overall_max_value * 1.1 / 400) * 400  # 调整为 400 的整倍数
}

# 绘制扇形条形图，填充背景色和设置透明度
circos.trackPlotRegion(
  factors = data$category, 
  ylim = c(0, 1), 
  track.height = 0.47, 
  bg.border = NA,  # Remove sector borders
  panel.fun = function(x, y) {
    sector_data <- data[data$category == CELL_META$sector.index, ]
    
    # 添加 y 轴刻度线和标签
    at <- seq(0, max_value, by = max_value / 4)
    at <- at[-c(1, length(at))]  # 移除第一个和最后一个刻度线和标签
    
    
    bar_width <- 0.5 # 条形图宽度
    gap_width <- 0.05  # 条形图之间的间隔宽度
    for (i in 1:nrow(sector_data)) {
      xleft <- (i - 0.7) * (bar_width + gap_width)
      xright <- xleft + bar_width
      circos.rect(
        xleft = xleft, 
        ybottom = 0, 
        xright = xright, 
        ytop = sector_data$value[i] / max_value,
        col = colors[sector_data$group[i]], 
        border = "black",
        lwd = 1.5
      )
      ytop = sector_data$value[i] / max_value
      # Add text label above each bar
      circos.text(
        x = (xleft + xright) / 2,  # Center of the bar
        y = ytop - ytop/2,  # Slightly above the bar
        labels = sprintf("%.0f", sector_data$original_value [i]),  # Integer format
        facing = "clockwise",  # Consistent with y-axis labels
        niceFacing = TRUE,
        adj = c(0.5, 0),  # Center alignment
        cex = 1,  # Text size (adjust as needed)
        col = "black"
      )
    }
    
  }
  
)



# 添加新轨道用于显示每个条形图的名称
circos.trackPlotRegion(
  factors = data$category, 
  ylim = c(0, 1), 
  track.height = 0.05,  # 新轨道较薄，仅用于标签
  track.margin = c(0, 0),  # 减少轨道间距，使标签靠近条形图
  bg.border = NA,
  panel.fun = function(x, y) {
    # 获取当前扇区的 category 名称
    category_name <- CELL_META$sector.index
    # 计算扇区的中心 x 坐标
    x_center <- 1
    # 在新轨道中部显示 category 名称
    circos.text(
      x = x_center,
      y = -0.5,  # 在新轨道的中部放置标签
      labels = category_name,  # 使用 category 名称
      facing = "clockwise",  # 文字方向与现有 y 轴标签一致
      niceFacing = TRUE,
      adj = c(0.5, 0),  # 居中对齐
      cex = 0.8,  # 文字大小，可根据需要调整
      col = "black"
    )
  }
)


# 计算 y 轴刻度
at <- seq(0, max_value, by = max_value / 4)
at <- at[-c(1,5)]  # 移除前两个刻度 (0 和 1000)，保留 2000, 3000, 4000
print(at)  # Debug: Check the values of at

# 绘制全局 y 轴虚线（圆环），包括间隔区域，并添加标签
for (a in at) {
  # 计算当前刻度对应的半径
  y_value <- (a-7) / max_value  # 归一化到 [0, 1] 范围
  # 转换为轨道高度对应的半径
  track_height <- 0.47  # 与 circos.trackPlotRegion 的 track.height 一致
  radius <- 1 - track_height + (y_value * track_height)  # 从内到外映射
  # 使用 draw.sector 绘制完整的圆环
  draw.sector(
    start.degree = 0, 
    end.degree = 360, 
    rou1 = radius, 
    rou2 = radius, 
    border = "#4040401A",  # Darker grey with ~10% opacity
    lty = 5,  # 虚线
    lwd = 1
  )
  # 添加数值标签在90度位置
  circos.text(
    x = 0, 
    y = (a / max_value),  # Slightly offset outward to stay in bounds
    labels = sprintf("%.0f", a),  # Format as integer (2000, 3000, 4000)
    sector.index = data$category[1], 
    track.index = 1, 
    facing = "clockwise", 
    niceFacing = TRUE, 
    adj = c(0.5, 0), 
    cex = 0.8, 
    col = "black", 
    font = 1 
  )
}
# 添加图例并加入说明
# 添加更简洁的图例
legend("topright", 
       legend = c("eGenes (before)", 
                  "cis-eQTLs (before)", 
                  "eGenes (after)", 
                  "cis-eQTLs (after)", 
                  "ln(count)"), 
       fill = colors, 
       lty = c(rep(NA, 4), 2),  # 前四个条目使用填充颜色，第五个使用虚线
       bty = "n", 
       cex = 1)
dev.off()

dev.off()

