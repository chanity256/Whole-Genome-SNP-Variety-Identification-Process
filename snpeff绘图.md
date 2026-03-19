# /Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot/

## barplot_effect_impact.R

> [!NOTE]
> **使用软件**: R + ggplot2 + gridExtra + grid
> **主要功能**: 创建双层条形图展示 SNP 影响类型分布，主图显示所有数据类型，子图突出显示较小的三种影响类型（HIGH、LOW、MODERATE）
> **输入文件**:
> - `Number_of_effects_by_impact.txt` - SNP 影响类型统计数据（包含 Type、Count、Percent 列）
> **输出文件**:
> - `impact_effects_two_level_plot.pdf` - 双层条形图 PDF 文件

```r
library(ggplot2)
library(gridExtra)
library(grid)

setwd("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot")

# 读取数据
impact_data <- read.table("Number_of_effects_by_impact.txt",
                          header = TRUE,
                          sep = "\t",
                          check.names = FALSE,
                          stringsAsFactors = FALSE)

# 删除空列
impact_data <- impact_data[, colnames(impact_data) != " " & colnames(impact_data) != "" & !is.na(colnames(impact_data))]

# 重命名列以确保使用简单的列名
names(impact_data) <- c("Type", "Count", "Percent")

# 将Count列中的逗号分隔数字转换为数值型
impact_data$Count <- as.numeric(gsub(",", "", impact_data$Count))

# 将Percent列转换为数值型，去掉百分号
impact_data$Percent <- as.numeric(gsub("%", "", impact_data$Percent))

# 创建主图 - 展示所有数据，无背景
main_plot <- ggplot(impact_data, aes(x = Type, y = Count, fill = Type)) +
    geom_bar(stat = "identity",width = 0.6) +
    geom_text(aes(label = format(Count, big.mark = ",")),
              vjust = -0.5, size = 3.5) +
    labs(title = "Number of Effects by Impact",
         subtitle = "Total impact sites:2,584,077",
         x = "Impact Type",
         y = "Count") +
    #theme_minimal() +
    scale_y_continuous(expand=c(0,0),limits = c(0, max(impact_data$Count) * 1.05))+
    theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
        plot.subtitle = element_text(hjust = 0.5, size = 16),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(size = 10),
        axis.line = element_line(color = "black"),
        panel.background = element_blank(),
        panel.grid = element_blank()
    )+
    scale_fill_manual(values = c("HIGH" = "#d50015", "LOW" = "#48a234",
                                 "MODERATE" = "#2e6bab",MODIFIER="#813894"))

# 创建子图 - 只展示较小的三种类型
small_data <- impact_data[impact_data$Type != "MODIFIER", ]
small_plot <- ggplot(small_data, aes(x = Type, y = Count, fill = Type)) +
    geom_bar(stat = "identity",width = 0.6) +
    geom_text(aes(label = format(Count, big.mark = ",")),
              vjust = -0.5, size = 3) +
    labs(title = "Detail of Smaller Impact Types",
         x = "Impact Type",
         y = "Count") +
    #theme_minimal() +
    scale_y_continuous(expand=c(0,0))+
    theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        axis.title = element_text(face = "bold", size = 10),
        axis.text = element_text(size = 9),
        axis.line = element_line(color = "black")
    )+
    scale_fill_manual(values = c("HIGH" = "#d50015", "LOW" = "#48a234",
                                 "MODERATE" = "#2e6bab"))

# 保存为PDF格式
pdf("impact_effects_two_level_plot.pdf", width = 10, height = 7.5)
grid.newpage()

# 定义主图和子图的位置
main_vp <- viewport(width = 1, height = 1, x = 0.5, y = 0.5)
small_vp <- viewport(width = 0.5, height = 0.5, x = 0.4, y = 0.6)

# 绘制主图和子图
print(main_plot, vp = main_vp)
print(small_plot, vp = small_vp)

# 添加边框到子图
grid.rect(x = 0.4, y = 0.6, width = 0.5, height = 0.5,
          gp = gpar(lwd = 1.5, col = "gray50", fill = NA))

# 关闭设备
dev.off()

```

## barplot_snp_annotations.R

> [!NOTE]
> **使用软件**: R + ggplot2 + dplyr + readr + scales
> **主要功能**: 绘制对数刻度水平条形图展示 SNP 变异注释类型分布，按计数降序排列
> **输入文件**:
> - `Number_of_annotaitons.txt` - SNP 注释类型统计数据（包含 Type、Count、Percent 列）
> **输出文件**:
> - `variant_types_logscale.pdf` - 对数刻度水平条形图 PDF 文件

```r
# 加载必要的包
library(ggplot2)
library(dplyr)
library(readr)
library(scales)

setwd("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot")

# 读取数据
data <- read_delim("Number_of_annotaitons.txt", delim="\t")

# 删除空列
data <- data[, colnames(data) != " " & colnames(data) != ""]

# 处理百分比数据 - 用于排序
data$Percent <- as.numeric(sub("%", "", data$Percent))

# 处理Count列中的逗号
data$Count <- as.numeric(gsub(",", "", data$Count))

# 计算总注释数
total_annotations <- sum(data$Count)

# 按Count降序排列数据
data <- data %>%
    arrange(desc(Count))

# 转换为因子以保持排序
data$`Type (alphabetical order)` <- factor(data$`Type (alphabetical order)`,
                                           levels = data$`Type (alphabetical order)`)

# 创建标签 - 使用Count值和百分比，百分比保留4位小数
data$label <- paste0(format(data$Count, big.mark=","), " (", sprintf("%.4f", data$Percent), "%)")

# 绘制对数刻度水平条形图
p <- ggplot(data, aes(x = Count, y = `Type (alphabetical order)`)) +
    geom_bar(stat = "identity", fill = "#3861a7", width = 0.6) +
    geom_text(aes(label = label),
              hjust = -0.1,  # 调整水平位置，放在柱子右侧
              size = 3.5,    # 调整文字大小
              color = "black") +
    scale_x_log10(
        labels = function(x) format(x, scientific = FALSE, big.mark = ","),  # 整数格式，带千位分隔符
        breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000),  # 明确指定整数刻度
        limits = c(NA, max(data$Count) * 103)  # 扩展上限以留出更多标签空间
    ) +
    labs(
        title = "Distribution of Variant Types (Log Scale)",
        subtitle = paste0("Total Annotation sites: ", format(total_annotations, big.mark=",")),
        x = "Count (log scale)",
        y = "Variant Type"
    ) +
    theme(
        plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 16),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        panel.grid.minor = element_blank(),  # 移除次要网格线
        panel.grid.major.y = element_blank(),  # 移除y轴主要网格线
        plot.margin = margin(r = 200, l = 20, b = 20, t = 20),  # 增加右侧边距
        axis.line.x = element_line(colour = "black"),  # 添加x轴线
        axis.line.y = element_line(colour = "black"),  # 添加y轴线
        panel.background = element_rect(fill = "white"),  # 设置白色背景
        panel.border = element_blank()  # 移除面板边框
    ) +
    coord_cartesian(clip = "off")  # 防止文本被裁剪

# 保存图片，增加宽度以适应标签
ggsave("variant_types_logscale.pdf", p, width = 12, height = 8, dpi = 300)
```

## barplot_snp_region.R

> [!NOTE]
> **使用软件**: R + ggplot2 + dplyr + readr + scales
> **主要功能**: 绘制对数刻度水平条形图展示 SNP 在基因组不同区域的分布情况，按计数降序排列
> **输入文件**:
> - `Number_of_region_counts.txt` - 基因组区域统计数据（包含 Type、Count、Percent 列）
> **输出文件**:
> - `genomic_regions_logscale.pdf` - 基因组区域分布对数刻度条形图 PDF 文件

```r
# 加载必要的包
library(ggplot2)
library(dplyr)
library(readr)
library(scales)

setwd("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot")


# 读取数据
data <- read_delim("Number_of_region_counts.txt", delim="\t")

# 删除空列
data <- data[, colnames(data) != " " & colnames(data) != ""]

# 处理百分比数据
data$Percent <- as.numeric(sub("%", "", data$Percent))

# 处理Count列中的逗号
data$Count <- as.numeric(gsub(",", "", data$Count))

# 按Count降序排列数据
data <- data %>%
    arrange(desc(Count))

# 转换为因子以保持排序
data$`Type (alphabetical order)` <- factor(data$`Type (alphabetical order)`,
                                           levels = data$`Type (alphabetical order)`)

# 创建标签 - 使用Count值和百分比，百分比保留4位小数
data$label <- paste0(format(data$Count, big.mark=","), " (", sprintf("%.4f", data$Percent), "%)")

# 绘制对数刻度水平条形图
p <- ggplot(data, aes(x = Count, y = `Type (alphabetical order)`)) +
    geom_bar(stat = "identity", fill = "#c60015", width = 0.6) +  # 减小柱状图宽度
    # 添加计数标签
    geom_text(aes(label = label),
              hjust = -0.2,  # 调整水平位置，放在柱子右侧
              size = 3.5,    # 调整文字大小
              color = "black") +
    scale_x_log10(
        breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000,5000000),  # 明确指定整数刻度
        labels = function(x) format(x, scientific = FALSE, big.mark = ","),  # 整数格式，带千位分隔符
        limits = c(NA, max(data$Count) * 103)  # 扩展上限以留出更多标签空间
    ) +
    labs(
        title = "Distribution of Genomic Regions (Log Scale)",
        subtitle = "Total Region sites: 2,584,077",
        x = "Percent (log scale)",
        y = "Region Type"
    ) +
    theme(
        plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 16),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        axis.line.x = element_line(colour = "black"),  # 添加x轴线
        axis.line.y = element_line(colour = "black"),  # 添加y轴线
        panel.background = element_rect(fill = "white"),  # 设置白色背景
        panel.border = element_blank(),  # 移除面板边框
        plot.margin = margin(r = 200, l = 20, b = 20, t = 20)  # 增加右侧边距
    ) +
    coord_cartesian(clip = "off")  # 防止文本被裁剪

# 保存图片
ggsave("genomic_regions_logscale.pdf", p, width = 14, height = 6, dpi = 300)
```

## pie_ann.R

> [!NOTE]
> **使用软件**: R + ggplot2 + dplyr + ggrepel + scales
> **主要功能**: 绘制饼图展示 SNP 影响类型分布，使用 ggrepel 包为小占比类型添加外部标签（HIGH、LOW、MODERATE 使用不同曲率的连接线）
> **输入文件**:
> - `Number_of_effects_by_impact.txt` - SNP 影响类型统计数据（包含 Type、Count、Percent 列）
> **输出文件**:
> - `effects_by_impact.pdf` - 带外部标签的饼图 PDF 文件

```r
library(ggplot2)
library(dplyr)
library(ggrepel)
library(scales)

##########################################################
# 绘制Number_of_effects_by_impact饼图，并标注占比比较小的三个type
##########################################################

# 读取数据
data <- read.table("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot/Number_of_effects_by_impact.txt",
                   header = TRUE, sep = "\t", check.names = FALSE)

# 删除空列
data <- data[, colnames(data) != " " & colnames(data) != "" & !is.na(colnames(data))]

# 处理数据，将逗号去掉并转换为数值
data$Count <- as.numeric(gsub(",", "", data$Count))
data$Percent <- as.numeric(gsub("%", "", data$Percent))

# 添加开始角度和结束角度用于标签定位
data <- data %>%
    arrange(desc(`Type (alphabetical order)`)) %>%
    mutate(
        prop = Count / sum(Count),
        ypos = cumsum(prop) - 0.5 * prop,
        fraction = Count / sum(Count),
        ymax = cumsum(fraction),
        ymin = c(0, head(ymax, n = -1)),
        labelPosition = (ymax + ymin) / 2,
        angle = 90 - 360 * labelPosition,
        hjust = ifelse(angle < -90, 1, 0),
        vjust = ifelse(angle < -90, 0, 1),
        label_text = paste0(`Type (alphabetical order)`, "\n",
                            format(Count, big.mark=","), "\n",
                            sprintf("%.3f%%", Percent))
    )

# 标记哪些需要使用ggrepel标签
data$use_repel <- data$`Type (alphabetical order)` != "MODIFIER"

# 创建基础饼图
p <- ggplot(data) +
    aes(x = 0, y = fraction, fill = `Type (alphabetical order)`) +
    geom_bar(stat = "identity", width = 2) +
    coord_polar(theta = "y", start = 0) +
    scale_fill_manual(values = c("HIGH" = "#5db793", "MODERATE" = "#f5774d",
                                 "LOW" = "#7b8ec1", "MODIFIER" = "#db72b8")) +
    theme_void() +
    labs(title = "SNP Effects by Impact",
         subtitle = paste0("Total effects: ", format(sum(data$Count), big.mark=",")),
         fill="Effect Impact") +
    theme(
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, size = 20),
        plot.subtitle = element_text(hjust = 0.5, size = 16),
        legend.text = element_text(size = 14),                      # 图例内容字体大小
        legend.title = element_text(size = 14)              # 图例标题字体大小
    )

# MODIFIER的标签直接放在饼图中
p <- p + geom_text(
    data = data %>% filter(`Type (alphabetical order)` == "MODIFIER"),
    aes(x = 0, y = labelPosition, label = label_text),
    color = "black"
)



##########################################################
# 2. 为三个占比较小的添加标签
##########################################################

# 为HIGH类型设置直线
p <- p + geom_label_repel(
    data = data %>% filter(`Type (alphabetical order)` == "HIGH"),
    aes(x = 1.05, y = labelPosition, label = label_text),
    size = 2,
    segment.curvature = 0,      # 0表示直线
    nudge_x = 0.6,
    show.legend = FALSE
)

# 为LOW类型设置顺时针曲线
p <- p + geom_label_repel(
    data = data %>% filter(`Type (alphabetical order)` == "LOW"),
    aes(x = 1.05, y = labelPosition, label = label_text),
    size = 2,
    segment.curvature = -0.2,   # 负值为顺时针曲线
    segment.ncp = 3,
    nudge_x = 0.4,
    show.legend = FALSE
)

# 为MODERATE类型设置逆时针曲线
p <- p + geom_label_repel(
    data = data %>% filter(`Type (alphabetical order)` == "MODERATE"),
    aes(x = 1.05, y = labelPosition, label = label_text),
    size = 2,
    segment.curvature = 0,    # 正值为逆时针曲线
    segment.ncp = 3,
    nudge_x = 0.2,
    show.legend = FALSE
)



# 保存为PDF
ggsave("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot/effects_by_impact.pdf",
       p, width = 16, height = 12,units = "in", dpi = 300)




```

## pie_function.R

> [!NOTE]
> **使用软件**: R + ggplot2 + dplyr + readr + ggrepel + scales
> **主要功能**: 绘制两个饼图：(1) 功能类别分布饼图，(2) SNP 影响类型饼图（使用 ggrepel 添加外部标签）
> **输入文件**:
> - `Number_of_effects_by_functional_class.txt` - 功能类别统计数据
> - `Number_of_effects_by_impact.txt` - SNP 影响类型统计数据（包含 Type、Count、Percent 列）
> **输出文件**:
> - `effects.function.pdf` - 功能类别分布饼图 PDF 文件
> - `SNP_effects_by_impact_ggplot.svg` - SNP 影响类型饼图 SVG 文件

```r
# 加载必要的包
library(ggplot2)
library(dplyr)
library(readr)

# 设置工作路径
setwd("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot")


##########################################################
# 1.
##########################################################

# 读取数据文件
data <- read_delim("Number_of_effects_by_functional_class.txt",
                   delim = "\t")  # 跳过第一行注释

# 清理百分比数据
data$Percent <- as.numeric(gsub("%|,", "", data$Percent))

# 创建饼图
p1 <- ggplot(data, aes(x = "", y = Percent, fill = `Type (alphabetical order)`)) +
    geom_bar(stat = "identity", width = 1) +
    coord_polar("y", start = 0) +
    theme_minimal() +
    labs(title = "Distribution of Functional Classes",
         fill = "Functional Class") +
    theme(axis.title = element_blank(),
          axis.text = element_blank(),
          panel.grid = element_blank()) +
    geom_text(aes(label = paste0(`Type (alphabetical order)`, "\n", Percent, "%")), size=5,
              position = position_stack(vjust = 0.5)) +
    scale_fill_brewer(palette = "Set2")

# 保存合并后的高质量图形，增加宽度
ggsave("effects.function.pdf", p1,
       width = 16, height = 12, units = "in", dpi = 300)


##########################################################
# 2.
##########################################################

# 加载所需的库
library(ggplot2)
library(dplyr)
library(ggrepel)
library(scales)

# 读取数据
data <- read.table("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot/Number_of_effects_by_impact.txt",
                   header = TRUE, sep = "\t", check.names = FALSE)

# 删除空列
data <- data[, colnames(data) != " " & colnames(data) != "" & !is.na(colnames(data))]

# 处理数据，将逗号去掉并转换为数值
data$Count <- as.numeric(gsub(",", "", data$Count))
data$Percent <- as.numeric(gsub("%", "", data$Percent))

# 添加开始角度和结束角度用于标签定位
data <- data %>%
    arrange(desc(`Type (alphabetical order)`)) %>%
    mutate(
        prop = Count / sum(Count),
        ypos = cumsum(prop) - 0.5 * prop,
        fraction = Count / sum(Count),
        ymax = cumsum(fraction),
        ymin = c(0, head(ymax, n = -1)),
        labelPosition = (ymax + ymin) / 2,
        angle = 90 - 360 * labelPosition,
        hjust = ifelse(angle < -90, 1, 0),
        vjust = ifelse(angle < -90, 0, 1),
        label_text = paste0(`Type (alphabetical order)`, "\n",
                            format(Count, big.mark=","), "\n",
                            sprintf("%.3f%%", Percent))
    )

# 标记哪些需要使用ggrepel标签
data$use_repel <- data$`Type (alphabetical order)` != "MODIFIER"

# 创建基础饼图
p <- ggplot(data) +
    aes(x = 0, y = fraction, fill = `Type (alphabetical order)`) +
    geom_bar(stat = "identity", width = 1) +
    coord_polar(theta = "y", start = 0) +
    scale_fill_manual(values = c("HIGH" = "#5db793", "MODERATE" = "#f5774d",
                                 "LOW" = "#7b8ec1", "MODIFIER" = "#db72b8")) +
    theme_void() +
    labs(title = "SNP Effects by Impact",
         subtitle = paste0("Total effects: ", format(sum(data$Count), big.mark=","))) +
    theme(
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12),
        legend.title = element_blank()
    )

# MODIFIER的标签直接放在饼图中
p <- p + geom_text(
    data = data %>% filter(`Type (alphabetical order)` == "MODIFIER"),
    aes(x = 0, y = labelPosition, label = label_text),
    color = "black"
)

# 非MODIFIER类型使用ggrepel添加标签
p <- p + geom_label_repel(
    data = data %>% filter(`Type (alphabetical order)` != "MODIFIER"),
    aes(x = 1.05, y = labelPosition, label = label_text),
    size = 2,
    nudge_x = 0.35,
    segment.size = 0.5,
    segment.color = "black",
    direction = "y",
    force = 10,
    show.legend = FALSE
)

# 保存为PDF
ggsave("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot/SNP_effects_by_impact_ggplot.svg",
       p, width = 16, height = 12,units = "in", dpi = 300)




```

## piePlot.R

> [!NOTE]
> **使用软件**: R + ggplot2 + dplyr + readr
> **主要功能**: 绘制功能类别饼图，为小占比类型（NONSENSE）添加外部标签和连接线，其他类型标签置于饼图内部
> **输入文件**:
> - `Number_of_effects_by_functional_class.txt` - 功能类别统计数据（包含 Type、Count、Percent 列）
> **输出文件**:
> - `effects.function.pdf` - 带外部标签的功能类别饼图 PDF 文件

```r
# 加载必要的包
library(ggplot2)
library(dplyr)
library(readr)

# 设置工作路径
setwd("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot")

##########################################################
# 1. effects_by_functional_clas饼图绘制
##########################################################

# 读取数据文件
data <- read_delim("Number_of_effects_by_functional_class.txt",
                   delim = "\t")  # 跳过第一行注释

# 清理百分比数据
data$Percent <- as.numeric(gsub("%|,", "", data$Percent))

# 计算位置
data <- data %>%
    arrange(desc(`Type (alphabetical order)`)) %>%
    mutate(
        fraction = Percent / 100,
        ymax = cumsum(fraction),
        ymin = lag(ymax, default = 0),
        labelPosition = (ymax + ymin) / 2,
        isNonsense = `Type (alphabetical order)` == "NONSENSE"
    )

# 创建基础饼图，但不使用coord_polar来便于添加外部标签
p1 <- ggplot(data) +
    geom_rect(aes(xmin = 0, xmax = 1, ymin = ymin, ymax = ymax, fill = `Type (alphabetical order)`)) +
    coord_polar(theta = "y") +
    xlim(c(-0.5, 1.5)) +  # 现在可以使用xlim了
    theme_minimal() +
    labs(title = "Distribution of Functional Classes",
         subtitle = paste0("Total functional sites: ", format(sum(data$Count), big.mark=",")),
         fill = "Functional Class") +
    theme(axis.title = element_blank(),
          axis.text = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5,vjust = -5, size = 25,face="bold", margin = margin(t = 40, b = 10)),  # 增加上边距
          plot.subtitle = element_text(hjust = 0.5,vjust = -5, size = 23, margin = margin(b = 20)),  # 增加下边距
          legend.text = element_text(size = 18),
          legend.title = element_text(size = 20,face="bold"),
          legend.position = "left") +  # 将图例移到左侧
    # 只为非NONSENSE添加内部标签
    geom_text(data = subset(data, !isNonsense),
              aes(x = 0.5, y = labelPosition,
                  label = paste0(`Type (alphabetical order)`, "\n",
                                 format(Count, big.mark=","), "\n",
                                 Percent, "%")),
              size = 8) +
    # 为NONSENSE添加外部标签和连接线
    geom_segment(data = subset(data, isNonsense),
                 aes(x = 0.7, y = labelPosition,
                     xend = 1.3, yend = labelPosition),
                 color = "black", size = 1) +
    geom_text(data = subset(data, isNonsense),
              aes(x = 1.4, y = labelPosition,
                  label = paste0(`Type (alphabetical order)`, "\n",
                                 format(Count, big.mark=","), "\n",
                                 Percent, "%")),
              size = 8, hjust = 0) +
    scale_fill_manual(values = c("MISSENSE" = "#5db793", "NONSENSE" = "#f5774d",
                                 "SILENT" = "#7b8ec1"))

ggsave("effects.function.pdf", p1,
       width = 16, height = 12, units = "in", dpi = 300)
```

## table_variateRate.R

> [!NOTE]
> **使用软件**: R + formattable + htmltools
> **主要功能**: 创建交互式 HTML 表格展示各染色体变异率详情，包含渐变色背景和颜色条可视化
> **输入文件**:
> - `Variants_rate_details.txt` - 染色体变异率统计数据（包含 Chromosome、Length、Variants、Variants rate 列）
> **输出文件**:
> - `variants_table.html` - 交互式格式化 HTML 表格文件（可通过浏览器打印为 PDF）

```r
library(formattable)
library(htmltools)

setwd("/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot")

# 读取数据
variants_data <- read.table("Variants_rate_details.txt",
                            header = TRUE,
                            sep = "\t",
                            check.names = FALSE,
                            stringsAsFactors = FALSE)

# 清理数据 - 移除千位分隔符
variants_data$Length <- as.numeric(gsub(",", "", variants_data$Length))
variants_data$Variants <- as.numeric(gsub(",", "", variants_data$Variants))
variants_data$`Variants rate` <- as.numeric(gsub(",", "", variants_data$`Variants rate`))

# 创建格式化表格
formatted_table <- formattable(variants_data,
                               align = c("c", "c", "c", "r"),
                               list(
                                   `Chromosome` = formatter("span", style = ~ style(color = "grey", font.weight = "bold")),
                                   `Length` = formatter("span",
                                                        style = ~ style(color = "#333333"),
                                                        function(x) format(x, big.mark = ",")),
                                   `Variants` = formatter("span",
                                                          style = function(x) {
                                                              # 获取不包括Total行的数据，用于归一化计算
                                                              non_total_rows <- variants_data$Chromosome != "Total"
                                                              x_values <- as.numeric(x)

                                                              # 初始化归一化值
                                                              normalized <- rep(0, length(x_values))

                                                              # 只为非Total行计算归一化值
                                                              if(any(non_total_rows)) {
                                                                  x_non_total <- x_values[non_total_rows]
                                                                  min_val <- min(x_non_total)
                                                                  max_val <- max(x_non_total)

                                                                  # 针对非Total行计算归一化值
                                                                  normalized[non_total_rows] <- (x_non_total - min_val) /
                                                                      (max_val - min_val)
                                                              }

                                                              # Total行使用最大值1
                                                              normalized[!non_total_rows] <- 1

                                                              # 多级渐变色定义
                                                              colors <- c("#EBF5FB", "#AED6F1", "#85C1E9", "#3498DB", "#2E86C1")
                                                              # 根据值的大小选择颜色
                                                              color_index <- ceiling(normalized * (length(colors) - 1)) + 1
                                                              color_index <- pmin(pmax(color_index, 1), length(colors))

                                                              style(
                                                                  display = "block",
                                                                  padding = "0 4px",
                                                                  "border-radius" = "4px",
                                                                  "background-color" = colors[color_index],
                                                                  # 文本颜色随背景变深而变亮
                                                                  color = ifelse(normalized > 0.7, "white", "black"),
                                                                  "font-weight" = ifelse(normalized > 0.8, "bold", "normal")
                                                              )
                                                          },
                                                          function(x) format(x, big.mark = ",")
                                   ),
                                   `Variants rate` = color_bar("#f67729")
                               ))

# 保存为HTML文件
html_file <- "/Users/tootough/Desktop/研究生-毕业课题/广州茄子番茄数据分析/2025/SM4.1/2025.11.17/09_population/5_snpeff/plot/variants_table.html"

# 修改export_formattable函数以添加加粗标题和副标题
export_formattable <- function(f, file) {
    # 获取formattable表格的HTML表示
    html_table <- format(f, digits = 0)

    # 创建一个完整的HTML文档，包含加粗标题和副标题
    html_document <- paste0(
        '<!DOCTYPE html>
    <html>
    <head>
      <meta charset="UTF-8">
      <title>Variants Rate Details</title>
      <style>
        body {
          font-family: Arial, sans-serif;
          margin: 20px;
        }
        h2 {
          text-align: center;
          margin-bottom: 5px;
          font-weight: bold;
          font-size: 22px;
        }
        .subtitle {
          text-align: center;
          font-size: 16px;
          margin-top: 0;
          margin-bottom: 20px;
          color: #555;
        }
        table {
          border-collapse: collapse;
          width: auto;
          max-width: 600px;
          margin: 0 auto;
          border: none;
        }
        /* 设置更紧凑的列宽 */
        th:nth-child(1), td:nth-child(1) { width: 90px; }  /* Chromosome */
        th:nth-child(2), td:nth-child(2) { width: 100px; }  /* Length */
        th:nth-child(3), td:nth-child(3) { width: 90px; }  /* Variants */
        th:nth-child(4), td:nth-child(4) { width: 90px; }  /* Variants rate */

        /* 所有单元格共有的基本样式 */
        th, td {
          padding: 6px 4px;
          text-align: center;
          border-left: none;
          border-right: none;
          white-space: nowrap;
          font-size: 14px;
        }
        /* 设置表头 */
        th {
          background-color: #f2f2f2;
          font-weight: bold;
        }
        /* 三线式表格样式 */
        /* 上边框加粗 */
        tr:first-child th {
          border-top: 2px solid #000000;
        }
        /* 表头和表体之间的分隔线加粗 */
        tr:first-child th {
          border-bottom: 2px solid #000000;
        }
        /* 下边框加粗 (Total行) */
        tr:last-child td {
          border-bottom: 2px solid #000000;
        }
        /* 内部行的细线 */
        tr:not(:last-child) td {
          border-bottom: 1px solid #dddddd;
        }
        /* Total行样式 */
        tr:last-child {
          font-weight: bold;
          background-color: #f8f8f8;
        }
        .table-container {
          margin-bottom: 30px;
          text-align: center;
        }
      </style>
    </head>
    <body>
      <div class="table-container">
        <h2>Variants Rate Details</h2>
        <p class="subtitle">Total SNP sites: 2,054,316</p>',
        html_table,
        '
      </div>
    </body>
    </html>'
    )

    # 写入HTML文件
    writeLines(html_document, file)

    message(paste("HTML文件已保存至:", file))
    message('请打开此HTML文件，然后通过浏览器的打印功能（通常是Cmd+P）将其保存为PDF。
    Chrome浏览器:
    选择打印 (Cmd+P)
    点击"更多设置"
    勾选"背景图形"选项
    选择"保存为PDF"否则不会打印出颜色的')
}

# 导出表格
export_formattable(formatted_table, html_file)
```
