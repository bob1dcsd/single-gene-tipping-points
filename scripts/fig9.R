
library(ggplot2)
library(ggsci)
library(ggpubr)

# 数据：指标名称换行，避免重叠
data_plot <- data.frame(
  Indicator = c("Variance", 
                "Autocorrelation", 
                "DEV"),
  Count = c(16, 15, 25)
)

# 绘图（去掉Category，直接设置fill颜色）
p <- ggplot(data_plot, aes(x = Indicator, y = Count)) +
  geom_col(fill = "#56B4E9", width = 0.7, color = "black", linewidth = 1) +
  # 柱上文字：字号加大
  geom_text(aes(label = paste0(Count, " (", round(Count/50*100, 1), "%)")),
            vjust = -0.5, size = 10, fontface = "bold") +
  labs(x = NULL, y = "Number of genes") +
  theme_classic(base_size = 20) +
  theme(
    legend.position = "none",                # 图例已彻底移除
    axis.text.x = element_text(angle = 0, hjust = 0.5, 
                               face = "bold", color = "black", size = 30),
    axis.text.y = element_text(face = "bold", color = "black", size = 30),
    axis.title.y = element_text(face = "bold", color = "black", size = 35),
    # ④ 坐标轴边框（轴线）加粗 —— 关键
    axis.line = element_line(linewidth = 2, color = "black"),
    # ⑤ 刻度线也一起加粗
    axis.ticks = element_line(linewidth = 2, color = "black"),
    # 左侧和下侧边距加大（单位：cm）
    
    plot.title = element_blank(),
    plot.subtitle = element_blank()
  ) +
  ylim(0, 38)   # 顶部留空给柱上标签

# 显示预览
print(p)