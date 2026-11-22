############################################
#c1#########################################
############################################
rm(list = ls())
setwd('E:/work/250324_sleep/10_enrichment/enrichment/kegg/')

####----load R Package----####
library(tidyverse)
library(ggrepel)
library(ggfun)
library(grid)

####----load data----####
df <- read.csv('result/GSEA_kegg_c1.csv', 
               header = T, 
               check.names = F, 
               row.names = 1)
df$padj <- df$p.adjust
df$change <- 'NS'
df[which(df$NES>1 & df$p.adjust<0.05), "change"] <- 'Up'
df[which(df$NES<(-1) & df$p.adjust<0.05), "change"] <- 'Down'
df[which(df$NES<0 & df$p.adjust>=0.05), 'change'] <- 'NS_Down'
df[which(df$NES>0 & df$p.adjust>=0.05), 'change'] <- 'NS_Up'
df$show <- 'None'
temp <- df[order(df$p.adjust, decreasing = F), ]
df[rownames(temp[which(temp$change=='Up'), ])[1:5], 'show'] <- 'Up'
df[rownames(temp[which(temp$change=='Down'), ])[1:5], 'show'] <- 'Down'

####----plot----####
p <- ggplot(data = df) + 
  geom_point(aes(x = NES, y = -log10(padj), 
                 color = NES,
                 size = -log10(padj))) + 
  # geom_point(data =  df %>%
  #              tidyr::drop_na() %>%
  #              dplyr::filter(change != "Normal") %>%
  #              dplyr::arrange(desc(-log10(padj))) %>%
  #              dplyr::slice(1:20),
  #            aes(x = NES, y = -log10(padj),
  #                # fill = NES,
  #                size = -log10(padj)),
  #            shape = 21, show.legend = F, color = 'transparent') +
  geom_text_repel(data =  df %>%
                    tidyr::drop_na() %>%
                    dplyr::filter(show == "Up"),
                  aes(x = NES, y = -log10(padj), label = ID),
                  box.padding = unit(0.9, "lines"),
                  nudge_x = 0.3,
                  nudge_y = 0.15,
                  segment.curvature = 0.3,
                  segment.ncp = 4,
                  segment.angle = 25,
                  direction = "y",
                  hjust = "left", 
                  family = 'serif', 
                  fontface = 'plain',
                  size = 5
  ) +
  geom_text_repel(data =  df %>% 
                    tidyr::drop_na() %>% 
                    dplyr::filter(show == "Down"),
                  aes(x = NES, y = -log10(padj), label = ID),
                  box.padding = unit(0.9, "lines"),
                  nudge_x = -0.3,
                  nudge_y = 0.15,
                  segment.curvature = 0.3,
                  segment.ncp = 4,
                  segment.angle = 25,
                  direction = "y", 
                  hjust = "right", 
                  family = 'serif', 
                  fontface = 'plain',
                  size = 5
  ) + 
  scale_color_gradientn(colours = c("#3288bd", "#66c2a5","#ffffbf", "#f46d43", "#9e0142"),
                        values = seq(0, 1, 0.2)) +
  scale_fill_gradientn(colours = c("#3288bd", "#66c2a5","#ffffbf", "#f46d43", "#9e0142"),
                       values = seq(0, 1, 0.2)) +
  geom_vline(xintercept = c(0), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 4) + 
  scale_size(range = c(1,7)) + 
  ggtitle(label = "GSEA_kegg") + 
  xlim(c(-5, 5)) + 
  ylim(c(0, 3.5)) + 
  labs(y = '-Log10(p.adjust)') + 
  theme_bw() + 
  theme(plot.title=element_text(size=18,family="serif",color="black",face="bold",hjust=0.5),
        axis.text.y=element_text(size=16,family="serif",color="black",face="bold"),
        axis.text.x=element_text(size=16,family="serif",color="black",face="bold"),
        axis.title=element_text(size=17,family="serif",color="black",face= "bold"),
        legend.background = element_roundrect(color = "#808080", linetype = 1),
        panel.grid = element_blank(), 
        legend.title=element_text(size=14,family="serif",color="black",face="bold"),
        legend.text=element_text(size=13,family="serif",color="black",face="bold")) + 
  annotate(geom = "text", x = 4.5, y = 1.2, label = "p = 0.05", size = 6, family = 'serif', fontface = 'bold') + 
  coord_cartesian(clip = "off") + 
  annotation_custom(
    grob = grid::segmentsGrob(
      y0 = unit(-10, "pt"),
      y1 = unit(-10, "pt"),
      arrow = arrow(angle = 45, length = unit(.2, "cm"), ends = "first"),
      gp = grid::gpar(lwd = 3, col = "#74add1")
    ), 
    xmin = -4, 
    xmax = -1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Down",
      gp = grid::gpar(col = "#74add1", fontsize = 15, fontfamily = 'serif', fontface = 'bold')
    ),
    xmin = -4, 
    xmax = -1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::segmentsGrob(
      y0 = unit(-10, "pt"),
      y1 = unit(-10, "pt"),
      arrow = arrow(angle = 45, length = unit(.2, "cm"), ends = "last"),
      gp = grid::gpar(lwd = 3, col = "#d73027")
    ), 
    xmin = 4, 
    xmax = 1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Up",
      gp = grid::gpar(col = "#d73027", fontsize = 15, fontfamily = 'serif', fontface = 'bold')
    ),
    xmin = 4, 
    xmax = 1,
    ymin = 3.5,
    ymax = 3.5
  ) 
p

####----save result----####
ggsave(filename = "result/GSEA_kegg_vol_c1.pdf", height = 6.5, width = 7)
save(p, file = 'result/GSEA_kegg_vol_c1.rda')




############################################
#c2#########################################
############################################
rm(list = ls())
setwd('E:/work/250324_sleep/10_enrichment/enrichment/kegg/')

####----load R Package----####
library(tidyverse)
library(ggrepel)
library(ggfun)
library(grid)

####----load data----####
df <- read.csv('result/GSEA_kegg_c2.csv', 
               header = T, 
               check.names = F, 
               row.names = 1)
df$padj <- df$p.adjust
df$change <- 'NS'
df[which(df$NES>1 & df$p.adjust<0.05), "change"] <- 'Up'
df[which(df$NES<(-1) & df$p.adjust<0.05), "change"] <- 'Down'
df[which(df$NES<0 & df$p.adjust>=0.05), 'change'] <- 'NS_Down'
df[which(df$NES>0 & df$p.adjust>=0.05), 'change'] <- 'NS_Up'
df$show <- 'None'
temp <- df[order(df$p.adjust, decreasing = F), ]
df[rownames(temp[which(temp$change=='Up'), ])[1:5], 'show'] <- 'Up'
df[rownames(temp[which(temp$change=='Down'), ])[1:5], 'show'] <- 'Down'

####----plot----####
p <- ggplot(data = df) + 
  geom_point(aes(x = NES, y = -log10(padj), 
                 color = NES,
                 size = -log10(padj))) + 
  # geom_point(data =  df %>%
  #              tidyr::drop_na() %>%
  #              dplyr::filter(change != "Normal") %>%
  #              dplyr::arrange(desc(-log10(padj))) %>%
  #              dplyr::slice(1:20),
  #            aes(x = NES, y = -log10(padj),
  #                # fill = NES,
  #                size = -log10(padj)),
  #            shape = 21, show.legend = F, color = 'transparent') +
  geom_text_repel(data =  df %>%
                    tidyr::drop_na() %>%
                    dplyr::filter(show == "Up"),
                  aes(x = NES, y = -log10(padj), label = ID),
                  box.padding = unit(0.4, "lines"),
                  nudge_x = 0.3,
                  nudge_y = 0.15,
                  segment.curvature = 0.3,
                  segment.ncp = 4,
                  segment.angle = 25,
                  direction = "y",
                  hjust = "left", 
                  family = 'serif', 
                  fontface = 'plain',
                  size = 5
  ) +
  geom_text_repel(data =  df %>% 
                    tidyr::drop_na() %>% 
                    dplyr::filter(show == "Down"),
                  aes(x = NES, y = -log10(padj), label = ID),
                  box.padding = unit(0.6, "lines"),
                  nudge_x = -0.3,
                  nudge_y = 0.15,
                  segment.curvature = 0.3,
                  segment.ncp = 4,
                  segment.angle = 25,
                  direction = "y", 
                  hjust = "right", 
                  family = 'serif', 
                  fontface = 'plain',
                  size = 5
  ) + 
  scale_color_gradientn(colours = c("#3288bd", "#66c2a5","#ffffbf", "#f46d43", "#9e0142"),
                        values = seq(0, 1, 0.2)) +
  scale_fill_gradientn(colours = c("#3288bd", "#66c2a5","#ffffbf", "#f46d43", "#9e0142"),
                       values = seq(0, 1, 0.2)) +
  geom_vline(xintercept = c(0), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 4) + 
  scale_size(range = c(1,7)) + 
  ggtitle(label = "GSEA_kegg") + 
  xlim(c(-5, 5)) + 
  ylim(c(0, 3.5)) + 
  labs(y = '-Log10(p.adjust)') + 
  theme_bw() + 
  theme(plot.title=element_text(size=18,family="serif",color="black",face="bold",hjust=0.5),
        axis.text.y=element_text(size=16,family="serif",color="black",face="bold"),
        axis.text.x=element_text(size=16,family="serif",color="black",face="bold"),
        axis.title=element_text(size=17,family="serif",color="black",face= "bold"),
        legend.background = element_roundrect(color = "#808080", linetype = 1),
        panel.grid = element_blank(), 
        legend.title=element_text(size=14,family="serif",color="black",face="bold"),
        legend.text=element_text(size=13,family="serif",color="black",face="bold")) + 
  annotate(geom = "text", x = 4.5, y = 1.2, label = "p = 0.05", size = 6, family = 'serif', fontface = 'bold') + 
  coord_cartesian(clip = "off") + 
  annotation_custom(
    grob = grid::segmentsGrob(
      y0 = unit(-10, "pt"),
      y1 = unit(-10, "pt"),
      arrow = arrow(angle = 45, length = unit(.2, "cm"), ends = "first"),
      gp = grid::gpar(lwd = 3, col = "#74add1")
    ), 
    xmin = -4, 
    xmax = -1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Down",
      gp = grid::gpar(col = "#74add1", fontsize = 15, fontfamily = 'serif', fontface = 'bold')
    ),
    xmin = -4, 
    xmax = -1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::segmentsGrob(
      y0 = unit(-10, "pt"),
      y1 = unit(-10, "pt"),
      arrow = arrow(angle = 45, length = unit(.2, "cm"), ends = "last"),
      gp = grid::gpar(lwd = 3, col = "#d73027")
    ), 
    xmin = 4, 
    xmax = 1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Up",
      gp = grid::gpar(col = "#d73027", fontsize = 15, fontfamily = 'serif', fontface = 'bold')
    ),
    xmin = 4, 
    xmax = 1,
    ymin = 3.5,
    ymax = 3.5
  ) 
p

####----save result----####
ggsave(filename = "result/GSEA_kegg_vol_c2.pdf", height = 6.5, width = 7)
save(p, file = 'result/GSEA_kegg_vol_c2.rda')




############################################
#c3#########################################
############################################
rm(list = ls())
setwd('E:/work/250324_sleep/10_enrichment/enrichment/kegg/')

####----load R Package----####
library(tidyverse)
library(ggrepel)
library(ggfun)
library(grid)

####----load data----####
df <- read.csv('result/GSEA_kegg_c3.csv', 
               header = T, 
               check.names = F, 
               row.names = 1)
df$padj <- df$p.adjust
df$change <- 'NS'
df[which(df$NES>1 & df$p.adjust<0.05), "change"] <- 'Up'
df[which(df$NES<(-1) & df$p.adjust<0.05), "change"] <- 'Down'
df[which(df$NES<0 & df$p.adjust>=0.05), 'change'] <- 'NS_Down'
df[which(df$NES>0 & df$p.adjust>=0.05), 'change'] <- 'NS_Up'
df$show <- 'None'
temp <- df[order(df$p.adjust, decreasing = F), ]
df[rownames(temp[which(temp$change=='Up'), ])[1:4], 'show'] <- 'Up'
df[rownames(temp[which(temp$change=='Down'), ])[1:4], 'show'] <- 'Down'

####----plot----####
p <- ggplot(data = df) + 
  geom_point(aes(x = NES, y = -log10(padj), 
                 color = NES,
                 size = -log10(padj))) + 
  # geom_point(data =  df %>%
  #              tidyr::drop_na() %>%
  #              dplyr::filter(change != "Normal") %>%
  #              dplyr::arrange(desc(-log10(padj))) %>%
  #              dplyr::slice(1:20),
  #            aes(x = NES, y = -log10(padj),
  #                # fill = NES,
  #                size = -log10(padj)),
  #            shape = 21, show.legend = F, color = 'transparent') +
  geom_text_repel(data =  df %>%
                    tidyr::drop_na() %>%
                    dplyr::filter(show == "Up"),
                  aes(x = NES, y = -log10(padj), label = ID),
                  box.padding = unit(0.5, "lines"),
                  nudge_x = 0.3,
                  nudge_y = 0.15,
                  segment.curvature = 0.3,
                  segment.ncp = 4,
                  segment.angle = 25,
                  direction = "y",
                  hjust = "left", 
                  family = 'serif', 
                  fontface = 'plain',
                  size = 5
  ) +
  geom_text_repel(data =  df %>% 
                    tidyr::drop_na() %>% 
                    dplyr::filter(show == "Down"),
                  aes(x = NES, y = -log10(padj), label = ID),
                  box.padding = unit(0.6, "lines"),
                  nudge_x = -0.5,
                  nudge_y = 0.3,
                  segment.curvature = 0.5,
                  segment.ncp = 5,
                  segment.angle = 30,
                  direction = "y", 
                  hjust = "right", 
                  family = 'serif', 
                  fontface = 'plain', 
                  max.overlaps = 20,
                  size = 5
  ) + 
  scale_color_gradientn(colours = c("#3288bd", "#66c2a5","#ffffbf", "#f46d43", "#9e0142"),
                        values = seq(0, 1, 0.2)) +
  scale_fill_gradientn(colours = c("#3288bd", "#66c2a5","#ffffbf", "#f46d43", "#9e0142"),
                       values = seq(0, 1, 0.2)) +
  geom_vline(xintercept = c(0), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 4) + 
  scale_size(range = c(1,7)) + 
  ggtitle(label = "GSEA_kegg") + 
  xlim(c(-5, 5)) + 
  ylim(c(0, 3.5)) + 
  labs(y = '-Log10(p.adjust)') + 
  theme_bw() + 
  theme(plot.title=element_text(size=18,family="serif",color="black",face="bold",hjust=0.5),
        axis.text.y=element_text(size=16,family="serif",color="black",face="bold"),
        axis.text.x=element_text(size=16,family="serif",color="black",face="bold"),
        axis.title=element_text(size=17,family="serif",color="black",face= "bold"),
        legend.background = element_roundrect(color = "#808080", linetype = 1),
        panel.grid = element_blank(), 
        legend.title=element_text(size=14,family="serif",color="black",face="bold"),
        legend.text=element_text(size=13,family="serif",color="black",face="bold")) + 
  annotate(geom = "text", x = 4.5, y = 1.2, label = "p = 0.05", size = 6, family = 'serif', fontface = 'bold') + 
  coord_cartesian(clip = "off") + 
  annotation_custom(
    grob = grid::segmentsGrob(
      y0 = unit(-10, "pt"),
      y1 = unit(-10, "pt"),
      arrow = arrow(angle = 45, length = unit(.2, "cm"), ends = "first"),
      gp = grid::gpar(lwd = 3, col = "#74add1")
    ), 
    xmin = -4, 
    xmax = -1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Down",
      gp = grid::gpar(col = "#74add1", fontsize = 15, fontfamily = 'serif', fontface = 'bold')
    ),
    xmin = -4, 
    xmax = -1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::segmentsGrob(
      y0 = unit(-10, "pt"),
      y1 = unit(-10, "pt"),
      arrow = arrow(angle = 45, length = unit(.2, "cm"), ends = "last"),
      gp = grid::gpar(lwd = 3, col = "#d73027")
    ), 
    xmin = 4, 
    xmax = 1,
    ymin = 3.5,
    ymax = 3.5
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Up",
      gp = grid::gpar(col = "#d73027", fontsize = 15, fontfamily = 'serif', fontface = 'bold')
    ),
    xmin = 4, 
    xmax = 1,
    ymin = 3.5,
    ymax = 3.5
  ) 
p

####----save result----####
ggsave(filename = "result/GSEA_kegg_vol_c3.pdf", height = 6.5, width = 7)
save(p, file = 'result/GSEA_kegg_vol_c3.rda')
