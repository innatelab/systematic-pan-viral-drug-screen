#===============================================================================
# Testing Salinomycin's effect on brain organoids (Fig. 6C-F)
# Experiments conducted by MC & LR, FACS analysis conducted by MC
# R code generation and Final plotting by AH (Claude Sonnet v.4.5 was used for streamlining the code and plotting)
#===============================================================================

library(tidyverse)
library(dplyr)
library(readr)
library(ggrepel)
library(broom)
library(pheatmap)
library(DescTools)
library(RColorBrewer)

#===============================================================================
#Analysis Salinomycin pretreatment (Fig. 6c&D)
#===============================================================================

project_root <- if (dir.exists(file.path("data"))) "." else if (dir.exists(file.path("..", "data"))) ".." else "."
data_dir <- file.path(project_root, "data")

#Load data
Salinomycin.raw.data_pretreated <- read.csv(file.path(data_dir, "Salinomycin raw data_pretreated.csv"), sep=";")

#Tidy column names
Salinomycin.raw.data_pretreated$Cells...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_pretreated$Cells...Parent)))
Salinomycin.raw.data_pretreated$Alive.cells...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_pretreated$Alive.cells...Parent)))
Salinomycin.raw.data_pretreated$Dead.cells...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_pretreated$Dead.cells...Parent)))
Salinomycin.raw.data_pretreated$GFP.POS...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_pretreated$GFP.POS...Parent)))

#Seperate condition column 
SM_pretreaded_polished <- Salinomycin.raw.data_pretreated %>% 
  drop_na() %>% 
  separate(
    col = Sample,
    into = c("H9", "MOI", "µM", "Rep"),
    sep = "\\-",
    extra= "merge"  )

#Calculate mean
SM_pretreaded_polished_mean <- SM_pretreaded_polished %>% 
  group_by(MOI, µM) %>% 
  mutate(Mean_GFP = mean(GFP.POS...Parent), SD_GFP = sd(GFP.POS...Parent)) %>% 
  mutate(Mean_Dead = mean(Dead.cells...Parent), SD_Dead = sd(Dead.cells...Parent)) %>% 
  ungroup()

#Give unique names
SM_pretreaded_polished_mean_unique <- SM_pretreaded_polished_mean %>% 
  mutate(uniqueName = paste(MOI, µM,sep = "_"))

#Order the different conditions
condition_order <- c(
  "MOI1_0uM",
  "MOI1_1uM",
  "MOI1_5uM",
  "MOI1_10uM",
  "MOI0_0uM",
  "MOI0_10uM")

#Change to factor (for plotting and Dunnett's test)
SM_pretreaded_polished_mean_unique_ordered <- SM_pretreaded_polished_mean_unique %>% 
  mutate(uniqueName = factor(uniqueName, levels = condition_order)) %>% 
  arrange(uniqueName)
  
colors <- c("#454B54", "#4682B4", "#4682B4", "#4682B4","#4D908E", "#4D908E")

colors_errorbars_points <- c("#2A2F35","#2B506E","#2B506E","#2B506E","#2D5756", "#2D5756" )


#Plot GFP
ggplot(SM_pretreaded_polished_mean_unique_ordered, aes(x = uniqueName, y = Mean_GFP)) +
  geom_bar(aes(fill = uniqueName),
           stat = "identity", position = position_dodge(width = 0.9), width = 0.7) +
  geom_point(data = SM_pretreaded_polished_mean_unique_ordered, aes(x = uniqueName, y = GFP.POS...Parent, color = uniqueName),
             position = position_dodge(width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(aes(ymin = Mean_GFP  - SD_GFP , ymax = Mean_GFP + SD_GFP, color = uniqueName), 
                position = position_dodge(width = 0.9), 
                width = 0.25, 
                linewidth = 0.4) +
  labs(x = "", 
       y = "% GFP+", 
       title = "") +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size =9, color = "black")
  ) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)),limits = c(0, 6), breaks = 1:6)+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_errorbars_points)



ggsave("20260417_Organoids_SM_pretreated.pdf",
       width = 4,
       height = 8,
       units ="cm")

#Dunnett test
dunnett_test_Organoids_pretreated <- DunnettTest(x = SM_pretreaded_polished_mean_unique_ordered$GFP.POS...Parent, 
                                         g = SM_pretreaded_polished_mean_unique_ordered$uniqueName, 
                                         control = "MOI1_0uM")
print(dunnett_test_Organoids_pretreated)

##Plot Cell death

#Normalize to MOI1 and 0µM and calculate the mean
SM_pretreaded_polished_mean_unique_ordered_normalized <- SM_pretreaded_polished_mean_unique_ordered %>% 
  group_by(Rep) %>% 
  mutate(normalized_Dead = Dead.cells...Parent / Dead.cells...Parent [uniqueName == "MOI0_0uM"]) %>% 
  ungroup() %>%
  group_by(uniqueName) %>% 
  mutate(Mean_normalized_Dead = mean(normalized_Dead), SD_normalized_Dead = sd(normalized_Dead)) %>% 
  ungroup()


#Plot Cell death
ggplot(SM_pretreaded_polished_mean_unique_ordered_normalized, aes(x = uniqueName, y = Mean_normalized_Dead )) +
  geom_bar(aes(fill = uniqueName), stat = "identity", position = position_dodge(width = 0.9), width = 0.7) +
  geom_point( aes(x = uniqueName, y = normalized_Dead, color = uniqueName),
              position = position_dodge(width = 0.9),
              shape = 16,
              size = 1.2) +
  geom_errorbar(aes(ymin = Mean_normalized_Dead - SD_normalized_Dead , ymax = Mean_normalized_Dead + SD_normalized_Dead , color = uniqueName), 
                position = position_dodge(width = 0.9), 
                width = 0.25, 
                linewidth = 0.4) +
  labs(x = "", 
       y = "PI+ cells normalized to untreated cells", 
       title = "") +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size =9, color = "black")
  ) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)),limits = c(0, 2))+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_errorbars_points)

#Save PDF
ggsave("20260518_Organoids_SM_pretreated_death_normalized.pdf",
       width = 4,
       height = 8,
       units ="cm")

#===========================================================================
#SM treatment and HSV-1 infection in parallel
#===========================================================================
#Load data
Salinomycin.raw.data_parallel <- read.csv(file.path(data_dir, "Salinomycin raw data_parallel.csv"), sep=";")

#Tidy column names
Salinomycin.raw.data_parallel$Cells...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_parallel$Cells...Parent)))
Salinomycin.raw.data_parallel$Alive.cells...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_parallel$Alive.cells...Parent)))
Salinomycin.raw.data_parallel$Dead.cells...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_parallel$Dead.cells...Parent)))
Salinomycin.raw.data_parallel$GFP.POS...Parent <- as.numeric(gsub("%", "", gsub(",", ".", Salinomycin.raw.data_parallel$GFP.POS...Parent)))

#Seperate condition column
SM_polished_parallel <- Salinomycin.raw.data_parallel %>% 
  drop_na() %>% 
  separate(
    col = Sample,
    into = c("H9", "MOI", "µM", "Rep"),
    sep = "\\-",
    extra= "merge"  )

#Calculate mean
SM_polished_parallel_mean <- SM_polished_parallel %>% 
  group_by(MOI, µM) %>% 
  mutate(Mean_GFP = mean(GFP.POS...Parent), SD_GFP = sd(GFP.POS...Parent)) %>% 
  mutate(Mean_Dead = mean(Dead.cells...Parent), SD_Dead = sd(Dead.cells...Parent)) %>% 
  ungroup()

#Give unique names
SM_polished_parallel_mean_unique <- SM_polished_parallel_mean %>% 
  mutate(uniqueName = paste(MOI, µM,sep = "_"))

#Order the different conditions
condition_order <- c(
  "MOI1_0uM",
  "MOI1_1uM",
  "MOI1_5uM",
  "MOI1_10uM",
  "MOI0_0uM",
  "MOI0_10uM")

#Change to factor (for plotting and Dunnett's test)
SM_polished_parallel_mean_unique_ordered <- SM_polished_parallel_mean_unique %>% 
  mutate(uniqueName = factor(uniqueName, levels = condition_order)) %>% 
  arrange(uniqueName)

#Plot GFP
ggplot(SM_polished_parallel_mean_unique_ordered, aes(x = uniqueName, y = Mean_GFP)) +
  geom_bar(aes(fill = uniqueName), stat = "identity", position = position_dodge(width = 0.9), width = 0.7) +
  scale_fill_manual(values = colors) +
  geom_point(data = SM_polished_parallel_mean_unique_ordered, aes(x = uniqueName, y = GFP.POS...Parent, color = uniqueName),
             position = position_dodge(width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(aes(ymin = Mean_GFP  - SD_GFP , ymax = Mean_GFP + SD_GFP, color = uniqueName), 
                position = position_dodge(width = 0.9), 
                width = 0.25, 
                linewidth = 0.4) +
  labs(x = "", 
       y = "% GFP+", 
       title = "") +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size =9, color = "black")
  ) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)),limits = c(0, 6), breaks = 0:6)+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_errorbars_points)


ggsave("20260417_Organoids_SM_parallel_GFP.pdf",
       width = 4,
       height = 8,
       units ="cm")

#========================================================
#Analyze cell death
#========================================================

#Normalize to MOI1 and 0µM and calculate the mean
SM_polished_parallel_mean_unique_ordered_normalized <- SM_polished_parallel_mean_unique_ordered %>% 
  group_by(Rep) %>% 
  mutate(normalized_Dead = Dead.cells...Parent / Dead.cells...Parent [uniqueName == "MOI0_0uM"]) %>% 
  ungroup() %>%
  group_by(uniqueName) %>% 
  mutate(Mean_normalized_Dead = mean(normalized_Dead), SD = sd(normalized_Dead)) %>% 
  ungroup()


#Plot Cell death
ggplot(SM_polished_parallel_mean_unique_ordered_normalized, aes(x = uniqueName, y = Mean_normalized_Dead )) +
  geom_bar(aes(fill = uniqueName), stat = "identity", position = position_dodge(width = 0.9), width = 0.7) +
  geom_point( aes(x = uniqueName, y = normalized_Dead, color = uniqueName),
             position = position_dodge(width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(aes(ymin = Mean_normalized_Dead - SD, ymax = Mean_normalized_Dead + SD, color = uniqueName), 
                position = position_dodge(width = 0.9), 
                width = 0.25, 
                linewidth = 0.4) +
  labs(x = "", 
       y = "PI+ cells normalized to untreated cells", 
       title = "") +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size =9, color = "black")
  ) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)),limits = c(0, 2))+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_errorbars_points)



ggsave("20260518_Organoids_SM_parallel_death_normalized.pdf",
       width = 4,
       height = 8,
       units ="cm")


