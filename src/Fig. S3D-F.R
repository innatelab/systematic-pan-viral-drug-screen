#===========================================================
#Cell titer glow analysis, done by AH
#===========================================================

# Load libraries
library(tidyverse)
library(dplyr)
library(ggrepel)
library(stringr)
library(DescTools)

#Import dataframe
CellTiterglow_df <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/CellTiterGlow/CellTiterglow_replicates_mean_forR.csv")

#Calculate mean and sd
CellTiterglow_df_mean <- CellTiterglow_df %>% 
  group_by(Celltype, Cells.well, Condition) %>% 
  mutate(Mean = mean(c(Rep1, Rep2, Rep3)),
         SD = sd(c(Rep1, Rep2, Rep3))) %>% 
  ungroup()

#Bring to long-format
CellTiterglow_df_mean_long <- CellTiterglow_df_mean %>% 
  pivot_longer(cols = starts_with("Rep"),
               names_to = "Replicate",
               values_to = "Value")


######Plot CellTiter glow results
#Define order of drugs
drug_order <- c("DMSO", "H2O2", "10", "3", "1", "0,3", "0,1")

#Plot barplot (per cell); exclude 10k A549 due to very high cell density; HFF 5k/well cannot be used to high fluctuation in the data and missing 0.3µM and 0.1µM for one replicate  
CellTiterglow_df_mean_long_toPlot <- CellTiterglow_df_mean_long %>% 
  filter(Celltype == "HFF" & Cells.well == "10000" | Celltype == "A549" & Cells.well == "5000" )

#A549
CellTiterglow_df_mean_long_A549<- CellTiterglow_df_mean_long_toPlot %>% 
  filter(Celltype == "A549") %>% 
  mutate(Condition = factor(Condition, levels = drug_order)) 

#Colors for bars and points/errorbars 
colors_bars <- c("DMSO" = "#454B54",
               "10"= "#4682B4",
               "3"="#4682B4","1"="#4682B4","0,3"="#4682B4","0,1"="#4682B4",
               "H2O2"="#4D908E")

colors_points_errorbar <- c("DMSO" = "#2A2F35",
                               "10"= "#2B506E",
                               "3"="#2B506E","1"= "#2B506E","0,3"= "#2B506E","0,1"= "#2B506E",
                               "H2O2"="#2D5756")

write_tsv(CellTiterglow_df_mean_long_A549, "source_CelltiterGlo.txt")

#Plot
ggplot(data = CellTiterglow_df_mean_long_A549, aes(x = Condition, y = Mean)) +
  geom_bar(aes(fill = Condition),
           stat = "identity", 
           position = position_dodge(width = 0.9),
           width = 0.7) +
  geom_point(data = CellTiterglow_df_mean_long_A549, 
             aes(x = Condition, y = Value, color = Condition),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(
    data = CellTiterglow_df_mean_long_A549,
    aes(x = Condition,
        ymin = Mean - SD,
        ymax = Mean + SD,
        color = Condition),
    position = position_dodge(width = 0.9),
    width = 0.25, 
    linewidth = 0.4
  ) +
  
  labs(
    x = "", y = "Luminescence"
  ) +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks       = element_line(linewidth = 0.3, color = "black"),
    axis.line        = element_line(linewidth = 0.4, color = "black"),
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),

    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8),
    legend.key       = element_rect(fill = "white"),
    legend.position  = "none",
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text       = element_text(size = 9, color = "black")
  ) +
  scale_fill_manual(values = colors_bars) +
  scale_color_manual(values = colors_points_errorbar)


ggsave("20260803_CellTiterGlow_A549_48h.pdf",
       width = 10,
       height = 10,
       units ="cm")

#=====================================================
#Plot Celltiter glo data normalized to cell count
#=====================================================
#Load Cellpose cell count
Cellpose_Cellcount_Cropped0.7 <- read.csv("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/CellTiterGlow/Cellpose_Cellcount_Cropped0.7.csv", sep=";")

#Load CellTiterGlo 
CellTiterGlo_allReps_singleWells_A549_5k <- read.csv("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/CellTiterGlow/CellTiterGlo_allReps_singleWells_A549_5k.csv", sep=";")

#Bring CellTiterGlo to long format
CellTiterGlo_long <- CellTiterGlo_allReps_singleWells_A549_5k %>% 
  pivot_longer(cols = -Rep,
               names_to = "Well",
               values_to = "Value")

#Merge CellTiterGlo and cell count by Well and Rep
df_merged <- CellTiterGlo_long %>% 
  inner_join(Cellpose_Cellcount_Cropped0.7, by = c("Rep", "Well"), relationship = "one-to-one") %>% 
  rename(Cells = X.cells)

#Normalize CellTiterglo to cells 
df_merged_norm <- df_merged %>% 
  mutate(Norm = Value / Cells)
ggplot(df_merged_norm, aes(x = Well, y = Norm)) +
  geom_col() +
  facet_wrap(~ Rep)

#Add Conditions to the wells
Well_to_condition <- read.csv("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/CellTiterGlow/Well_to_condition.csv", sep=";")
df_merged_norm <- df_merged_norm %>% 
  inner_join(Well_to_condition, by = "Well") 

#Normalize technical replicates
df_merged_norm_tech_mean <- df_merged_norm %>% 
  group_by(Rep, Condition) %>% 
  summarise(TechMean = mean(Norm)) %>% 
  ungroup()

#Order drug
drug_order_normalized <- c("NTC_1", "H2O2_1", "SM_10", "SM_3", "SM_1", "SM_0.3", "SM_0.1")

#Normalize biological replicate
df_merged_norm_mean <- df_merged_norm_tech_mean %>% 
  group_by(Condition) %>% 
  mutate(Mean = mean(TechMean), SD = sd(TechMean)) %>% 
  ungroup() %>% 
  mutate(Condition = factor(Condition, levels = drug_order_normalized))


#Plot normalized data

#Defining colors for plot
colors_bars_normalized <- c("NTC_1" = "#454B54",
                 "SM_10"= "#4682B4",
                 "SM_3"="#4682B4","SM_1"="#4682B4","SM_0.3"="#4682B4","SM_0.1"="#4682B4",
                 "H2O2_1"="#4D908E")

colors_points_errorbar_normalized <- c("NTC_1" = "#2A2F35",
                            "SM_10"= "#2B506E",
                            "SM_3"="#2B506E","SM_1"= "#2B506E","SM_0.3"= "#2B506E","SM_0.1"= "#2B506E",
                            "H2O2_1"="#2D5756")

#Write csv for source data
write_csv(df_merged_norm_mean, "source_CelltiterGlo_Cellpose_norm.csv")


#Create the plot
ggplot(data = df_merged_norm_mean, aes(x = Condition, y = Mean)) +
  geom_bar(aes(fill = Condition),
           stat = "identity", 
           position = position_dodge(width = 0.9),
           width = 0.7) +
  geom_point(data = df_merged_norm_mean, 
             aes(x = Condition, y = TechMean, color = Condition),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(
    data = df_merged_norm_mean,
    aes(x = Condition,
        ymin = Mean - SD,
        ymax = Mean + SD,
        color = Condition),
    position = position_dodge(width = 0.9),
    width = 0.25, 
    linewidth = 0.4
  ) +
  
  labs(
    x = "", y = "Luminescence/Cells in 2mm^2"
  ) +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks       = element_line(linewidth = 0.3, color = "black"),
    axis.line        = element_line(linewidth = 0.4, color = "black"),
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8),
    legend.key       = element_rect(fill = "white"),
    legend.position  = "none",
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text       = element_text(size = 9, color = "black")
  ) +
  scale_fill_manual(values = colors_bars_normalized) +
  scale_color_manual(values = colors_points_errorbar_normalized)


ggsave("20260806_CellTiterGlo_normalized_A549_48h.pdf",
       width = 10,
       height = 10,
       units ="cm")

#==================================================================================================
#Plot PI normalized to the cells 
#=========================================================================================

#Load data
PI_area <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/CellTiterGlow/PI_area.csv")

#Bring CellTiterGlo to long format
PI_area_long <- PI_area %>% 
  pivot_longer(cols = -Rep,
               names_to = "Well",
               values_to = "Value")

#Merge CellTiterGlo and cell count by Well and Rep
PI_area_merged <- PI_area_long %>% 
  inner_join(Cellpose_Cellcount_Cropped0.7, by = c("Rep", "Well"), relationship = "one-to-one") %>% 
  rename(Cells = X.cells)

#Normalize CellTiterglo to cells 
PI_area_merged_norm <- PI_area_merged %>% 
  mutate(Norm = Value / Cells)
ggplot(PI_area_merged_norm, aes(x = Well, y = Norm)) +
  geom_col() +
  facet_wrap(~ Rep)

#Add Conditions to the wells
Well_to_condition <- read.csv("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/CellTiterGlow/Well_to_condition.csv", sep=";")
PI_area_merged_norm <- PI_area_merged_norm %>% 
  inner_join(Well_to_condition, by = "Well") 

#Normalize technical replicates (na.rm = T because two wells of the SM 10µM conc in Rep2 were not PI treated)
PI_area_merged_norm_tech_mean <- PI_area_merged_norm %>% 
  group_by(Rep, Condition) %>% 
  summarise(TechMean = mean(Norm, na.rm = T)) %>% 
  ungroup()

#Normalize biological replicate (na.rm = T, because NTC in Rep1 was not PI treated)
PI_area_merged_norm_mean <- PI_area_merged_norm_tech_mean %>% 
  group_by(Condition) %>% 
  mutate(Mean = mean(TechMean, na.rm = T), SD = sd(TechMean, na.rm = T)) %>% 
  ungroup() %>% 
  mutate(Condition = factor(Condition, levels = drug_order_normalized))

#Write csv to add to Source data 
write_csv(PI_area_merged_norm_mean, "source_PI_Cellpose_norm.csv")

#Create the plot
ggplot(data = PI_area_merged_norm_mean, aes(x = Condition, y = Mean)) +
  geom_bar(aes(fill = Condition),
           stat = "identity", 
           position = position_dodge(width = 0.9),
           width = 0.7) +
  geom_point(data = PI_area_merged_norm_mean, 
             aes(x = Condition, y = TechMean, color = Condition),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(
    data = PI_area_merged_norm_mean,
    aes(x = Condition,
        ymin = Mean - SD,
        ymax = Mean + SD,
        color = Condition),
    position = position_dodge(width = 0.9),
    width = 0.25, 
    linewidth = 0.4
  ) +
  
  labs(
    x = "", y = "Luminescence/Cells in 2mm^2"
  ) +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks       = element_line(linewidth = 0.3, color = "black"),
    axis.line        = element_line(linewidth = 0.4, color = "black"),
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8),
    legend.key       = element_rect(fill = "white"),
    legend.position  = "none",
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text       = element_text(size = 9, color = "black")
  ) +
  scale_fill_manual(values = colors_bars_normalized) +
  scale_color_manual(values = colors_points_errorbar_normalized)


ggsave("20260807_PI_normalized_A549_48h.pdf",
       width = 10,
       height = 10,
       units ="cm")
