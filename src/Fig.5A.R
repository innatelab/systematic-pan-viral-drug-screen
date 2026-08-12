#===============================================================================
# Plot SeV against Salinomycin (Fig.5A)
#Experiments analysis conducted by AH
#===============================================================================
library(tidyverse)
library(ggplot2)
library(DescTools)

project_root <- if (dir.exists(file.path("data"))) "." else if (dir.exists(file.path("..", "data"))) ".." else "."
data_dir <- file.path(project_root, "data")

#Import data 
ALL_replicates.grouped_timecourse <- read.csv2(file.path(data_dir, "ALL_replicates grouped_timecourse.csv"))

#Filter out first replicate (First replicate is excluded due to a virus dilution mistake)
replicates.grouped_wo_Rep1 <- ALL_replicates.grouped_timecourse %>% 
  filter(Replicate != 1)

#Remove the timestamp
Sev_SM_combined <- replicates.grouped_wo_Rep1[,-1]

#Select 72hpi timepoint; for Replicate 3 and 4, measurement was started 4h after infection
Sev_SM_combined_all_72hpi <- Sev_SM_combined %>% 
  filter((Replicate == 2 & Elapsed == 72) |
           (Replicate %in% c(3, 4) & Elapsed == 68))

#Select 48hpi timepoint; for Replicate 3 and 4, measurement was started 4h after infection
Sev_SM_combined_all_48hpi <- Sev_SM_combined %>% 
  filter((Replicate == 2 & Elapsed == 48) |
           (Replicate %in% c(3, 4) & Elapsed == 44))


drug_order <- c("DMSO.10.uM", "Salinomycin.10.uM", "DMSO.1.uM","Salinomycin.1.uM")


#Color bars
colors <- c("DMSO.10.uM" = "#454B54",
               "Salinomycin.10.uM"= "#4682B4",
               #"DMSO.1.uM" = "#7D848E",      
               "Salinomycin.1.uM"= "#7FA8C9")

#Color errorbars and points
colors_points_errorbar <- c("DMSO.10.uM" = "#2A2F35",
                               "Salinomycin.10.uM"= "#2B506E",
                               #"DMSO.1.uM" = "#454B54",
                               "Salinomycin.1.uM"= "#4F6D85")

# Bring from wide to long format (the DMSO with lower DMSO concentration was removed due to negletcable effects for clearity reason)
Sev_SM_combined_long <- Sev_SM_combined_all_48hpi %>%
  pivot_longer(cols = -c(Elapsed, Replicate), 
               names_to = "Condition", 
               values_to = "Value")%>% 
  filter(Condition != "DMSO.1.uM")

#Dunnet's test
Sev_SM_combined_long$Condition <- factor(Sev_SM_combined_long$Condition)
Sev_SM_combined_long$Condition <- relevel(Sev_SM_combined_long$Condition, ref = "DMSO.10.uM")

dunnett_result_SeV_SM <- DunnettTest(
  x = Sev_SM_combined_long$Value,
  g = Sev_SM_combined_long$Condition
  )
print(dunnett_result_SeV_SM)



 # Average across replicates
Sev_SM_combined_averaged <- Sev_SM_combined_long %>%
  group_by(Condition) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    .groups = "drop"
  )
  
# Create barplot
Sev_SM_combined_averaged_bar <- ggplot(Sev_SM_combined_averaged, aes(x = Condition, y = Mean)) +
  geom_bar(aes(fill = Condition),
           stat = "identity", 
           position = position_dodge(width = 0.9),
           width = 0.7)+
  geom_errorbar(aes(x = Condition,
                    ymin = Mean - SD, 
                    ymax = Mean + SD,
                    color = Condition),
                position = position_dodge(width = 0.9),
                width = 0.25,
                linewidth = 0.4) +
  geom_point(data = Sev_SM_combined_long, 
             aes(x = Condition, y = Value, color = Condition),
             position = position_jitterdodge(dodge.width = 0.9),
             size = 1.2,
             shape = 16) +
   labs(x = "",
       y = "GFP/RFP") +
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
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_points_errorbar)

print(Sev_SM_combined_averaged_bar)

# Save Barplot
ggsave("20260518_barplot_SeV_SM_48hpi.pdf",
       plot = Sev_SM_combined_averaged_bar,
       width = 3,
       height = 8,
       units ="cm",
       device ="pdf")
