#===============================================================================
# Testing Salinomycin's effect on brain organoids (Fig. 6C-F)
# Experiments conducted by AH
# Analysis by AH (Claude Sonnet v.4.5 was used for streamlining the code and plotting)
#===============================================================================


library(tidyverse)
library(dplyr)
library(readr)
library(ggrepel)
library(broom)
library(pheatmap)
library(drc)
library(DescTools)
library(RColorBrewer)

project_root <- if (dir.exists(file.path("data"))) "." else if (dir.exists(file.path("..", "data"))) ".." else "."
data_dir <- file.path(project_root, "data")

#=========================================================
#Plot Salinomycin
#=========================================================
#Load data
SMallRepeats_with_technicalReps_in_one_file <- read.csv2(file.path(data_dir, "SMallRepeats_with_technicalReps_in_one_file.csv"))
#Remove timestamp
SMallRepeats_with_technicalReps_in_one_file$Date.Time <- NULL

#Adjust the time for the measurements that started 3 or 4hpi
SMallRepeats_with_technicalReps_in_one_file_adjusted <- SMallRepeats_with_technicalReps_in_one_file %>% 
  mutate(Elapsed_adjust = ifelse(Independent %in%c(1,3), Elapsed + 3, Elapsed))

#Remove orginial hpi column
SMallRepeats_with_technicalReps_in_one_file_adjusted$Elapsed <- NULL

#Bring to long format
SM_long <- SMallRepeats_with_technicalReps_in_one_file_adjusted %>% 
  pivot_longer(
    cols = -c(Elapsed_adjust, Technical, Independent),
    names_to = "Combinations",
    values_to = "Infection_value"
  )

#Calculate the mean of the technical replicates within one independent replicate
SM_long_technical_mean <- SM_long %>% 
  group_by(Elapsed_adjust, Independent, Combinations) %>% 
  summarise(MeanTechnical = mean(Infection_value)) %>% 
  ungroup()
 
#Filter for 12, 24, 36, 48, 60, 72hpi since one replicate was measured every 4h instead of every 3h, so there is only every 12h a datapoint
SM_long_technical_mean_timefiltered <- SM_long_technical_mean %>% 
  filter(Elapsed_adjust %in% c("12", "24", "36", "48", "60", "72"))

#Mean of indepent replicate
SM_long_independent_mean <- SM_long_technical_mean_timefiltered %>% 
  group_by(Elapsed_adjust, Combinations) %>% 
  mutate(MeanIndependent = mean(MeanTechnical), SDIndependent = sd(MeanTechnical)) %>% 
  ungroup()

#Seperate conditions column
SM_long_independent_mean_separated <- SM_long_independent_mean %>% 
  separate(
  col = Combinations,
  into = c("Aciclovir", "AC_conc", "AC_unit","Salinomycin", "SM_conc", "SM_unit"),
  sep = "\\.",
  extra= "merge"  )


#Filter on conditions of interest
SM_long_independent_mean_condition_filtered <- SM_long_independent_mean %>% 
  filter(Combinations %in% c("Aciclovir.0.uM.Salinomycin.0.uM", "Aciclovir.0.uM.Salinomycin.1.µM", "Aciclovir.10.µM.Salinomycin.0.uM", "Aciclovir.1.µM.Salinomycin.0.uM", "Aciclovir.1.µM.Salinomycin.0_2.µM"))

color_combi_hpi <- c("#454B54", "#48C0A4", "#4D908E","#91BDBB","#4682B4")

#Write csv for Source data
write.csv(SM_long_independent_mean_condition_filtered, "Fig.6B.csv", row.names = F)

#Plot
ggplot(SM_long_independent_mean_condition_filtered, aes(x = Elapsed_adjust, y = MeanIndependent, color = Combinations, group = Combinations)) +
  geom_ribbon(aes(ymin = MeanIndependent - SDIndependent, 
                  ymax = MeanIndependent + SDIndependent,
                  fill = Combinations), 
              alpha = 0.2,              
              color = NA) +             
  geom_line(linewidth = 1.5) +
  labs(
    x = "hpi",
    y = "GFP/RFP",
    color = "Combinations",
    fill = "Combinations" 
  ) +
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
  theme(legend.position = "right") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))+
  scale_color_manual(values = color_combi_hpi) +
  scale_fill_manual(values = color_combi_hpi) 

#Save PDF
ggsave("20260518_AC_SM_Combi_Line.pdf",
       width = 10,
       height = 8,
       units ="cm")
