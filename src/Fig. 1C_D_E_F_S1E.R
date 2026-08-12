#================================================================================
#Analysis (Normalization, Hit definitation, QC) of the primary screen
#Experimentator: Alexander Henrici
#Analysis conducted by Alexander Henrici, Sabri Hamad, Valter Bergant; Interpretation: Alexander Henrici 
#================================================================================

library(tidyverse)
library(dplyr)
library(readr)
library(ggrepel)
library(broom)
library(car)
library(pheatmap)
library(VennDiagram)

##### Determine cytotoxic drugs

#Load cytotox data
source('./src/read_files.R')
data_path <- 'V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Incucyte_raw'

cytotox_raw_df <- tibble()
viruses <- c( "Cytotox_48h")
for (virus in viruses) {
  cytotox_df <- read_virus_plate.f(virus,data_path )
  cytotox_raw_df <-rbind(cytotox_df,cytotox_raw_df) 
}

#clean outliers:
cytotox_df <- cytotox_raw_df 

cytotox_df <- cytotox_df %>% filter(!is.na(value))

#Annotate the drug names
Drug.annotation <- read.delim("V:/37 Alexander H/0_Publication/Source data/Library source data/Drug annotation.txt")
Drugs <- Drug.annotation %>% 
  rename(well=Plate.Number...Position.Number) %>% 
  rename(plate=Plate) %>% 
  mutate(well=str_sub(well, start = 3), well=str_replace(well, "A0", "A"), well=str_replace(well, "B0", "B"), well=str_replace(well, "C0", "C"), well=str_replace(well, "D0", "D"), well=str_replace(well, "E0", "E"), well=str_replace(well, "F0", "F"), well=str_replace(well, "G0", "G"), well=str_replace(well, "H0", "H")) %>% 
  mutate(plate=as.character(plate))

cytotox_merged <- left_join(cytotox_df, Drugs)

#Annotate DMSO control
cytotox_merged  <- cytotox_merged  %>%
  mutate(is_ctrl_neg=case_when(
    (virus == "Cytotox_48h" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) ~TRUE,
    TRUE ~ FALSE))

cytotox_merged$Drug_ID[cytotox_merged$is_ctrl_neg] <- "neg_ctr"

#Remove NAs (H2O2 treated wells and non-treated corner wells)
cytotox_merged <- cytotox_merged %>% 
  drop_na(Drug_ID)

#Setting a cytotox threshold as a mean of four-times NTC
mean_cytotox <- 4*mean(cytotox_merged$value[cytotox_merged$is_ctrl_neg==T])

#Calculate the Cytotox value per drug (average both replicates)
cytotox_merged_mean <- cytotox_merged %>%
  group_by(Drug_ID) %>%
  mutate(meanDrug = mean(value)) %>% 
  ungroup()

#Apply cytotox threshold 
cytotox_merged_mean <- cytotox_merged_mean %>% 
  mutate(Threshold = mean_cytotox) %>% 
  mutate(Difference = meanDrug - Threshold) %>% 
  mutate(Cytotox = ifelse(Difference < 0, FALSE, TRUE)) 

cytotox_merged_mean_unique <- cytotox_merged_mean[!duplicated(cytotox_merged_mean$Drug_ID),] 

#Export cytotox data for Source data
write_tsv(cytotox_merged_mean_unique, "20260125_Cytotox_first screen.tsv")



#####Visualize cytotox data distrubution (Methylene blue excluded due to very high autofluoresence) 
#Removal of MethyleneBlue due to high autofluoresence 
cytotox_merged_log <- cytotox_merged_mean_unique %>% 
  mutate(log2_meanDrug=log2(meanDrug)) %>% 
  filter(Chemical.name != "Methylene blue")


#Create a violin plot 
violin_plot <- ggplot(cytotox_merged_log, aes(x = virus, y = log2_meanDrug)) +
  geom_violin(fill = "#FFFFE5", color = "black", linewidth = 0.4) +
  geom_hline(yintercept = log2(mean_cytotox), linetype = "dashed", color = "black", linewidth = 0.4) +
  labs(x = "",
       y = expression("log"[2]*"(Cytotoxicity value)")) +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size = 9, color = "black")
  )+
  theme(legend.position = "none")

print(violin_plot)
#Save as PDF
ggsave("20260330_1st_screen_cytotox_violin_plot.pdf", 
       plot = violin_plot,
       device = "pdf",
       width = 4,    
       height = 6,     
       units = "cm")
### Cytotox end

#=================================================================================
# ------ Library characterization---------

#Load Library documentation
Prestwick.Chemical.Library_Ver20 <- read.csv("V:/37 Alexander H/0_Publication/Source data/Library source data/Prestwick Chemical Library_Ver20.csv", sep=";", comment.char="#")
Selleck_Highly.Selective.Inhibitor.Library.96.well <- Selleck_Highly.Selective.Inhibitor.Library.96.well <- read.csv("V:/37 Alexander H/0_Publication/Source data/Library source data/Selleck_Highly-Selective-Inhibitor-Library-96-well.csv", sep=";")

#Check drug overlap by CAS-Number
#CAS_Prestwick library
Target_count_Prestwick <- Prestwick.Chemical.Library_Ver20 %>% 
  rename(ChemName = Chemical.name) %>% 
  rename(CAS_number = CAS.number) %>% 
  distinct(CAS_number) %>% 
  pull(CAS_number)

#CAS_Selleck library
Target_Count_Selleck <- Selleck_Highly.Selective.Inhibitor.Library.96.well %>% 
  rename(ChemName = Name) %>% 
  rename(CAS_number = CAS.Number) %>%
  distinct(CAS_number) %>% 
  pull(CAS_number)

#Count shared drugs
shared_Targets <- intersect(Target_count_Prestwick, Target_Count_Selleck)
Count_shared <- length(shared_Targets)

#Count Prestwick only drugs
Prestwick_only <- setdiff(Target_count_Prestwick, Target_Count_Selleck)
count_Prestwick_only <- length(Prestwick_only)

#Count Selleck only drugs
Selleck_only<- setdiff(Target_Count_Selleck, Target_count_Prestwick)
count_Selleck_only <- length(Selleck_only)

#Print numbers
Prestwick_label <- paste0("Prestwick only: ", count_Prestwick_only)
Selleck_label <- paste0("Selleck only: ", count_Selleck_only)
shared_label <- paste0("Shared: ", Count_shared)

#Save as PDF
pdf("Venn_Diagram_Target_Count.pdf", width = 3.5, height = 3)
grid.draw(venn.diagram(
  x = list(Target_count_Prestwick, Target_Count_Selleck),
  category.names = c("Prestwick targets", "Selleck targets"),
  filename = NULL,
  output = TRUE,
  lwd = 0.4,
  lty = "solid",
  fill = c("darkgrey", "white"),
  alpha = 0.5,
  cex = 0.9,
  fontface = "plain",
  fontfamily = "sans",
  cat.cex = 1.0,
  cat.fontface = "bold",
  cat.fontfamily = "sans",
  cat.col = "black",
  background = "white",
  
  margin = 0.1
))
dev.off()

print(Target_overlap)

#------- End of library characterization ------


#=======================================================
### ------------- Start virus drug screen analysis -----------
#=======================================================

source('./src/read_files.R')
data_path <- 'V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Incucyte_raw'

# Load virus datasets (SFV plate 22, 23, 25 and YFV plate 22 were removed manually due to pipetting mistakes prior to this analysis)
all_viruses_raw_df <- tibble()
viruses <- c( "RVFV", "IAV", "YFV", "VSV", "SFV", "VACV", "HSV")
for (virus in viruses) {
  virus_df <- read_virus_plate.f(virus,data_path )
  all_viruses_raw_df <-rbind(all_viruses_raw_df,virus_df) 
  
}

#Remove control plates:
all_viruses_df <- all_viruses_raw_df %>% 
  filter(!plate == "CTRL")

#Remove NAs (P17A8 + P8F2, both drugs are cytotoxic, are filtered out before analysis starts)
all_viruses_df <- all_viruses_df %>% filter(!is.na(value))

#safe tsv of the entire screening data for manuscript's source data
write_tsv(all_viruses_df, "Incucyte_raw_data_1stscreen_allViruses.tsv")

#Annotation of the NTC (SFV: first three plates had switched controls)
all_viruses_df  <- all_viruses_df  %>%
  mutate(is_ctrl_neg=case_when(
    (virus == "RVFV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus == "IAV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus == "HSV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus == "VSV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus =="YFV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus == "VACV" & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) |
      (virus == "SFV" & plate %in% c(1,2,3) & round == 1 & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus == "SFV" & !(plate %in% c(1,2,3) & round == 1) & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) ~ TRUE,
    TRUE ~ FALSE))

#Annotation of the antiviral control
#Filter RVFV Plate 6 E1 out since it wasn't treated with IFN
all_viruses_df <- all_viruses_df %>% 
  filter(!(virus == "RVFV" & plate == 6 & well == "E1"))

all_viruses_df  <- all_viruses_df  %>%
  mutate(is_ctrl_pos=case_when(
    (virus == "RVFV" & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) |
      (virus == "IAV" & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) |
      (virus == "HSV" & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) |
      (virus == "VSV" & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) |
      (virus =="YFV" & well %in% c('E1', 'F1', 'G1', 'E12', 'F12', 'G12')) |
      (virus == "VACV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) |
      (virus == "SFV" & well %in% c('B1', 'C1', 'D1', 'B12', 'C12', 'D12')) ~TRUE,
    TRUE ~ FALSE))

#Add unifected wells   
all_viruses_df  <- all_viruses_df  %>%
  mutate(uninfected=case_when(
    (virus == "RVFV" & well %in% c('A1', 'A12', 'H1', 'H12')) |
      (virus == "IAV" & well %in% c('A1', 'A12', 'H1', 'H12')) |
      (virus == "HSV" & well %in% c('A1', 'A12', 'H1', 'H12')) |
      (virus == "VSV" & well %in% c('A1', 'A12', 'H1', 'H12')) |
      (virus =="YFV" & well %in% c('A1', 'A12', 'H1', 'H12')) ~TRUE,
    (virus == "VACV" & well %in% c('A1', 'A12', 'H1', 'H12')) |
      (virus == "SFV" & well %in% c('A1', 'A12', 'H1', 'H12')) ~TRUE,
    TRUE ~ FALSE))

#Removal of strong outlier 
Virus_Drugs_merged <- left_join(all_viruses_df, Drugs) %>% 
  mutate(round=factor(round)) %>% 
  filter((virus == "HSV" & value <150)|(virus == "IAV" & value < 10)|(virus == "RVFV" & value <15 )| (virus == "VACV" & value < 200)|(virus == "VSV" & value < 60)|(virus == "YFV" & value < 10)|(virus == "SFV" & value < 1000)) 

#Calculating the dynamic range for every plate (Z-factor) 
Z_Factor_df <- Virus_Drugs_merged %>% 
  group_by(virus, round, plate) %>% 
  summarise(
    mean_neg = mean(value[is_ctrl_neg == T], na.rm = T),
    sd_neg = sd(value[is_ctrl_neg == T], na.rm = T),
    mean_pos = mean(value[uninfected == T], na.rm = T),
    sd_pos = sd(value[uninfected == T], na.rm = T),
    z_factor = ifelse(
      (sd_neg + sd_pos) == 0 | abs(mean_pos - mean_neg) == 0,
      NA,
      1-(3*(sd_neg + sd_pos)) / abs(mean_pos - mean_neg)
    )
  ) %>% ungroup()

#Save for source data
write_csv(Z_Factor_df, "Z-factor_eacPlate_eachVirus.csv") 

#Average z-Factor
df_z_factor_avg <- Z_Factor_df %>% 
  group_by(virus, plate) %>% 
  summarise(
    mean_z_factor = mean(z_factor),
  ) %>% 
  ungroup()
write_csv(df_z_factor_avg, "Mean_Z-factor_eacPlate_eachVirus.csv") 


#==========================================================
#Stop QC pipeline/Continue with screen analysis
#==========================================================

#Merge infection and cytotox data, filter out toxic compounds
Virus_Drugs_merged$Drug_ID <- sapply(Virus_Drugs_merged$Drug_ID, as.character) 

Virus_Drugs_merged_cyto <- Virus_Drugs_merged %>% 
  left_join(cytotox_merged_log %>% select(Drug_ID, Cytotox), by = c("Drug_ID"))

# Manual removal of green autofluorescent drugs (selection criteria: strong green signal (approx.30-100-times higher than the average plate signal) in cytotox screen + all cells have to have green signal) 
Virus_Drugs_merged_autofl_out <- Virus_Drugs_merged_cyto %>% 
  filter(!(Chemical.name == "Dithiazanine iodide"| Chemical.name =="Methylene blue"|Chemical.name == "Merbromin disodium salt"|Chemical.name == "Riboflavine"|Chemical.name == "Dipyridamole"|Chemical.name == "Anthralin"|Chemical.name == "Bisindolylmaleimide I (GF109203X)"| Chemical.name == "Lomefloxacin hydrochloride"| Chemical.name == "Reserpine"))

#Check for missing cytotox values 
Virus_Drugs_merged_cyto_check <- Virus_Drugs_merged_autofl_out %>% 
  filter(is.na(Cytotox) | Cytotox == "") 

#Remove cytotoxic compounds from further analysis
Virus_Drugs_merged_cyto_out <- Virus_Drugs_merged_autofl_out %>% 
  filter(Cytotox == F )


### ------ Hit definition pipeline ------

#Removal of VSV replicate 2 due to negative Z-Factor
Virus_Drugs_merged_cyto_out <- Virus_Drugs_merged_cyto_out %>% 
  filter(! (virus == "VSV" & round == 2))
  
#===============================================  
##Data Normalization pipeline start
#===============================================

#Data prep
z_score_df_prep<- Virus_Drugs_merged_cyto_out  %>% 
  mutate(value = ifelse(value == 0.0000000000, 0.00001, value)) %>% #no value 0.0 but increases robustness
  mutate(log2_value=log2(value)) %>% 
  mutate(round=factor(round)) 

#Check data distribution (internal QC only, no plotting)
ggplot() +
  geom_density(data=z_score_df_prep, aes(x=log2_value, color=round)) + 
  theme_bw()

#Normalization 
z_score_df_Norm_V <- z_score_df_prep %>%
  group_by(virus, round, well) %>% do({
    temp <- .
    temp$log2_value = temp$log2_value - mean(temp$log2_value, na.rm=T)
    as_tibble(temp)
  }) %>% ungroup()  %>%group_by(virus, round, plate) %>% do({
    temp <- .
    temp$log2_value = temp$log2_value - mean(temp$log2_value, na.rm=T)
    as_tibble(temp)
  }) %>% ungroup()

#Check normalization (for internal QC, not plotted in the manuscript)
ggplot() +
  geom_density(data=z_score_df_Norm_V, aes(x=log2_value, color=round)) +
  theme_bw()
#=============================================================================

#Z-scoring 
z_score_df_Normalized_final_V <- z_score_df_Norm_V %>% 
  group_by(virus, round) %>% 
  mutate(z_score = scale(log2_value)) %>% 
  ungroup()
#Average the two replicates
z_score_df_Normalized_final <- z_score_df_Normalized_final_V %>% 
  group_by(virus, Drug_ID, Chemical.name) %>% 
  summarise(meanDrug_z_score = mean(z_score)) %>% 
  ungroup()

#Save drugs in csv for circular heatmap, Target graph etc
write.csv(z_score_df_Normalized_final, "20260125_drug_zscore_AH_autofl_VSV_SFV_YFV_removed.csv", row.names= FALSE)
#=================Durg screen analysis end============================================================

#==============================================================================
#Plotting Fig. 1C-F
#==============================================================================

#Color palette
colors_proviral <- c("#6B3A20","#A85530","#CC7A4A","#E09B6A","#EDB98E","#F2D1B0","#F7E8D2")
colors_antiviral <- c("#0F3F3C", "#205E5A", "#347D78", "#4A9E97", "#72BDB6", "#AADBD5", "#D8EDEA" )
colors_mix <- c("#347D78", "#CC7A4A" )

#Prepare data for antiviral plot (antiviral hit == z-score <=-1)
z_score_df_antiviral_V <- z_score_df_Normalized_final %>% 
  filter(meanDrug_z_score <= -1) %>% 
  group_by(virus) %>% 
  summarise(count = n()) %>% 
  ungroup() 

#Prepare data for proviral plot (proviral hit == z-score >=1)
z_score_df_proviral_V <- z_score_df_Normalized_final %>% 
  filter(meanDrug_z_score >= 1) %>% 
  group_by(virus) %>% 
  summarise(count = n()) %>% 
  ungroup() 

#Pro-and antiviral drugs in one barplot 
virus_order <- c("HSV", "VACV", "IAV",  "RVFV", "VSV", "SFV", "YFV")

#Calculation of the proviral bars for each virus
z_score_df_proviral_V <- z_score_df_proviral_V %>% 
  mutate(virus = factor (virus, levels = virus_order),
         count = -count)

#Calculation of the antiviral bars for each virus
z_score_df_antiviral_V <- z_score_df_antiviral_V %>% 
  mutate(virus = factor (virus, levels = virus_order))

#Bind anti- and proviral
z_score_hits_combined <- bind_rows(
  z_score_df_proviral_V %>% mutate(type = "proviral"),
  z_score_df_antiviral_V %>% mutate(type = "antiviral")
)

#Plot anti- and proviral hits in one barplot (Fig. 1C)
ggplot(z_score_hits_combined, aes (x = virus, y = count, fill = type)) +
  geom_bar(stat = "identity", position = "identity")+
  labs(title = "",
       x = "",
       y = "No. of drugs")+
  scale_fill_manual(values = colors_mix)+
  geom_hline(yintercept = 0, linewidth = 0.4, color = "black") +
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size = 9, color = "black")
  )+
  theme(legend.position = "none")

ggsave("20260326_ProAnti_Barplot_-1.pdf", 
       width = 6,    
       height = 8,    
       units = "cm")

#=========================
#z-score distribution plot (Fig. 1F)
#===========================
#Data prep
z_score_df_final_rank <- z_score_df_Normalized_final%>% 
  arrange(desc(meanDrug_z_score)) 

#Highlight compounds of interest (compounds followed up in the 2nd screen and the strongest hits of the respective virus)
#Highlight Broad acting compounds
highlight_BSA <- c("Salinomycin sodium", "Nelfinavir mesylate", "Fendiline hydrochloride", "(Z,E) Clomiphene citrate", "Clemastine fumarate", "Sertraline")

#Highlight HSV-1-specific
highlight_HSV1 <- c("LY2090314", "Acyclovir", "Valganciclovir hydrochloride", "Ganciclovir")

#Highlight IAV-specific
highlight_IAV <- c("Adamantamine fumarate", "Rimantadine hydrochloride", "Penbutolol sulfate", "Benzydamine hydrochloride", "Mebhydroline 1,5-naphtalenedisulfonate", "Monensin sodium salt")

#Highlight strongest antiviral VACV drugs
highlight_VACV <- c("H3B-6527", "Deferoxamine mesylate")

#Highlight strongest antiviral RVFV drugs
highlight_RVFV <- c("Monensin sodium salt")

#Highlight strongest antiviral VSV drugs
highlight_VSV <- c("Avermectin B1")

#Highlight strongest antiviral SFV drugs
highlight_SFV <- c("Monensin sodium salt", "JNJ-1661010")

#Highlight strongest antiviral YFV drugs
highlight_YFV <- c("Avermectin B1", "Paliperidone")

#Adding a highlight column and order the viruses 
z_score_df_final_rank_highlights <- z_score_df_final_rank %>%
  mutate(virus = factor(virus, levels = c("HSV", "VACV", "IAV", "RVFV", "VSV", "SFV", "YFV")),
         highlight = case_when(
    Chemical.name %in% highlight_BSA ~ Chemical.name,
    Chemical.name %in% highlight_HSV1 & virus == "HSV" ~ Chemical.name,
    Chemical.name %in% highlight_IAV & virus == "IAV" ~ Chemical.name,
    Chemical.name %in% highlight_VACV & virus == "VACV" ~ Chemical.name,
    Chemical.name %in% highlight_RVFV & virus == "RVFV" ~ Chemical.name,
    Chemical.name %in% highlight_VSV & virus == "VSV" ~ Chemical.name,
    Chemical.name %in% highlight_SFV & virus == "SFV" ~ Chemical.name,
    Chemical.name %in% highlight_YFV & virus == "YFV" ~ Chemical.name,
    TRUE ~ NA_character_
  ))

#Colors for Violin plot
Violin_colors <- c("#FFFFE5")

# Violin plot of drugs/virus
ggplot(z_score_df_final_rank_highlights, aes(x = virus, y = meanDrug_z_score, fill = virus)) +
  geom_violin(trim = F, fill = Violin_colors) +
  geom_point(data = filter(z_score_df_final_rank_highlights, !is.na(highlight)),
             color = "black", size = 1, alpha = 0.8) +
  geom_text_repel(data = filter(z_score_df_final_rank_highlights, !is.na(highlight)),
                  aes(label = Chemical.name), color = "black",
                  size = 2, fontface = "bold", segment.color = "black",
                  nudge_x = 0.5,          
                  direction = "y",
                  xlim = c(NA, Inf),
                  segment.size = 0.3, max.overlaps = 30) +
  geom_boxplot(width = 0.1, fill = "white") +
  geom_hline(yintercept = 1, linetype ="dashed", color = "#CC7A4A", linewidth = 0.3)+
  geom_hline(yintercept = -1, linetype ="dashed", color = "#347D78", linewidth = 0.3)+
  labs(x="", y ="Z-score")+  
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size = 9, color = "black")
  )+
  theme(legend.position = "none")
  

ggsave("20260511_Violin_z-score_distribution.pdf", 
       width = 20,    
       height = 8,    
       units = "cm")

#Create stacked barplot to show how many drugs are specific/pan-antiviral (Fig.1 D&E)

#Barplot Frequency antiviral/Filter for z-score -1 (Fig.1D) 
targets_antiviral <- z_score_df_Normalized_final %>% 
  filter(meanDrug_z_score <= -1)

#ANTIVIRAL stacked barplot: Count specific antiviral drugs, drugs antiviral against 2 viruses etc.
targets_counts <- targets_antiviral %>% 
  count(Chemical.name, name = "Frequency")

targets_counts_overview <- targets_counts %>% 
  count(Frequency, name ="NoOfDrugs")

targets_counts_overview$Frequency <- as.factor(targets_counts_overview$Frequency) %>% 
  fct_rev()

#Stacked barplot antiviral
ggplot(targets_counts_overview, aes(x = "", y = NoOfDrugs, fill = Frequency)) +
  geom_col(width=0.5) +
  geom_text(aes(label = NoOfDrugs), 
            position = position_stack(vjust = 0.5),
            size = 3,
            color = "black") +
  labs(
    title = "",
    x="",
    y = "No of drugs"
  ) +
  scale_fill_manual(values= colors_antiviral) +
  
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8),
    legend.key       = element_rect(fill = "white"),
    legend.position  = "right",
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size = 9, color = "black")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0,350), breaks = seq(0,350, by = 50))

ggsave("20260330_stacked_Antiviral_-1.pdf", 
       width = 5,    
       height = 8,    
       units = "cm")

#Barplot Frequency proviral/Filter for z-score +1 (Fig.1E)
targets_proviral <- z_score_df_Normalized_final %>% 
  filter(meanDrug_z_score >= 1)

#PROVIRAL: Count specific proviral drugs, drugs proviral against 2 viruses etc.
targets_counts_proviral <- targets_proviral %>% 
  count(Chemical.name, name = "Frequency")

targets_counts_overview_proviral <- targets_counts_proviral %>% 
  count(Frequency, name ="NoOfDrugs")

targets_counts_overview_proviral$Frequency <- as.factor(targets_counts_overview_proviral$Frequency) %>% 
  fct_rev()

#Stacked barplot proviral
ggplot(targets_counts_overview_proviral, aes(x = "", y = NoOfDrugs, fill = Frequency)) +
  geom_col(width=0.5) +
  geom_text(aes(label = NoOfDrugs), 
            position = position_stack(vjust = 0.5),
            size = 3,
            color = "black") +
  labs(
    title = "",
    x="",
    y = "No of drugs"
  ) +
  scale_fill_manual(values= colors_proviral) +
  
  theme_bw(base_size = 10, base_family = "sans") +
  theme(
    axis.text        = element_text(size = 9, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 10, color = "black", face = "bold"),
    
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    axis.line = element_line(linewidth = 0.4, color = "black"),
    
    panel.border     = element_blank(),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8),
    legend.key       = element_rect(fill = "white"),
    legend.position  = "right",
    
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text = element_text(size = 9, color = "black")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0,350), breaks = seq(0,350, by = 50))


ggsave("20260330_stacked_proviral_-1.pdf", 
       width = 5,    
       height = 8,    
       units = "cm")
