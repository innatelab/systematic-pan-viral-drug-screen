#================================================================================
#Analysis of the 2nd screen/Validation of antiviral hits from the primary screen
#Experimentator: Sarah Singer, Alexander Henrici
#Analysis and interpretation conducted by Alexander Henrici (for coding the graph aestethics and fixing errors Sonet v.4.6 was partially used; no analysis was coded by AI, the first author carefully reviewed the code)
#================================================================================

#Load libraries 
library(tidyverse)
library(dplyr)
library(readr)
library(ggrepel)
library(pheatmap)
library(drc)
library(RColorBrewer)

#####=================================================================
#Analyze Cytotox screen data (Fig. S4A) 
#======================================================================

#Load cytotox data
Cytotoxscreen_allReps <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/Cytotox/Cyto_allReps_forPAPER.csv")
#Remove timestamp
Cytotoxscreen_allReps$Date.Time <- NULL

#Bring to long-format
HFF_cytotox <- Cytotoxscreen_allReps %>% 
  pivot_longer(
    cols = -c(Plate, Replicate, Elapsed), 
    names_to = "drug_name",
    values_to = "cytotox_value"
  ) %>% 
  drop_na()

#Normalize to H2O2 control 
HFF_cytotox_normalized <- HFF_cytotox %>% 
  group_by(Elapsed, Plate, Replicate) %>% 
  mutate(normalized_values = cytotox_value/cytotox_value[drug_name == "H2O2"]) %>% 
  ungroup()

#6h after treatment of Rep 1,3 & 4 are merged with Rep2 7h after treatment and will be displayed in the final graph as "6-7h" and 75h after treatment and 75.5h after treatment
HFF_cytotox_normalized$Elapsed[HFF_cytotox_normalized$Elapsed == 7] <- 6
HFF_cytotox_normalized$Elapsed[HFF_cytotox_normalized$Elapsed == 75.5] <- 75
  
#Calculate the mean of all four replicates
HFF_cytotox_mean <- HFF_cytotox_normalized %>% 
  group_by(Elapsed, drug_name) %>% 
  summarise(mean_normalized = mean(normalized_values)) %>% 
  ungroup()

#=========================================
#Plot Cytotox screen
#=========================================
#Filter on Timepoints to display
HFF_cytotox_mean_timepoints <- HFF_cytotox_mean %>% 
  filter(Elapsed %in% c(6, 24, 48))

#Plotting a heatmap to display timecurve
heatmap_data <- HFF_cytotox_mean_timepoints %>% 
  pivot_wider(names_from = Elapsed,
              values_from = mean_normalized)
  
heatmap_matrix <- as.matrix(heatmap_data[, -1])
rownames(heatmap_matrix) <- heatmap_data$drug_name

heatmap_matrix_transposed <- t(heatmap_matrix)

annotation_col <- data.frame(
  drug_name = colnames(heatmap_matrix_transposed),
  row.names = colnames(heatmap_matrix_transposed)
)

first_drugs <- c("H2O2", "DMSO")
other_drugs <- setdiff(colnames(heatmap_matrix_transposed), first_drugs)
drug_order <- c(first_drugs, other_drugs)

heatmap_matrix_transposed <- heatmap_matrix_transposed[,drug_order]
cytotox_heatmap_colors <- colorRampPalette(rev(brewer.pal(11, "BrBG")))(100)

#Write csv for SourceData
write.csv(heatmap_matrix_transposed, "SupplementFigure3A.csv", row.names = F)

breaks <- c(seq(0, 0.2, length.out = 51),
            seq(0.2, 1, length.out = 50)[-1])

cyto_heatmap <- pheatmap(heatmap_matrix_transposed, 
                         cluster_rows = F,
                         cluster_cols = F,
                         angle_col = 315,
                         color = cytotox_heatmap_colors,
                         breaks = breaks,
                         border_color = "black",
                         cellwidth = 12,
                         cellheight = 12,
                         fontsize = 10, 
                         fontsize_row = 9, 
                         fontsize_col = 9, 
                         fontfamily = "sans", 
                         filename = "20260512_Cytotox_heatmap.pdf",
                         width = 8,
                         height = 3
)


#####=================================================================
#End of cytotox analysis
#======================================================================


#===================================================
########### Analyze IAV specific drugs #############
#====================================================
#Load data
IAV_Drugs <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/IAV-specific drugs/IAV_Drugs_forPAPER.csv")
#Remove Timestamp
IAV_Drugs$Date.Time <- NULL

#Add 3h to Elapsed since measurement started 3hpi
IAV_Drugs_hpi_adjusted <- IAV_Drugs %>% 
  mutate(Elapsed = Elapsed + 3)


#Drug order
drug_order_IAV <- c(
  "DMSO",
  "PenbutololSulfate",
  "BenzydamineHCl",
  "MebhydrolinNapadisylate",
  "Benzarone",
  "IFN")

#Select colors
colors <- c("#454B54", "#4682B4", "#4682B4", "#4682B4","#4682B4","#4D908E")

colors_points_errorbar <- c("#2A2F35","#2B506E","#2B506E", "#2B506E", "#2B506E", "#2D5756")

#Bring to long format
IAV_Drugs_long <- IAV_Drugs_hpi_adjusted %>% 
  pivot_longer(cols  = !c(Replicate, Elapsed, Virus),
               names_to = "Drug_names",
               values_to = "Infection_value")

#Split the Drug_Concentration column
IAV_Drugs_long_polished <- IAV_Drugs_long %>% 
  separate(
    col = Drug_names,
    into = c("drug_names", "concentration", "µM"),
    sep = "\\.",
    extra= "merge"  )

#Filter on timepoint and concentration used for plotting (comment: IFN concentration in IAV testing is 100U/ml, 1000 U/ml was only used against HSV-1)
IAV_drugs_against_IAV_long_polished <- IAV_Drugs_long_polished %>%
  filter(Virus == "IAV", (concentration == 10 & Elapsed == 30) |
           (drug_names == "DMSO" & concentration == 1 & Elapsed == 30) |
           (drug_names == "IFN" & concentration == 1000 & Elapsed == 30))

#Bring drugs into desired order
IAV_drugs_against_IAV_long_polished <- IAV_drugs_against_IAV_long_polished %>% mutate(drug_names = factor(drug_names, levels = drug_order_IAV))

#Conduct Dunnet's test
dunnett_test_IAV_specific <- DunnettTest(x = IAV_drugs_against_IAV_long_polished$Infection_value, 
                                          g = IAV_drugs_against_IAV_long_polished$drug_names, 
                                          control = "DMSO")
print(dunnett_test_IAV_specific)

IAV_drugs_against_IAV_averaged <- IAV_drugs_against_IAV_long_polished %>% 
  group_by(drug_names, concentration) %>%
  summarise(
    mean_Infection_value = mean(Infection_value),
    sd_Infection_value = sd(Infection_value)
  )


#Plot IAV specific drugs
ggplot(IAV_drugs_against_IAV_averaged, aes(x = drug_names, y = mean_Infection_value)) +
  geom_bar(aes(fill = drug_names),
           stat = "identity", 
           position = position_dodge(width = 0.9),
           width = 0.7) +
  geom_point(data = IAV_drugs_against_IAV_long_polished, 
             aes(x = drug_names, y = Infection_value, group = concentration, color = drug_names),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(
    data = IAV_drugs_against_IAV_averaged,
    aes(x = drug_names,
        ymin = mean_Infection_value - sd_Infection_value,
        ymax = mean_Infection_value + sd_Infection_value,
        color = drug_names),
    position = position_dodge(width = 0.9),
    width = 0.25, 
    linewidth = 0.4)+
  labs(x = "", y = "GFP/RFP", 
       title = "") +
  custom_theme+
  theme(legend.position = "none")+
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)),limits = c(0, 1.3))+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_points_errorbar)

ggsave("20260512_IAV-specific_drugs_against_IAV.pdf",
       width = 4,
       height = 8,
       units ="cm")

#===========================================================================
#Plot IAV-specific DRC
#===========================================================================
# Remove 30µM conc since conc is mostly cytotoxic, filter on 30h and IAV
IAV_Drugs_long_polished_wo30 <- IAV_Drugs_long_polished %>% 
  filter(concentration != 30)

IAV_Drugs_long_polished_wo30_30h_IAV <- IAV_Drugs_long_polished_wo30 %>% 
  filter(Elapsed == 30 & Virus =="IAV") 



dmso_label <- "DMSO"
# Normalize to NTC
IAV_Drugs_normalized <- IAV_Drugs_long_polished_wo30_30h_IAV %>% 
  group_by(Replicate) %>%
  mutate(
    dmso_mean  = mean(Infection_value[drug_names == dmso_label], na.rm = TRUE),
    Infection_value_norm = Infection_value / dmso_mean * 100
  ) %>%
  ungroup()

# Plotting dose-response curves using 4-parametric log curve fit (LL.4)
fit_data <- IAV_Drugs_normalized %>% 
  filter(drug_names != dmso_label)


# --------------------------------------------------------------
# Fit LL.4 w/EC50, extract curves
# --------------------------------------------------------------
ed_list   <- list()   # EC50
pred_list <- list()   # points for curve

for (dg in drugs) {
  sub <- filter(fit_data, drug_names == dg)
  
  m <- tryCatch(
    drm(Value_norm ~ concentration, data = sub,
        fct = LL.4(names = c("Slope", "Lower", "Upper", "EC50"))),
    error = function(e) { warning("Fit fehlgeschlagen fuer ", dg, ": ", conditionMessage(e)); NULL }
  )
  if (is.null(m)) next
  
  # EC50
  ed <- ED(m, 50, interval = "delta", display = FALSE)
  ed_list[[dg]] <- data.frame(
    drug_names = dg,
    EC50  = ed[1, "Estimate"],
    SE    = ed[1, "Std. Error"],
    CI_lo = ed[1, "Lower"],
    CI_up = ed[1, "Upper"]
  )
  
  # Glatte Kurve ueber ein log-gleichmaessiges Konzentrations-Grid.
  # Die newdata-Spalte muss "concentration" heissen (wie in der Fit-Formel).
  grid <- exp(seq(log(min(sub$concentration)), log(max(sub$concentration)),
                  length.out = 200))
  pr <- predict(m, newdata = data.frame(concentration = grid),
                interval = "confidence")
  pred_list[[dg]] <- data.frame(
    drug_names = dg, concentration = grid,
    fit = pr[, 1], lwr = pr[, 2], upr = pr[, 3]
  )
}

ed_table   <- bind_rows(ed_list)
pred_curve <- bind_rows(pred_list)

cat("\n=== EC50 ===\n")
print(ed_table, row.names = FALSE)

# --------------------------------------------------------------
# Summarise data
# --------------------------------------------------------------
points_summary <- fit_data %>%
  group_by(drug_names, concentration) %>%
  summarise(
    mean_resp = mean(Value_norm, na.rm = TRUE),
    sem       = sd(Value_norm, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  )

# --------------------------------------------------------------
# 4) Plot
# --------------------------------------------------------------
p <- ggplot() +
  # DMSO-Referenz (100 %)
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey60") +
  # Konfidenzband des Fits
  geom_ribbon(data = pred_curve,
              aes(concentration, ymin = lwr, ymax = upr, fill = drug_names),
              alpha = 0.15, colour = NA) +
  # Gefittete Kurve
  geom_line(data = pred_curve,
            aes(concentration, fit, colour = drug_names), linewidth = 0.9) +
  # Messpunkte + Fehlerbalken
  geom_errorbar(data = points_summary,
                aes(concentration, ymin = mean_resp - sem, ymax = mean_resp + sem,
                    colour = drug_names), width = 0.08) +
  geom_point(data = points_summary,
             aes(concentration, mean_resp, colour = drug_names), size = 2.2) +
  scale_x_log10() +
  labs(x = "Konzentration (log)", y = "Antwort (% DMSO-Kontrolle)",
       colour = "Substanz", fill = "Substanz",
       title = "Dose-Response (4PL / LL.4)") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p)






#==========================================================================
#Plot IAV-specific drugs against HSV-1, VSV, RVFV (Fig. 4A)

#Remove Rep3 of VSv due to virus dilution mistake
IAV_Drugs_long_polished_woVSV3 <- IAV_Drugs_long_polished %>% 
  filter(!(Virus == "VSV" & Replicate == 3))

#Remove IAV
IAV_drugs_against_RVFV_VSV_HSV1_long <- IAV_Drugs_long_polished_woVSV3 %>% 
  filter(!(Virus == "IAV"))

IAV_drugs_against_RVFV_VSV_HSV1_long <- IAV_drugs_against_RVFV_VSV_HSV1_long %>% mutate(drug_names = factor(drug_names, levels = drug_order_IAV))

IAV_drugs_against_RVFV_VSV_HSV1_long_10µM <- IAV_drugs_against_RVFV_VSV_HSV1_long %>% 
  filter((concentration == 10) |
           (drug_names == "DMSO" & concentration == 1) |
           (drug_names == "IFN" & concentration == 1000 )) #IFN concentration of RVFV and VSV is 100U/ml but in the df everything is named 1000U/ml

IAV_drugs_against_RVFV_VSV_HSV1_long_10µM_one_timepoint <- IAV_drugs_against_RVFV_VSV_HSV1_long_10µM %>% 
  filter((Virus == "HSV1" & Elapsed == 48) |    #although the peak is 60hpi, everything seems to be dead that that timepoint
           (Virus == "RVFV" & Elapsed == 18) |
           (Virus == "VSV" & Elapsed == 33)
  
  )

#Dunnett_RVFV
IAV_drugs_against_RVFV<- IAV_drugs_against_RVFV_VSV_HSV1_long_10µM_one_timepoint %>% 
  filter(Virus =="RVFV")

dunnett_test_IAV_specific_RVFV <- DunnettTest(x = IAV_drugs_against_RVFV$Infection_value, 
                                             g = IAV_drugs_against_RVFV$drug_names, 
                                             control = "DMSO")
print(dunnett_test_IAV_specific_RVFV)

#Dunett_VSV
IAV_drugs_against_VSV<- IAV_drugs_against_RVFV_VSV_HSV1_long_10µM_one_timepoint %>% 
  filter(Virus =="VSV")

dunnett_test_IAV_specific_VSV <- DunnettTest(x = IAV_drugs_against_VSV$Infection_value, 
                                         g = IAV_drugs_against_VSV$drug_names, 
                                         control = "DMSO")
print(dunnett_test_IAV_specific_VSV)

#Dunett HSv1
IAV_drugs_against_HSV1<- IAV_drugs_against_RVFV_VSV_HSV1_long_10µM_one_timepoint %>% 
  filter(Virus =="HSV1")

dunnett_test_IAV_specific_HSV1 <- DunnettTest(x = IAV_drugs_against_HSV1$Infection_value, 
                                             g = IAV_drugs_against_HSV1$drug_names, 
                                             control = "DMSO")
print(dunnett_test_IAV_specific_HSV1)

#Mean
IAV_drugs_against_RVFV_VSV_HSV1_mean <- IAV_drugs_against_RVFV_VSV_HSV1_long_10µM_one_timepoint %>% 
  group_by(drug_names, Virus) %>%
  summarise(
    mean_Infection_value = mean (Infection_value),
    sd_Infection_value = sd(Infection_value)
  ) %>% 
  ungroup()

IAV_drugs_against_RVFV_mean <- IAV_drugs_against_RVFV_VSV_HSV1_mean %>% 
  filter(Virus == "RVFV")

IAV_drugs_against_VSV_mean <- IAV_drugs_against_RVFV_VSV_HSV1_mean %>% 
  filter(Virus == "VSV")

IAV_drugs_against_HSV1_mean <- IAV_drugs_against_RVFV_VSV_HSV1_mean %>% 
  filter(Virus == "HSV1")

# Barplot, errorbars + points (re-run plot for all three viruses)      
ggplot(IAV_drugs_against_RVFV_mean, aes(x = drug_names, y = mean_Infection_value)) +
  geom_bar(aes(fill = drug_names),
           stat = "identity", 
           position = position_dodge(width = 0.9),
           width = 0.7) +
  geom_point(data = IAV_drugs_against_RVFV, 
             aes(x = drug_names, y = Infection_value, group = concentration, color = drug_names),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
             shape = 16,
             size = 1.2) +
  geom_errorbar(aes(ymin = mean_Infection_value  - sd_Infection_value, ymax = mean_Infection_value  + sd_Infection_value, color = drug_names), 
                position = position_dodge(width = 0.9),
                width = 0.25, 
                linewidth = 0.4)+
  labs(x = "", 
       y = "GFP/RFP", 
       fill = "Virus",
       title = "") +
  custom_theme+
  theme(legend.position = "none")+
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))+
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors_points_errorbar)

ggsave("20260512_IAV-specific_drugs_against_RVFV.pdf",
     width = 4,
     height = 8,
     units ="cm")

#===================================================
########### Analyze HSV-1 specific drugs #############
#====================================================
#Load the raw data (all viruses in one file)
STS_HSV.1_specific_allReps_forPAPER <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/HSV-1 specific drugs/STS_HSV-1_specific_allReps_forPAPER.csv")
STS_HSV.1_specific_allReps_forPAPER$Date.Time <- NULL

#Bring to long format
Specific_HSV1_long <- STS_HSV.1_specific_allReps_forPAPER %>% 
  pivot_longer(cols  = !c(Replicate, Virus, Elapsed),
               names_to = "Drug_names",
               values_to = "Infection_value") %>% 
  drop_na()

#Seperate the condition name by Drug name, drug concentration and unit
Specific_HSV1_long_polished <- Specific_HSV1_long %>% 
  separate(
    col = Drug_names,
    into = c("drug_names", "concentration", "unit"),
    sep = "\\.",
    extra= "merge"  )

#Bring Elapsed to correct time (measurement started 3hpi so 21hpi corresponds to 24hpi)
Specific_HSV1_long_polished <- Specific_HSV1_long_polished %>% 
  mutate(Elpased_adjust = Elapsed + 3)

Specific_HSV1_long_polished$Elapsed <- NULL

#Filter out B-Raf IN 1 (aka BRafIN1) due to its toxicity in the cytotox screen
Specific_HSV1_long_polished <- Specific_HSV1_long_polished %>% 
  filter(!drug_names == "BRafIN1")

#Normalize to NTC (DMSO control)
Specific_HSV1_normalized <- Specific_HSV1_long_polished %>% 
  group_by(Replicate, Virus, Elpased_adjust) %>% 
  mutate(normalized_value = Infection_value  / Infection_value [drug_names == "DMSO"]) %>% 
  ungroup()


#Calculate mean for the three replicates
Specific_HSV1_normalized_mean <- Specific_HSV1_normalized %>% 
  group_by(Elpased_adjust, concentration,  drug_names, Virus) %>% 
  summarise(Mean = mean(normalized_value), SD = sd(normalized_value)) %>% 
  ungroup()

###Prepare data for heatmap plotting
Specific_HSV1_AH_long_polished_normalized <- Specific_HSV1_normalized_mean %>% 
  filter(Elpased_adjust  %in% c(24, 36, 48, 60))

#Rename INF to antiviral controls
Specific_HSV1_AH_long_polished_normalized <- Specific_HSV1_AH_long_polished_normalized %>% 
mutate(
  drug_names = dplyr::recode(drug_names,
                             "IFN" = "Antiviral control"))

#Filter on 10µM and keepInterferon 
Specific_HSV1_AH_long_polished_normalized_10uM <- Specific_HSV1_AH_long_polished_normalized %>%
  filter((concentration == 10) |
           (drug_names == "Antiviral control" ))

#Heatmap colors
palette1 <- c(
  "#0F3F3C","#205E5A","#347D78","#4A9E97","#72BDB6","#AADBD5","#D8EDEA",
  "#FFFFE5",
  "#F7E8D2","#F2D1B0","#EDB98E","#E09B6A","#CC7A4A","#A85530", "#6B3A20"
)

heatmap_colors <- colorRampPalette(palette1)(200)

### Plot per drug
#Plotting a heatmap to display timecurve
Specific_HSV1_10uM_wide_unique_bydrug <- Specific_HSV1_AH_long_polished_normalized_10uM %>%
  arrange(drug_names, Virus) %>%  
  mutate(uniqueName = paste(drug_names, Virus, sep = "_"))

heatmap_matrix_HSV1_bydrug <- Specific_HSV1_10uM_wide_unique_bydrug %>% 
  dplyr::select(uniqueName, Mean, Elpased_adjust) %>% 
  pivot_wider(names_from = Elpased_adjust, values_from = Mean) %>%
  column_to_rownames("uniqueName") %>% 
  as.matrix()

#Everything largly proviral is capped at two in order to properly display the heatmap (proviral compounds will not be taken into account anyway; mention in Subtext of figure what was capped)
heatmap_matrix_HSV1_bydrug[heatmap_matrix_HSV1_bydrug > 2] <- 2

#Adding gaps between the drugs
row_drug_names <- sub("_[^_]+$", "", rownames(heatmap_matrix_HSV1_bydrug))  
gap_positions_drug <- which(diff(as.numeric(factor(row_drug_names))) != 0)

#Plotting heatmap
pheatmap(
  heatmap_matrix_HSV1_bydrug,
  cluster_rows = FALSE,  
  cluster_cols = FALSE, 
  color = heatmap_colors,
  breaks = seq(0,2, length.out = 201),
  gaps_row = gap_positions_drug,
  border_color = "black",           
  cellwidth = 12,                     
  cellheight = 12,                   
  fontsize = 10,                     
  fontsize_row = 9,                 
  fontsize_col = 9,                 
  gaps_width = unit(5, "mm"),
  fontfamily = "sans", 
  filename = "20260504_HSV1_heatmap.pdf",
  width = 6,
  height = 20)

#Plot the two HSV-1 specific drugs (Cyproheptadine and LY2090314) that were tested in a 2nd batch
#Import data
AH_HSV1_specific_allReps_forPAPER <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/HSV-1 specific drugs/AH_HSV1_specific_allReps_forPAPER.csv")

#Remove timestamp
AH_HSV1_specific_allReps_forPAPER$Date.Time <- NULL

#Bring to long format
Specific_HSV1_AH_long <- AH_HSV1_specific_allReps_forPAPER %>% 
  pivot_longer(cols  = !c(Replicate, Elapsed),
               names_to = "Drug_names",
               values_to = "Infection_value") %>% 
  drop_na()

#Seperate the condition name by Drug name, drug concentration and unit
Specific_HSV1_AH_long_polished <- Specific_HSV1_AH_long %>% 
  separate(
    col = Drug_names,
    into = c("drug_names", "concentration", "unit"),
    sep = "\\.",
    extra= "merge"  )

#Bring Elapsed to correct time (measurement started 3hpi so 21hpi corresponds to 24hpi)
Specific_HSV1_AH_long_polished <- Specific_HSV1_AH_long_polished %>% 
  mutate(Elapsed_adjust = Elapsed + 3)

Specific_HSV1_AH_long_polished$Elapsed <- NULL

#Calculate mean for the three replicates
Specific_HSV1_AH_mean <- Specific_HSV1_AH_long_polished %>% 
  group_by(Elapsed_adjust, concentration,  drug_names) %>% 
  summarise(Mean = mean(Infection_value ), SD = sd(Infection_value )) %>% 
  ungroup()

#Prepare data for heatmap plotting: extract necessary timepoints 
Specific_HSV1_AH_mean_timepoints <- Specific_HSV1_AH_mean %>% 
  filter(Elapsed_adjust  %in% c(3:48))

#Filter on 10µM and keepInterferon 
Specific_HSV1_AH_mean_timepoints_10uM <- Specific_HSV1_AH_mean_timepoints %>%
  filter((concentration == 10) |
           (drug_names == "IFN" ))

#Colors for plotting
HSV_specific_colors <- c("DMSO" = "#454B54",
               "Cyprophepta"= "#4682B4",
               "LY2090314"="#4F6D85",
               "IFN"="#4D908E")

# Save csv for Source data
write.csv(Specific_HSV1_AH_mean_timepoints_10uM, "SupFig.3B.csv", row.names = F)

#Plot a line graph               
ggplot(Specific_HSV1_AH_mean_timepoints_10uM, aes(x = Elapsed_adjust, y = Mean, group = drug_names, color = drug_names)) +
  geom_line() +
  geom_errorbar(
    aes(ymin = Mean - SD,
        ymax = Mean + SD,
        color = drug_names),
    position = position_dodge(width = 0.9),
    width = 0.25, 
    linewidth = 0.4
  ) +
  
  labs(
    x = "hpi", y = "GFP/RFP"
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
    legend.position  = "right",
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    strip.text       = element_text(size = 9, color = "black")
  ) +
  scale_color_manual(values = HSV_specific_colors)

ggsave("20260504_HSV1_LY209_Cypro_line.pdf",
       width = 6,
       height = 4,
       units ="cm")

#========================== End HSV-1 specific drugs ======================================================


#========================== Start BSA analysis===================================================
#BSA drugs (Fig.4C)
#================================================================================================
#AllVirus_AllRep_in_one_df_timepoints_manually_adjusted_AdV <- read.csv2("//nas.ads.mwn.de/ge49mif/TUM-PC/Desktop/PhD/Paper/Eigenes paper/Results important for the paper/Fig3 (Validation)/Sarahs stuff/Broad acting drugs (one dose)/csv-files for R/AllVirus_AllRep_in_one_df_timepoints_manually_adjusted_AdV.csv")
BSA_allReps <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/Broad/BSA_allReps_forPAPER.csv")

#Remove Timestaps (Bepridil was measured in another batch)
BSA_allReps$Date.Time <- NULL
BSA_allReps$Date.Time_Bepridil <- NULL

#Bring to long
BSA_all_viruses_long <-  pivot_longer(BSA_allReps,
                                              cols = !c(Elapsed, Replicate, Virus),
                                              names_to = "Condition",
                                              values_to ="values") %>% 
  drop_na()

BSA_all_viruses_polished <- BSA_all_viruses_long %>% 
  separate(
    col = Condition,
    into = c("drug_names", "concentration", "unit"),
    sep = "\\.",
    extra= "merge"  )

#Which drug has to be normalized to which DMSO (Bepridil was tested in another batch with the IAV-specific drugs but is not IAV specific)
DMSO_mapping_BSA <- data.frame(
  drug_names = c("Amoxapine", "AntiviralCTRL", "ClemastineFumarate", "Clomifene", 
                 "FendilineHCl", "Flupentixol", "Hexetidine",  "Nelfinavir",  "Salinomycin", "SertralineHCl","BepridilHCl", "AntiviralCTRLBepridil"),
  ntc_reference = c(rep("DMSO", 10), "DMSOBepridil", "DMSOBepridil")
)


#Extract DMSO values
DMSO_values_BSA <- BSA_all_viruses_polished %>%
  filter(drug_names %in% c("DMSO", "DMSOBepridil")) %>%
  dplyr::select(Elapsed, values, drug_names, Virus, Replicate) %>% 
  rename(ntc_reference = drug_names, ntc_value = values)

#Normalize
BSA_all_viruses_normalized <- BSA_all_viruses_polished %>% 
  filter(!drug_names %in% c("DMSO", "DMSOBepridil")) %>% 
  left_join(DMSO_mapping_BSA, by = "drug_names") %>%
  left_join(DMSO_values_BSA, 
            by = c("ntc_reference", "Elapsed","Virus", "Replicate"), relationship = "many-to-one") %>%
  mutate(normalized_value = values / ntc_value)


#Calculate mean for the three replicates
BSA_all_viruses_normalized_mean <- BSA_all_viruses_normalized %>% 
  group_by(Elapsed, concentration,  drug_names, Virus) %>% 
  summarise(Mean = mean(normalized_value), SD = sd(normalized_value)) %>% 
  ungroup()

BSA_all_viruses_normalized_mean <- BSA_all_viruses_normalized_mean %>% 
  mutate(Elapsed_adjust = Elapsed + 3)

#Prepare df for heatmap (all timepoints are shifted by 3h! 9hpi is 12hpi in reality etc)
BSA_all_viruses_for_Plotting <- BSA_all_viruses_normalized_mean %>% 
  filter(Elapsed_adjust %in% c(12, 24, 36, 48, 60))

#Bring to wide format
BSA_all_viruses_for_Plotting_wide <- BSA_all_viruses_for_Plotting %>% 
  pivot_wider(
    id_cols = c(drug_names, Virus),
    names_from = Elapsed_adjust,
    values_from = Mean)

#Remove antiviral controls
BSA_all_viruses_for_Plotting_wide <- BSA_all_viruses_for_Plotting_wide %>% 
  filter(!drug_names%in% c("AntiviralCTRL", "AntiviralCTRLBepridil"))




### Plot per drug
#Plotting a heatmap to display timecurve
BSA_all_viruses_for_Plotting_wide_unique_bydrug <- BSA_all_viruses_for_Plotting_wide %>%
  arrange(drug_names, Virus) %>%  
  mutate(uniqueName = paste(drug_names, Virus, sep = "_"))

heatmap_matrix_BSA_bydrug <- BSA_all_viruses_for_Plotting_wide_unique_bydrug %>% 
  dplyr::select(-Virus, -drug_names) %>% 
  column_to_rownames("uniqueName") %>% 
  as.matrix()

#Everything largly proviral is capped at two in order to properly display the heatmap (proviral compounds will not be taken into account anyway; mention in Subtext of figure what was capped)
heatmap_matrix_BSA_bydrug[heatmap_matrix_BSA_bydrug > 2] <- 2

#write csv for Source Data
write.csv(heatmap_matrix_BSA_bydrug, "Fig.4C.csv", row.names = T)

#Adding gaps between the viruses
gap_positions_drug <- which(diff(as.numeric(factor(BSA_all_viruses_for_Plotting_wide_unique_bydrug$drug_names))) != 0)

#Plotting heatmap
pheatmap(
  heatmap_matrix_BSA_bydrug,
  cluster_rows = FALSE,  
  cluster_cols = FALSE, 
  color = heatmap_colors,
  breaks = seq(0,2, length.out = 201),
  gaps_row = gap_positions_drug,
  border_color = "black",           
  cellwidth = 12,                     
  cellheight = 12,                   
  fontsize = 10,                     
  fontsize_row = 9,                 
  fontsize_col = 9,                 
  gaps_width = unit(5, "mm"),
  fontfamily = "sans", 
  filename = "20260518_BSA_heatmap.pdf",
  width = 6,
  height = 20)



#===========================================================
#Plot BSA data for SFV and YFV (A549 data)
#==========================================================
SFV_YFV_A549 <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig. 3 & Supplement/Broad/20260518_YFV_SFV_allReps_forPAPER.csv")

SFV_YFV_A549$Date.Time <- NULL

#For 3rd rep, measurement started when infected, for the other two reps: 3h delay
SFV_YFV_A549 <- SFV_YFV_A549 %>% 
  mutate(Elapsed_adjust = ifelse(Replicate %in% c(1, 2), 
                                 Elapsed + 3, 
                                 Elapsed))


SFV_YFV_A549$Elapsed <- NULL

#Bring to long
SFV_YFV_A549_long <-  pivot_longer(SFV_YFV_A549,
                                      cols = !c(Elapsed_adjust, Replicate, Virus),
                                      names_to = "Condition",
                                      values_to ="values") %>% 
  drop_na()

SFV_YFV_A549_long_polished <- SFV_YFV_A549_long %>% 
  separate(
    col = Condition,
    into = c("drug_names", "concentration", "unit"),
    sep = "\\.",
    extra= "merge"  )

#Extract DMSO values
DMSO_values_SFV_YFV <- SFV_YFV_A549_long_polished %>%
  filter(drug_names %in% c("DMSO")) %>%
  dplyr::select(Elapsed_adjust, values, drug_names, Virus, Replicate) %>% 
  rename(ntc_reference = drug_names, ntc_value = values)

DMSO_mapping_SFV_YFV <- data.frame(
  drug_names = c("Amoxapine", "AntiviralCTRL", "ClemastineFumarate", "Clomifene", 
                 "FendilineHCl", "Flupentixol", "Hexetidine",  "Nelfinavir",  "Salinomycin", "Sertraline"),
  ntc_reference = c(rep("DMSO"))
)

#Normalize
SFV_YFV_A549_normalized <- SFV_YFV_A549_long_polished %>% 
  filter(!drug_names %in% c("DMSO")) %>% 
  left_join(DMSO_mapping_SFV_YFV, by = "drug_names") %>%
  left_join(DMSO_values_SFV_YFV, 
            by = c("ntc_reference", "Elapsed_adjust","Virus", "Replicate"), relationship = "many-to-one") %>%
  mutate(normalized_value = values / ntc_value)


#Calculate mean for the three replicates
SFV_YFV_A549_normalized_mean <- SFV_YFV_A549_normalized %>% 
  group_by(Elapsed_adjust,  drug_names, Virus) %>% 
  summarise(Mean = mean(normalized_value), SD = sd(normalized_value)) %>% 
  ungroup()


#Prepare df for heatmap 
SFV_YFV_A549_normalized_mean_for_Plotting <- SFV_YFV_A549_normalized_mean %>% 
  filter(Elapsed_adjust %in% c(24, 36, 42, 48))

#Plotting a heatmap to display timecurve
SFV_YFV_A549_normalized_mean_for_Plotting_wide <- SFV_YFV_A549_normalized_mean_for_Plotting %>% 
  pivot_wider(
    id_cols = c(drug_names, Virus),
    names_from = Elapsed_adjust,
    values_from = Mean)

#Remove antiviral control from plotting
SFV_YFV_A549_normalized_mean_for_Plotting_wide <- SFV_YFV_A549_normalized_mean_for_Plotting_wide %>% 
  filter(!drug_names == "IFN")

SFV_YFV_A549_normalized_mean_for_Plotting_wide_unique <- SFV_YFV_A549_normalized_mean_for_Plotting_wide %>%
  arrange(Virus, drug_names) %>%  
  mutate(Drug_Virus = paste(drug_names, Virus, sep = "_"))

heatmap_matrix_BSA_SFV_YFV <- SFV_YFV_A549_normalized_mean_for_Plotting_wide_unique %>% 
  dplyr::select(-Virus, -drug_names) %>% 
  column_to_rownames("Drug_Virus") %>% 
  as.matrix()

#Everything largly proviral is capped at two in order to properly display the heatmap (proviral compounds will not be taken into account anyway; mention in Subtext of figure what was capped)
heatmap_matrix_BSA_SFV_YFV[heatmap_matrix_BSA_SFV_YFV > 2] <- 2

#Write csv for Source data
write.csv(heatmap_matrix_BSA_SFV_YFV, "SupplementFigure3C.csv", row.names = T)

#Adding gaps between the viruses
gap_positions_drug <- which(diff(as.numeric(factor(SFV_YFV_A549_normalized_mean_for_Plotting_wide_unique$drug_names))) != 0)

#Plot heatmap
pheatmap(
  heatmap_matrix_BSA_SFV_YFV,
  cluster_rows = FALSE,  
  cluster_cols = FALSE, 
  color = heatmap_colors,
  breaks = seq(0,2, length.out = 201),
  gaps_row = gap_positions_drug,
  main = "",
  border_color = "black",           
  cellwidth = 12,                     
  cellheight = 12,                   
  fontsize = 10,                     
  fontsize_row = 9,                 
  fontsize_col = 10,                 
  gaps_width = unit(5, "mm"),
  fontfamily = "sans",
  file = "20260518_BSA_heatmap_SFV_YFV.pdf",
  width = 6,
  height = 20)

