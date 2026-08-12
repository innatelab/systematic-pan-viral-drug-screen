# =============================================================================
#Testing MOI and timepoint for viruses used in the screen (Lineplots)
#Experiments and Analysis done by AH (Claude Sonnett v4.5 was used for solving errors, streamlining processes such as consistent aesthetics)
#==============================================================================
library(tidyverse)
library(dplyr)
library(ggrepel)

#Fig. S1A
#Load data
HSV_YFV_GFPInt_RFPInt <- read.delim2("V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Determine MOI and measurement timepoint for screen/HSV_YFV_GFPInt_RFPInt.txt")
IAV_RVFV_GFPInt_RFPInt <- read.delim2("V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Determine MOI and measurement timepoint for screen/IAV_RVFV_GFPInt_RFPInt.txt")
SFV_RedInt_GFPInt <- read.delim2("V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Determine MOI and measurement timepoint for screen/SFV_RedInt_GFPInt.txt")
VACV_GFPInt_RFPInt_forR <- read.delim2("V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Determine MOI and measurement timepoint for screen/VACV_GFPInt_RFPInt_forR.txt")
VSV_GFPInt_RFPInt_forPAPER <- read.delim2("V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Determine MOI and measurement timepoint for screen/VSV_GFPInt_RFPInt_forPAPER.txt")

# Merge all dataframes
merged_data <- bind_rows(HSV_YFV_GFPInt_RFPInt, IAV_RVFV_GFPInt_RFPInt, SFV_RedInt_GFPInt, VACV_GFPInt_RFPInt_forR, VSV_GFPInt_RFPInt_forPAPER)  

# Bring to long format
virus_data <- merged_data %>%
  select(Elapsed, matches("^.+\\..+\\..+$")) %>%
  pivot_longer(cols = -Elapsed, 
               names_to = "Virus_MOI", 
               values_to = "Value") %>% 
  drop_na()

# Split the virus_MOI column
virus_data <- virus_data %>%
  separate(Virus_MOI, into = c("Virus", "Number", "MOI", "Extra"), 
           sep = "\\.", remove = FALSE, fill = "right") %>%
  filter(is.na(Extra)) %>%
  select(-Extra)

#Highlight chosen concentration for each virus
highlight_concentration <- data.frame(
  Virus = c("SFV", "VACV", "VSV", "YFV", 
                "HSV", "IAV", "RVFV"),
  highlight_MOI = c("1", "0_01", "0_033", "0_1", 
                     "0_1", "0_1", "1"))

highlight_timepoint <- data.frame(
  Virus = c("SFV", "VACV", "VSV", "YFV", 
            "HSV", "IAV", "RVFV"),
  timepoint = c(33, 45, 21, 48, 48, 24, 20)  
)

# Add a highlight column
virus_data_highlighted <- virus_data %>%
  filter(Elapsed <=72) %>% 
  left_join(highlight_concentration, by = "Virus") %>%
  mutate(
    is_highlight = (Number == highlight_MOI),
    size_value = ifelse(is_highlight, 0.8, 0.4)
  )

#Colors 
MOI_colors <- c("0_001" = "#E8E0D5", "0_01" = "#C9BFAF", "0_0033" = "#C9BFAF", "0_05" = "#A89E8E",
                "0_1" = "#837870", "0_033" = "#837870", "1" = "#5E5450", "0_33" = "#5E5450", "2" = "#3C3330", "0_67" ="#3C3330",
                "5" = "#1C1512")

# Create plots for each virus
# Define unique viruses
viruses <- unique(virus_data_highlighted$Virus)

# One plot per virus
for (virus in viruses) {
  
  df_virus <- filter(virus_data_highlighted, Virus == virus)
  highlight_virus <- filter(highlight_timepoint, Virus == virus)
  
  p <- ggplot(df_virus, aes(x = Elapsed, y = Value, 
                            color = Number, group = Number)) +
    geom_line(aes(linewidth = size_value)) +
    geom_vline(data = highlight_virus, aes(xintercept = timepoint), 
               linetype = "dashed", color = "black", linewidth = 0.4) +
    scale_color_manual(values = MOI_colors) +
    scale_linewidth_identity() +
    labs(x = "hours post infection",
         y = "GFP/RFP",
         title = virus,
         color = "MOI") +
    guides(
      color = guide_legend(override.aes = list(linewidth = 0.6, size = 1.5))
    ) +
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
    )
  
  filename <- paste0("MOI_Time", gsub("[^a-zA-Z0-9]", "_", virus), ".pdf")
  
  ggsave(filename, plot = p, width = 5, height = 4, units = "cm")
}


#===========================================================
#####Plot IFN (Fig. S1B&C)
#Load data
IFN_testing <- read.csv2("V:/37 Alexander H/0_Publication/Source data/Fig1&FigS1/Antiviral testing/IFN_testing_forR_forPAPER.csv")

#Remove Timestamp
IFN_testing$Date.Time <- NULL

#Long format
IFN_long <- IFN_testing %>%
  pivot_longer(cols = -c(Elapsed, Virus), 
               names_to = "Drug_conc", 
               values_to = "Value")


#Split the IFN conc column
IFN_long_concNumber <- IFN_long %>%
  separate(Drug_conc, into = c("Drug", "Number", "Unit"), 
           sep = "\\.", remove = FALSE, fill = "right") %>% 
  drop_na()

# Colors
IFN_colors <- c("0" = "black", "1" = "#E8E0D5", "10" = "#C9BFAF",
                "100" = "#A89E8E", "500" = "#837870", "1000" = "#5E5450")

Bafilomycin_colors <- c("0" = "black", "0_1" = "#C9BFAF","1" = "#5E5450")
  
IFN_long_concNumber_woVACV <- IFN_long_concNumber %>% 
  filter(Virus != "VACV")

#Prepare dataframe for plotting one-by-one
viruses <- unique(IFN_long_concNumber_woVACV$Virus)
plot_single_virus <- function(virus_name) {
  df_sub <- IFN_long_concNumber[IFN_long_concNumber$Virus == virus_name, ]
  ggplot(df_sub, aes(x = Elapsed, y = Value,
                     color = Number, group = Number)) +
    geom_line() +
    scale_color_manual(values = IFN_colors) +
    labs(
      title = "",
      x = "hours post infection",
      y = "GFP/RFP",
      color = "Concentration"
    ) +
    guides(
      color = guide_legend(override.aes = list(linewidth = 0.6, size = 1.5))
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
      
      strip.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
      strip.text       = element_text(size = 9, color = "black"),
    )
}

# Alle Plots speichern
for (v in viruses) {
  p <- plot_single_virus(v)
  
  # Dateiname: Leerzeichen durch Unterstriche ersetzen
  filename <- paste0(gsub(" ", "_", v), ".pdf")
  
  ggsave(
    filename = filename,
    plot     = p,
    width    = 5.5,   
    height   = 4,   
    units    = "cm",
    device   = "pdf"
  )
  
  message("Gespeichert: ", filename)
}


#========================================================================
#Plot VACV (Fig. S1C)
IFN_long_concNumber_VACV <- IFN_long_concNumber %>% 
  filter(Virus == "VACV")

#Plot a line graph
ggplot(IFN_long_concNumber_VACV, aes(x = Elapsed, y = Value, 
                                 color = Number, group = Number)) +
  geom_line()+
  scale_color_manual(values = Bafilomycin_colors) +
  labs(x = "hours post infection",
       y = "GFP/RFP",
       color = "Bafilomycin") +
  guides(
    color = guide_legend(override.aes = list(linewidth = 0.6, size = 1.5)),
  ) +  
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
  )

ggsave("20260512_antiviral_testing_VACV.pdf",
       width = 5.5,    
       height = 4,    
       units = "cm")
