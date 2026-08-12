#================================================================================
#Generation of an Upset plot of the primary screen results
#Analysis conducted by Alexander Henrici; Interpretation: Alexander Henrici (This code was generated with the help of Claude Sonnet v.4.5; the entire code was carefully checked by the first author)
#================================================================================

#Load library
library(UpSetR)
library(dplyr)
library(tidyverse)

project_root <- if (dir.exists(file.path("data"))) "." else if (dir.exists(file.path("..", "data"))) ".." else "."
data_dir <- file.path(project_root, "data")

#Load z-scoring data
drug_zscore <- read.csv(file.path(data_dir, "20260125_drug_zscore_AH_autofl_VSV_SFV_YFV_removed.csv"))

#Create a Hit column
drug_zscore_hits <- drug_zscore %>% 
  mutate(is.hit = meanDrug_z_score <= -1)

#Filter for hits 
drug_zscore_hits <- drug_zscore_hits %>% 
  filter(is.hit == T)

# Create binary matrix: rows = drugs, columns = viruses
upset_data <- drug_zscore_hits %>%
  select(Drug_ID, virus) %>%
  mutate(value = 1) %>%
  distinct() %>%
  pivot_wider(names_from = virus, values_from = value, values_fill = 0) %>%
  column_to_rownames("Drug_ID")

#Save as PDF
pdf("20260512_all_drugs_antiviral_hits_upset_plot.pdf", width = 6, height = 6, onefile = F)

# Create upset plot
upset(
  upset_data,
  sets = colnames(upset_data),
  keep.order = TRUE,
  order.by = "freq",
  mb.ratio = c(0.6, 0.4),
  main.bar.color = "grey20",
  sets.bar.color = "#56B4E9",
  text.scale = c(1.2, 1.2, 1.0, 1.0, 1.2, 1.0),
  point.size = 2.5,
  line.size = 0.4,
  shade.color = "white",
  mainbar.y.label = "Number of Drugs (Hits)",
  sets.x.label = "Total Hits per Virus",
  )

dev.off()
