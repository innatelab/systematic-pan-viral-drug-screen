#===============================================================================
#Retrieving drug target information using KEGGrest
#Author: Alexander Henrici, Sabri Hamad
#last change: 20251202 - The script was coded with the assistance of Claude Sonnet (v. 4.5  and v. 4.6). Ai was used to optimize API calls and structuring the data
#===============================================================================

# Libraries
library(tidyverse)
#library(pheatmap)
#library(circlize)
#library(ComplexHeatmap)
#library(ggrepel)
library(KEGGREST)
library(httr)
library(jsonlite)
library(viridis)
library(PubChemR)
#library(UpSetR)

#Load Drugbank information (v. 5.1.13, all external drug links released 2nd Jan 2025) to match KEGGDrugIDs and get Drugbank annotation (not used)
Link_drugbankID_to_LibraryDrugs <- read.csv("./Link_drugbankID_to_LibraryDrugs .csv")

#Loading a modified Drug annoation file (CAS and SMILES were manually added to the Drug annoation file used for Fig. 1 & 2) 
Drug.annotation_wCAS_wSMILES <- read.csv("./Drug annotation_wCAS_wSMILES.csv", sep=";", comment.char="#")

# Join by CAS and name, then merge results
DB_Library_merged <- Drug.annotation_wCAS_wSMILES %>%
  left_join(Link_drugbankID_to_LibraryDrugs, by = c("CAS" = "CAS.Number")) %>%
  left_join(
    Drug.annotation_wCAS_wSMILES %>%
      left_join(Link_drugbankID_to_LibraryDrugs, by = c("Chemical.name" = "Name")) %>%
      select(Drug_ID, DrugBank.ID, KEGG.Compound.ID, KEGG.Drug.ID),
    by = c("Drug_ID", "DrugBank.ID", "KEGG.Compound.ID", "KEGG.Drug.ID")
  )

#### ----- Add KEGG information for missing compounds ----- 
#Prepare df with missing KEGG Drug IDs only

DB_Library_merged_missingKEGG <- DB_Library_merged %>% 
  filter(is.na(KEGG.Drug.ID)| KEGG.Drug.ID =="")


##################################### Import via Drug name directly from KEGG ###############################
# ============================================================
# Search KEGG Drug IDs via Chemical Names 
# ============================================================

name_column <- DB_Library_merged_missingKEGG$Chemical.name
drug_id_column <- DB_Library_merged_missingKEGG$Drug_ID

# Create df for Name and ID
name_data <- data.frame(
  original_index = 1:length(name_column),
  Drug_ID = drug_id_column,
  Chemical_Name = name_column,
  stringsAsFactors = FALSE
)

# Remove rows with missing names (nothing removed but rather to double-check)
name_data <- name_data[!is.na(name_data$Chemical_Name) & name_data$Chemical_Name != "", ]

# Create an Empty df to save KEGG_Drug_ID
results_name <- data.frame(
  original_index = integer(),
  Drug_ID = character(),
  input_name = character(),
  KEGG_Drug_ID = character(),
  output_name = character(),
  stringsAsFactors = FALSE
)

# Loop to get KEGG_IDs
for (i in 1:nrow(name_data)) {
  chem_name <- name_data$Chemical_Name[i]
  drug_id <- name_data$Drug_ID[i]
  original_idx <- name_data$original_index[i]
  output <- tryCatch({
    keggFind(database = 'drug', query = chem_name)
  }, error = function(e) {
    return(NULL)
  })
  if (!is.null(output) && length(output) > 0) {
    kegg_drug_ids <- names(output)
    kegg_drug_names <- as.character(output)
    kegg_drug_ids <- gsub("^dr:", "", kegg_drug_ids)
    temp_df <- data.frame(
      original_index = rep(original_idx, length(kegg_drug_ids)),
      Drug_ID = rep(drug_id, length(kegg_drug_ids)),
      input_name = rep(chem_name, length(kegg_drug_ids)),
      KEGG_Drug_ID = kegg_drug_ids,
      output_name = kegg_drug_names,
      stringsAsFactors = FALSE
    )
    
    # Bind results (add NA of no Drug ID found)
    results_name <- rbind(results_name, temp_df)
  } else {
    temp_df <- data.frame(
      original_index = original_idx,
      Drug_ID = drug_id,
      input_name = chem_name,
      KEGG_Drug_ID = NA,
      output_name = NA,
      stringsAsFactors = FALSE
    )
    results_name <- rbind(results_name, temp_df)
  }
  
  # Print progress every 50 entries
  if (i %% 50 == 0) {
    cat(sprintf("Processed %d/%d chemical names (%.1f%%)\n", 
                i, nrow(name_data), (i/nrow(name_data))*100))
  }
  
  Sys.sleep(0.3)
}
#Filter out results for "4?8C" (real name: 4µ8C, not listed in KEGG database)
results_name <- results_name %>% 
  filter(!input_name == "4?8C")

#How many are still NA?
sum(is.na(results_name$KEGG_Drug_ID))

#Save KEGG IDs in a seperate file to avoid re-running and understand which multiple drug entry will be manually removed later
write.csv(results_name, "20260424_KEGG_IDs_wo_processing.csv", row.names = FALSE)

###########################################################################
# Extract multiple matches for manual review
###########################################################################

# Compounds with multiple KEGG Drug IDs
multiple_matches_table <- results_name[!is.na(results_name$KEGG_Drug_ID), ]
match_counts <- table(multiple_matches_table$Drug_ID)
compounds_with_multiple <- names(match_counts[match_counts > 1])

# Df for multiple matches and sort for review
multiple_matches_df <- results_name[results_name$Drug_ID %in% compounds_with_multiple, ]

multiple_matches_df <- multiple_matches_df[order(multiple_matches_df$Drug_ID), ]

write.csv(multiple_matches_df, "20251203_multiple_matches_manual_review.csv", row.names = FALSE)

length(unique(multiple_matches_df$Drug_ID[!is.na(multiple_matches_df$Drug_ID)]))

###########################################################################
# Extract no KEGG ID found for manual check on website
###########################################################################

KEGG_noID_found <- results_name %>% 
filter(is.na(KEGG_Drug_ID))

# Export to CSV for manual review in Excel
write.csv(KEGG_noID_found, "20260424_KEGG_noID_found.csv", row.names = FALSE)


###########################################################################


#=========================================================================
# Merge manually curated data back to results_name
#=========================================================================

project_root <- if (dir.exists(file.path("data"))) "." else if (dir.exists(file.path("..", "data"))) ".." else "."
data_dir <- file.path(project_root, "data")

#Import manually curated multiple matches and manually added KEGG Drug-ID data
multiple_matches_manual_review <- read.csv(file.path(data_dir, "20260424_multiple_matches_manual_REVIEWED.csv"), sep=";")
KEGG_noID_found_added <- read.csv(file.path(data_dir, "20260424_KEGG_noID_found_SEARCHED.csv"), sep=";")


# Remove multiple matches from original df to add the manually curated one
multiple_match_indices <- unique(results_name$original_index[results_name$Drug_ID %in% compounds_with_multiple])

results_name_clean <- results_name[!(results_name$original_index %in% multiple_match_indices), ]


#Add back the manually curated multiple matches
# Matching 
if (exists("multiple_matches_manual_review")) {
  curated_data <- multiple_matches_manual_review[, c("original_index", "Drug_ID", "input_name", 
                                                     "KEGG_Drug_ID", "output_name")]
  
  results_name_clean <- rbind(results_name_clean, curated_data)
  cat(sprintf("After adding curated multiple matches: %d\n", nrow(results_name_clean)))
}  
if (exists("KEGG_noID_found_added")) {
  results_name_clean <- results_name_clean[!(results_name_clean$original_index %in% 
                                               KEGG_noID_found_added$original_index), ]
  manual_additions <- KEGG_noID_found_added[, c("original_index", "Drug_ID", "input_name", 
                                          "KEGG_Drug_ID", "output_name")]
  
  results_name_clean <- rbind(results_name_clean, manual_additions)
  
  cat(sprintf("After adding manual KEGG IDs: %d\n", nrow(results_name_clean)))
}
#Remark: one drug "lost" because "4?8C" was filtered out 

###########################################################################


#==========================================================================
# Merge results_name back to original DB_Library_merged
#=========================================================================
DB_Library_merged <- DB_Library_merged %>% rename(KEGG_Drug_ID = KEGG.Drug.ID)


# Create a lookup table with Drug_ID and KEGG_Drug_ID
kegg_lookup <- results_name_clean[!is.na(results_name_clean$KEGG_Drug_ID), 
                                  c("Drug_ID", "KEGG_Drug_ID")]

cat(sprintf("Unique compounds with KEGG Drug IDs to merge: %d\n", nrow(kegg_lookup)))

#Merge Original DB_Library_merged with the newly found KEGG Drug IDs on KEGG database
DB_Library_merged_complete <- DB_Library_merged %>%
  left_join(kegg_lookup %>% select(Drug_ID, KEGG_Drug_ID), by = "Drug_ID") %>%
  mutate(KEGG_Drug_ID = ifelse(
    is.na(KEGG_Drug_ID.x) | KEGG_Drug_ID.x == "",
    KEGG_Drug_ID.y,
    KEGG_Drug_ID.x
  )) %>%
  select(-KEGG_Drug_ID.x, -KEGG_Drug_ID.y)

# Summary
cat(sprintf("\n=== Final DB_Library_merged_complete Summary ===\n"))
cat(sprintf("Total rows in DB_Library_merged_complete: %d\n", nrow(DB_Library_merged_complete)))
cat(sprintf("Rows with KEGG Drug IDs: %d\n", sum(!is.na(DB_Library_merged_complete$KEGG_Drug_ID))))
cat(sprintf("Rows without KEGG Drug IDs: %d\n", sum(is.na(DB_Library_merged_complete$KEGG_Drug_ID)))) 


write.csv(DB_Library_merged_complete, "20260427_DB_Library_merged_with_allKEGG.csv", row.names = FALSE)
###########################################################################

#=================================================================================================
####=========== Extract class, pathway and  drug target infromation from KEGG database ===================
#=================================================================================================
# Function to extract CLASS information
extract_class_info <- function(data) {
  if (is.null(data) || length(data) == 0 || all(is.na(data))) {
    return(list(
      CLASS = NA,
      dg_ids = NA,
      CLASS_descriptions = NA
    ))
  }
  
  CLASS <- c()
  dg_ids <- c()
  descriptions <- c()
  pattern <- "(DG\\d+)\\s+(.+)"
  
  for (line in data) {
    line_trimmed <- trimws(line)
    match <- regmatches(line_trimmed, regexec(pattern, line_trimmed))[[1]]
    if (length(match) > 0) {
      dg_ids <- c(dg_ids, match[2])
      descriptions <- c(descriptions, trimws(match[3]))
    } else if (nchar(line_trimmed) > 0) {
      CLASS <- c(CLASS, line_trimmed)
    }
  }
  
  return(list(
    CLASS = paste(CLASS, collapse = "; "),
    dg_ids = paste(dg_ids, collapse = "; "),
    CLASS_descriptions = paste(descriptions, collapse = "; ")
  ))
}

# Function to extract PATHWAY information
extract_pathway_info <- function(data) {
  if (is.null(data) || length(data) == 0 || all(is.na(data))) {
    return(list(
      pathway_hsa_ids = NA,
      pathway_gene_ids = NA,
      PATHWAY_descriptions = NA
    ))
  }
  
  data <- gsub('^"|"$', '', data)
  data <- trimws(data)
  
  pattern <- "(hsa\\d+)\\(([^)]+)\\)\\s+(.+)"
  hsa_ids <- c()
  gene_ids <- c()
  descriptions <- c()
  
  for (line in data) {
    match <- regmatches(line, regexec(pattern, line))[[1]]
    if (length(match) > 0) {
      hsa_ids <- c(hsa_ids, match[2])
      gene_ids <- c(gene_ids, gsub("\\+", ";", match[3]))  
      descriptions <- c(descriptions, trimws(match[4]))
    }
  }
  
  return(list(
    pathway_hsa_ids = paste(hsa_ids, collapse = "; "),
    pathway_gene_ids = paste(gene_ids, collapse = "; "),
    PATHWAY_descriptions = paste(descriptions, collapse = "; ")
  ))
}

# Function to extract TARGET information
extract_target_info <- function(data) {
  if (is.null(data) || length(data) == 0 || all(is.na(data))) {
    return(list(TARGET_descriptions = NA))
  }
  
  data <- gsub('^"|"$', '', data)
  data <- trimws(data)
  
  target_names <- c()
  for (line in data) {
    target_names <- c(target_names, trimws(sub("\\[.*", "", line)))
  }
  
  return(list(TARGET_descriptions = paste(target_names, collapse = "; ")))
}
  
# Function to get CLASS, PATHWAY and TARGET info
query_and_extract_all <- function(drug_id, chemical_name, unique_drug_id) {
  record <- keggGet(drug_id)
  
  class_section <- tryCatch(record[[1]]$CLASS, error = function(e) NA)
  pathway_section <- tryCatch(record[[1]]$TARGET$PATHWAY, error = function(e) NA)
  target_section <- tryCatch(record[[1]]$TARGET$TARGET, error = function(e) NA)
  
  class_info <- extract_class_info(class_section)
  pathway_info <- extract_pathway_info(pathway_section)
  target_info <- extract_target_info(target_section)
  
  return(data.frame(
    Drug_ID = unique_drug_id,
    Chemical_name = chemical_name,        
    KEGG_Drug_ID = drug_id,
    CLASS = class_info$CLASS,             
    dg_ids = class_info$dg_ids,
    CLASS_descriptions = class_info$CLASS_descriptions,
    pathway_hsa_ids = pathway_info$pathway_hsa_ids,   
    pathway_gene_ids = pathway_info$pathway_gene_ids, 
    PATHWAY_descriptions = pathway_info$PATHWAY_descriptions,
    TARGET_descriptions = target_info$TARGET_descriptions,
    stringsAsFactors = FALSE
  ))
}

# Quality control counters
total_drugs <- nrow(DB_Library_merged_complete)
processed_count <- 0
success_count <- 0
failed_count <- 0
skipped_na_count <- 0

results_list <- vector("list", nrow(DB_Library_merged_complete))

for (i in 1:nrow(DB_Library_merged_complete)) {
  drug_id <- DB_Library_merged_complete$KEGG_Drug_ID[i]
  unique_drug_id <- DB_Library_merged_complete$Drug_ID[i]
  chemical_name <- DB_Library_merged_complete$Chemical.name[i]  
  
  if (is.na(drug_id) || drug_id == "") {
    skipped_na_count <- skipped_na_count + 1
    results_list[[i]] <- data.frame(
      Drug_ID = unique_drug_id,
      Chemical_name = chemical_name,       
      KEGG_Drug_ID = NA,
      CLASS = NA,
      dg_ids = NA,
      CLASS_descriptions = NA,
      pathway_hsa_ids = NA,
      pathway_gene_ids = NA,
      PATHWAY_descriptions = NA,
      TARGET_descriptions = NA,
      stringsAsFactors = FALSE
    )
    next
  }
  
  cat("Processing:", drug_id, "(", chemical_name, ") -", i, "of", total_drugs, "\n")
  
  result_df <- tryCatch({
    query_result <- query_and_extract_all(drug_id, chemical_name, unique_drug_id)
    success_count <<- success_count + 1
    query_result
  },
  error = function(e) {
    failed_count <<- failed_count + 1
    warning(paste("Failed to process", drug_id, ":", e$message))
    data.frame(
      Drug_ID = unique_drug_id,
      Chemical_name = chemical_name,
      KEGG_Drug_ID = drug_id,
      CLASS = NA,
      dg_ids = NA,
      CLASS_descriptions = NA,
      pathway_hsa_ids = NA,
      pathway_gene_ids = NA,
      PATHWAY_descriptions = NA,
      TARGET_descriptions = NA,
      stringsAsFactors = FALSE
    )
  })
  
  results_list[[i]] <- result_df
  processed_count <- processed_count + 1
  
  Sys.sleep(1)
  if (i %% 10 == 0) {
    cat("--- Processed", i, "drugs. Pausing for 5 seconds... ---\n")
    Sys.sleep(5)
  }
}

# Combine all results into final dataframe
KEGG_class_pathway_target_library_information <- bind_rows(results_list)

write.csv(KEGG_class_pathway_target_library_information, "20260601_KEGG_annotation_complete.csv", row.names = FALSE)

#Add the z-scores and Vendor's target annotation
drug_zscore <- read.csv(file.path(data_dir, "20260125_drug_zscore_AH_autofl_VSV_SFV_YFV_removed.csv"))

KEGG_annotated_Drugs_z_score <- KEGG_class_pathway_target_library_information %>% 
  left_join(drug_zscore, by = "Drug_ID" ) %>% 
  left_join(DB_Library_merged %>% select(Drug_ID, Vendor_Target = Target.name), by = "Drug_ID") %>% 
  select(-Chemical_name)

#Add is.hit column to seperate background and hits for Enrichment analysis
KEGG_annotated_Drugs_z_score <- KEGG_annotated_Drugs_z_score %>% 
  mutate(is.hit = meanDrug_z_score <= -1)

#Write csv-file with KEGG and Vendor target annotation, as well as z-score information
write.csv(KEGG_annotated_Drugs_z_score,"20260427_zscore_VendorTarget_KEGG_class_pathway_target_library_information_complete.csv", row.names =F)

#######################################################################################
#Library description for Figure 1
length(unique(trimws(unlist(strsplit(KEGG_annotated_Drugs_z_score$CLASS_descriptions, ";")))))
Drug_class_table <-table(KEGG_annotated_Drugs_z_score$CLASS)

length(unique(trimws(unlist(strsplit(KEGG_annotated_Drugs_z_score$PATHWAY_descriptions, ";")))))
Drug_class_table <-table(KEGG_annotated_Drugs_z_score$PATHWAY_descriptions)

length(unique(trimws(unlist(strsplit(KEGG_annotated_Drugs_z_score$TARGET_descriptions, ";")))))
Drug_class_table <-table(KEGG_annotated_Drugs_z_score$TARGET_descriptions)

length(KEGG_annotated_Drugs_z_score$TARGET_descriptions)

length(unique(KEGG_annotated_Drugs_z_score$KEGG_Drug_ID))

# Show summary of extracted data
cat("\n=== DATA SUMMARY ===\n")
cat("Drugs with CLASS info:", sum(!is.na(KEGG_annotated_Drugs_z_score$overall_target)), "\n")
cat("Drugs with PATHWAY info:", sum(!is.na(KEGG_annotated_Drugs_z_score$PATHWAY_descriptions)), "\n")
cat("Drugs with TARGET info:", sum(!is.na(KEGG_annotated_Drugs_z_score$TARGET_descriptions)), "\n")

#### ------End loop ---------

