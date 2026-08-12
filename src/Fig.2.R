# 26.01.2026 _AH

# Libraries
library(tidyverse)
library(pheatmap)
library(circlize)
library(ComplexHeatmap)
library(ggrepel)

project_root <- if (dir.exists(file.path("data"))) "." else if (dir.exists(file.path("..", "data"))) ".." else "."
data_dir <- file.path(project_root, "data")

#Load z-scoring and Cytotox data
screen.all <- read.csv(file.path(data_dir, "20260125_drug_zscore_AH_autofl_VSV_SFV_YFV_removed.csv"))

drug_id2drug_name=screen.all %>% select(c(Chemical.name,Drug_ID)) %>% unique()

screen.all=screen.all %>% select(c(Drug_ID, virus,meanDrug_z_score))  %>% rename(meanDrugs=meanDrug_z_score)

screen.all <- screen.all %>%
  group_by(Drug_ID, virus) %>%
  summarise(across(c("meanDrugs"),
                   ~ mean(., na.rm = T),
                   .names = "{.col}")) %>%
  ungroup()
# # Preparing the data for the heatmap (z-score) --> REMOVE?!
# zscore_version <- screen.all %>%
#   select(z_score, virus, Drug_ID) %>%
#   spread(key = virus, value = z_score)
# 
# zscore_version.names <- zscore_version$Drug_ID 
# zscore_version <- as.matrix(zscore_version[,-1])
# rownames(zscore_version) <- zscore_version.names
# zscore_version <- zscore_version[, order(colnames(zscore_version))]
# #zscore_version <- scale(zscore_version)

# Preparing the data for the heatmap (meanDrug)
mean_version <- screen.all %>%
  select(virus, Drug_ID, meanDrugs) %>%
  spread(key = virus, value = meanDrugs)

mean_version.names <- mean_version$Drug_ID
mean_version <- as.matrix(mean_version[,-1])
rownames(mean_version) <- mean_version.names
mean_version <- mean_version[, order(colnames(mean_version))]


ordering <- screen.all %>%  #determine the order based on the mean of the zscore on each condition
  select(virus, Drug_ID, meanDrugs) %>%
  group_by(Drug_ID) %>%
  summarise(Growth = mean(meanDrugs, na.rm = T),
            sd_growth = sd(meanDrugs, na.rm = T)) %>%
  ungroup() %>%
  select(Drug_ID, Growth)

ordering.names <- ordering$Drug_ID
ordering <- as.matrix(ordering[,-1])
rownames(ordering) <- ordering.names

# Plot circular heatmap
temp=c()
temp_growth=c()
temp_cyto=c()

for(i in rownames(ordering)[order(ordering,decreasing=FALSE)][c(1:200)]){ #take the 200 with the best mean of the zscore all virus
  temp<-append(temp,which(rownames(mean_version)==i))
  temp_growth<-append(temp_growth,which(rownames(ordering)==i))
  
}


mean_version.temp=mean_version[c(temp),1:7,drop=FALSE]# only take the 200
mean_version.temp=mean_version.temp[,c(1,5,2,3,6,4,7)] #reorganise the drugnames

to_keep=c("Salinomycin sodium", "Clemastine fumarate",  "Fendiline hydrochloride", "Hexetidine", "Nelfinavir mesylate", "Sertraline",
          "LY2090314", "Acyclovir", "Alverine citrate salt", "Carvedilol", "Ceftibuten", "Cyproheptadine hydrochloride", "Valganciclovir hydrochloride", "Ganciclovir",
          "Penbutolol sulfate", "Benzydamine hydrochloride", "Mebhydroline 1,5-naphtalenedisulfonate", "Benzarone")

list_row=rownames(mean_version.temp)
row_temp=c()
if(FALSE){
for(i in list_row){ #give out the id and some selected drug name (list right above)
  test=filter(durg_id2drug_name, Drug_ID==i)[1]$Chemical.name[1]
  #print(test)
  if(test %in% to_keep){
    row_temp=c(row_temp,test)
  }else{
    row_temp=c(row_temp,i)
  }
}
}
#all drugnames
if(TRUE){ #change to true if you want the full names
  list_row=rownames(mean_version.temp)
  row_temp=c()
  for(i in list_row){
    test=filter(durg_id2drug_name, Drug_ID==i)[1]$Chemical.name[1]
    #print(test)
    if(TRUE){
      row_temp=c(row_temp,test)
    }else{
      row_temp=c(row_temp,i)
    }
  }
}

#rownames(mean_version.temp) <- paste0("Drug_", seq_len(nrow(mean_version.temp))) #comment that line for non anonimised drugs
rownames(mean_version.temp)<-row_temp #if drug id + some drug name

palette1 <- c(
  "#0F3F3C","#205E5A","#347D78","#4A9E97","#72BDB6","#AADBD5","#D8EDEA",
  "#FFFFE5",
  "#F7E8D2","#F2D1B0","#EDB98E","#E09B6A","#CC7A4A","#A85530", "#6B3A20"
)



col.fun1 = colorRamp2(breaks = seq(-2, 2, length.out = length(palette1)),
                      colors = palette1,
                      transparency = 0, reverse = T)


circos.clear()

file.name <- paste0("CircularHeatmap",Sys.Date(),"_dendro_meandrug_zscore_Drugname_newVACV_13k_names.pdf")
message(paste0("Saving heatmap to: ", file.name))
pdf(file = file.name, width = 8.27, height = 8.27)


d <- dist(mean_version.temp,method="euclidean")
hc <- hclust(d,method="ward.D")

mycl <- cutree(hc, k=12)
table(mycl)



circos.clear()


# circos.par(gap.after = c(rep(2,10),c(20),rep(2,2),20), start.degree = 80) #cut into 14 pieces
circos.par(gap.after = c(rep(2, 11), 20), start.degree = 80) 

circos.heatmap(mat = mean_version.temp, #plot the heatmap
               split = mycl,
               col = col.fun1,
               track.height = 0.2,
               dend.side = "inside",
               rownames.side = "outside",
               rownames.cex = 0.4,
               cell.border = "black",
               cell.lwd = 0.1)

cn <- colnames(mean_version.temp)
n_col <- length(cn)

circos.track(track.index = get.current.track.index()-1, panel.fun = function(x, y) { 
  if(CELL_META$sector.numeric.index == 1) { #add the fold change square in position 1 and 12 (big gap)
    circos.rect(CELL_META$cell.xlim[1] + convert_x(-1, "mm"), 0,
                CELL_META$cell.xlim[1] + convert_x(-5, "mm"), 8,
                col = "lightgray", border = F)
    circos.text(CELL_META$cell.xlim[1] + convert_x(-3, "mm"), 4,
                "Z-score", cex = 0.5, facing = "clockwise")
  }
  if(CELL_META$sector.numeric.index == 12) { #add the virus names in position 11 (big gap) and 14 (start)
    cn = rev(colnames(mean_version.temp))
    n = length(cn)
    circos.text(rep(CELL_META$cell.xlim[2], n) + convert_x(1, "mm"),
                1:n - 0.5, cn,
                cex = 0.5, adj = c(0, 0.5), facing = "inside")
  }
}, bg.border = NA)

#Legend new
lgd_links = Legend(at = c(-2, -1, 0, 1, 2), col_fun = col.fun1, 
                   title_position="leftcenter-rot", title = "z-score")
draw(lgd_links, just = c("center", "center"))

dev.off()


