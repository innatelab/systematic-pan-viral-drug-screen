read_plate.f <- function (i) {
  
  df <- read_tsv(i, skip = 1,locale = locale(decimal_mark = ','))
  
  df <- df %>%select(-c('Date Time','Elapsed')) %>%  gather('well','value') 
  return(df)
  
}
read_virus_plate.f <- function(virus,data_path){

  virus_path <- file.path(data_path,virus)
  
  round1_files = list.files(file.path(virus_path,'/Round1/'), pattern="*.txt") 
  round2_files = list.files(file.path(virus_path,'./Round2/'), pattern="*.txt") 
  
  round1_files.list <- round1_files %>%  paste0(virus_path,'/Round1/',.) %>% as.list()
  round2_files.list <- round2_files %>%  paste0(virus_path,'/Round2/',.) %>% as.list()
  names(round1_files.list) <- round1_files
  names(round2_files.list) <- round2_files
  
  round1_dfs.list <- lapply(round1_files.list,read_plate.f)
  round2_dfs.list <- lapply(round2_files.list,read_plate.f)
  
  round1_df <- bind_rows(round1_dfs.list,.id = 'plate') %>% 
    mutate(plate=str_replace(plate,'.txt','')) %>%
    mutate(plate=str_replace(plate,'Plate',''),round=1)
  
  
  round2_df <- bind_rows(round2_dfs.list,.id = 'plate') %>%
    mutate(plate=str_replace(plate,'.txt','')) %>%
    mutate(plate=str_replace(plate,'Plate',''),round=2)
  
  screen_df <- bind_rows(round1_df,round2_df) %>% mutate(virus=virus)
  return(screen_df)
}