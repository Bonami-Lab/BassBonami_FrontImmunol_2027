### This script reads in VDJ data from each BD lane of data
### and merges them all into one single fasta file that includes
### laneID_barcode and nt sequence. 

#Load libraries
library(dplyr)
library(data.table)
library(phylotools)
library(tidyverse)
library(readr)

############################## METADATA ####################

#Define the directories
#dir_in will be the folder where you are keeping the data for the project
#dir_out will be a different folder, this is where all the analysis files go
data_name1 <- "My_BD_ExperimentID"
vdj_data_name1 <- data_name1
imgt_data_name1 <- "My_IMGT_ID"
project_name1 <- "My_BD_ExperimentID2"

main_path <- "my_data_path"

analysis_path <- paste0(main_path, "Seurat/", project_name1, "_analysis/", sep = "")
data_path <- paste0(main_path, "BDRhapsody/my_folder/", sep = "")

VDJ_dir_in1 <- paste0(data_path, "BDgenomics", sep = "")

dir_out <- paste0(main_path, "Seurat/", data_name1, "_analysis/", sep = "")
graphs_dir_out <- paste0(dir_out, "BCR_QCgraphs/", sep = "")
session_dir_out <- paste0(dir_out, "Session/", sep = "")
changeo_dir_out <- paste0(dir_out, "changeo_output/", sep = "")

file_date <- Sys.Date()
#need to remove hyphens so python/changeo doesn't get agitated.
file_date <- gsub("-", "", file_date)

#function to make these directories if they don't already exist
check.create.dir <- function(the.dir) {
  if (!dir.exists(the.dir)) {
    dir.create(the.dir, recursive = TRUE) }
}

#create directories
directories <- c(dir_out, graphs_dir_out, session_dir_out, changeo_dir_out)
lapply(directories,
       FUN = check.create.dir)

##########################################

#read in fasta files for first dataset
full.filenames <- list.files(VDJ_dir_in1, 
                             pattern = "_BCR_VDJ_Dominant_Contigs_AIRR.tsv",
                             full.names = TRUE,
                             recursive = TRUE)
full.filenames

#define folder.path
filenames <- list.files(VDJ_dir_in1,
                       pattern = "_BCR_VDJ_Dominant_Contigs_AIRR.tsv",
                       recursive = TRUE)
filenames

#shorten to filename to use as name of dataframe in global env,
#e.g., 8292-SB-1
new_filenames <- gsub('_BCR_VDJ_Dominant_Contigs_AIRR.tsv', '', filenames)
new_filenames <- gsub('Lane[0-9][0-9]/', '', new_filenames)
new_filenames

# Initialize an empty data frame to store all combined results
combined_df <- data.frame()

for (i in 1:length(new_filenames)) {
  filename2 <- new_filenames[i]
  #read in tsv file
  df <- read_tsv(full.filenames[i])
  
  #select only the columns we need
  df <- df %>%
    select(sequence_id, 
           #cell_id,locus, v_call, cdr3_aa, productive,
           sequence)

  #add in filename2 to to cell_id column
  df$filename <- filename2
  df <- unite(df, col = "sequence_id",
              filename, sequence_id, sep = "_")
  
  #change column names to seq.name and seq.text
  df <- df %>%
    dplyr::rename(seq.name = sequence_id, seq.text = sequence)
  
  # Combine the new df with the existing combined_df
  combined_df <- rbind(combined_df, df)
}

rm(df)

#write out the fasta file and name it "merged_nt"
dat2fasta(combined_df, outfile = paste0(dir_out, project_name1,
                                         "merged_nt", ".fasta", sep = ""))

# Initialize an empty data frame to store all combined results
combined_df <- data.frame()

#make a merged annotations tsv file with some other bits we'd like to use
for (i in 1:length(new_filenames)) {
  filename2 <- new_filenames[i]
  #read in tsv file
  df <- read_tsv(full.filenames[i])
  
  #select only the columns we need
  df <- df %>%
    select(sequence_id, 
           cell_id, locus, v_call, cdr3_aa, productive,
           umi_count, c_call)
  
  #add in filename2 to to cell_id column
  df$filename <- filename2
  df <- unite(df, col = "sequence_id",
              filename, sequence_id, sep = "_")
  
  # Combine the new df with the existing combined_df
  combined_df <- rbind(combined_df, df)
}

rm(df)

#write out the fasta file and name it "merged_nt"
write.csv(combined_df, file = paste0(dir_out, project_name1,
                                     "merged_VDJ_annotations", ".csv", sep = ""))
