#This reads in RDS files and merges into one single seurat object
#that retains Hash_Max_ID calls and donor metadata added previously
#run after opening 4_etc_metadata.R file and clicking "Source" (upper right)

#load libraries
library(tidyverse)
library(readr)
library(dplyr)
library(tidyr)
library(Seurat)
library(archive)

########################### METADATA ##########################

#Define the directories
#dir_in will be the folder where you are keeping the data for the project
#dir_out will be a different folder, this is where all the analysis files go
project_name1 <- "BDRun1"
project_name1_alt <- "BDRun1_alt"

project_name2 <- "BDRun2"
project_name2_alt <- "BDRun2_alt"

project_name3 <- "BDRun3"
project_name3_alt <- "BDRun3_alt"

#revise this to reflect a merged analysis if needed
project_name <- paste0(project_name1, "_", project_name2, "_", project_name3, sep = "")
project_name_alt <- paste0(project_name1_alt, "_", project_name2_alt, "_", 
                           project_name3_alt, sep = "")

main_path <- "my_path/"

#local path
local_main_path <- "my_local_path/"

local_analysis_path <- paste0(local_main_path, "Seurat/", project_name, "_analysis/", sep = "")
analysis_path <- paste0(main_path, "Seurat/", project_name, "_analysis/", sep = "")

#rds file path
rds_file <- paste0(local_analysis_path, "3_", project_name, "integrated.rds", sep = "")

#CHANGEO DATA
#changeo output file that includes clonotype assignments
changeo_file1 <- paste0(main_path, "Seurat/", project_name1, "_analysis/", 
                        "changeo_output/", "new_clonotype_assignments.csv", 
                        sep ="")

changeo_file2 <- paste0(main_path, "Seurat/", project_name2, "_analysis/", 
                        "changeo_output/", "new_clonotype_assignments.csv", 
                        sep ="")

changeo_file3 <- paste0(main_path, "Seurat/", project_name3, "_analysis/", 
                        "changeo_output/", "new_clonotype_assignments.csv", 
                        sep ="")

#IMGT DATA
imgt_data_path1 <- paste0(main_path, "IMGT_Run1/", sep = "")
imgt_data_path2 <- paste0(main_path, "IMGT_Run2/", sep = "")
imgt_data_path3 <- paste0(main_path, "IMGT_Run3/", sep = "")

IMGT_txz_file1 <- paste0(imgt_data_path1, "IMGT/", project_name1_alt, 
                         "merged_IMGT.txz", sep = "")
IMGT_txz_file2<- paste0(imgt_data_path2, "IMGT/", project_name2_alt, 
                        "merged_IMGT.txz", sep = "")
IMGT_txz_file3 <- paste0(imgt_data_path3, "IMGT/", project_name3_alt, 
                         "merged_IMGT.txz", sep = "")

dir_out <- local_analysis_path
session_dir_out <- paste0(dir_out, "Session/", sep = "")

#make directories
directories <- c(dir_out)

check_create_dir <- function(the_dir) {
  if (!dir.exists(the_dir)) {
    dir.create(the_dir, recursive = TRUE) }
}

lapply(directories,
       FUN = check_create_dir)

###############################################################
options(future.globals.maxSize = 8 * 1e9)

seurat.obj <- readRDS(rds_file)

rm(project_name1, project_name1_alt, project_name2, project_name2_alt, 
   project_name3, project_name3_alt)

seurat.barcodes.df <- data.frame(seurat_barcodes = colnames(seurat.obj@assays[["RNA"]]))

#read in changeo tsv and select the columns we're interested in
changeo_file1.df <- read.csv(changeo_file1, header = TRUE)
changeo_file2.df <- read.csv(changeo_file2, header = TRUE)
changeo_file3.df <- read.csv(changeo_file3, header = TRUE)

clonotypes.df <- rbind(changeo_file1.df, changeo_file2.df, changeo_file3.df)
rm(changeo_file1.df, changeo_file2.df, changeo_file3.df)

clonotypes.df <- clonotypes.df %>%
  select(cell_id, clonotype_id, Vh.geneID, Jh.geneID, Vkl.geneID, Jkl.geneID,
         IgH_c_call, IgKL_c_call, Igh.lane_contig_id, Igkl.lane_contig_id)

#note that there's an issue in clonotypes.df where the leading 0 was dropped for the lane ID,
#but is present in the naming in the seurat.obj. Let's fix it
clonotypes.df$cell_id <- gsub("BD_Run3-([1-9])_", "BD_Run3-0\\1_", clonotypes.df$cell_id)
clonotypes.df$Igh.lane_contig_id <- gsub("BD_Run3-([1-9])_", "BD_Run3-0\\1_",
                                         clonotypes.df$Igh.lane_contig_id)
clonotypes.df$Igkl.lane_contig_id <- gsub("BD_Run3-([1-9])_", "BD_Run3-0\\1_", 
                                          clonotypes.df$Igkl.lane_contig_id)

clonotypes.all.df <- clonotypes.df

# Let's subset on the cell IDs that exist in the Seurat object
#note that this throws a LOT of data away, and also leaves quite a few cells
# in the Seurat object without accompanying changeo data
matching_cells <- intersect(colnames(seurat.obj), clonotypes.df$cell_id)

clonotypes.df <- clonotypes.df[clonotypes.df$cell_id %in% matching_cells, ]

#check levels of c_gene data for heavy and light chains, as i noticed sometimes
#HC would have light chain c_calls and vice versa. It didn't happen with too many
#cells so let's just toss them.
IgH.check.levels <- levels(as.factor(clonotypes.df$IgH_c_call))
IgL.check.levels <- levels(as.factor(clonotypes.df$IgKL_c_call))

correct.IgH.levels <- c("IGHM", "IGHD", "IGHG1", "IGHG2", "IGHG3", "IGHG4", 
                        "IGHA1", "IGHA2", "IGHE") 

correct.IgL.levels <- c("allelic_includer", "IGKC", "IGLC1", "IGLC2", 
                        "IGLC3_IGLC7", "IGLC6")

weird.c_calls.df <- clonotypes.df %>%
  filter(!IgH_c_call %in% correct.IgH.levels)

weird.c_calls.df2 <- clonotypes.df %>%
  filter(!IgKL_c_call %in% correct.IgL.levels)

weird.c_calls.df <- rbind(weird.c_calls.df, weird.c_calls.df2)

#let's investigate the weird c_calls a bit. First we'll check to see if they're
#also present in the seurat.obj metadata slot (which came from the 
#BD data processing pipeline)

#this is a VDJ giblet that doesn't even have CDR or CDR2; need to toss
#tiny.seurat.obj <- subset(seurat.obj, cells = c("BDRun1-08_17131652"))

rm(weird.c_calls.df, weird.c_calls.df2)

#this will remove cells with NA calls or "wrong" IgH calls (where a LC is specified)
#and vice versa
clonotypes.df <- clonotypes.df %>%
  filter(IgH_c_call %in% correct.IgH.levels) %>%
  filter(IgKL_c_call %in% correct.IgL.levels)

clonotypes.all.df <- clonotypes.all.df %>%
  filter(IgH_c_call %in% correct.IgH.levels) %>%
  filter(IgKL_c_call %in% correct.IgL.levels)
  
#bring in IMGT-based % SHM data

#Read in IMGT HighVQuest 1_Summary.txt file (using the txz file)
#you can ignore the warning if it throws one.
IMGT.df1 <- read_delim(archive_read(IMGT_txz_file1, 
                                    file = "1_Summary.txt")) 
IMGT.df2 <- read_delim(archive_read(IMGT_txz_file2, 
                                    file = "1_Summary.txt")) 
IMGT.df3 <- read_delim(archive_read(IMGT_txz_file3, 
                                    file = "1_Summary.txt")) 

IMGT.df <- rbind(IMGT.df1, IMGT.df2, IMGT.df3)
rm(IMGT.df1, IMGT.df2, IMGT.df3)

#fix the leading zero issue again
IMGT.df$`Sequence ID` <- gsub("BD_Run3-([1-9])_", "BD_Run3-0\\1_", 
                              IMGT.df$`Sequence ID`)

#pull specific columns of IMGT.df data
IMGT.df <- data.frame(barcode = IMGT.df$`Sequence ID`,
                      cell_id = IMGT.df$`Sequence ID`,
                      v_region_identity = IMGT.df$`V-REGION identity %`,
                      j_region_identity = IMGT.df$`J-REGION identity %`,
                      aa_junction = IMGT.df$`AA JUNCTION`,
                      v_gene = IMGT.df$`V-GENE and allele`)

IMGT.df <- IMGT.df %>%
  separate(cell_id, 
           into = c("lane_id", "barcode", "contig_id_A", "contig_id_B"),
           sep = "_")

IMGT.df$contig_id_A <- NULL
IMGT.df$contig_id_B <- NULL

#create cell_id with format: laneid_barcode
IMGT.df <- IMGT.df %>%
  mutate(cell_id = paste0(lane_id, "_", barcode))

IMGT.df$barcode <- NULL

IMGT.df <- IMGT.df %>%
  select(cell_id, everything())

IMGT.all.df <- IMGT.df

#remove the barcodes that are not found in the seurat.obj
IMGT.df <- subset(IMGT.df, subset = IMGT.df$cell_id %in% seurat.barcodes.df$seurat_barcodes)

#remove the rows which have NA values for aa_junction
IMGT.df <- IMGT.df[!is.na(IMGT.df$aa_junction), ]
IMGT.all.df <- IMGT.all.df[!is.na(IMGT.all.df$aa_junction), ]

#create data frames that are filtered to only include heavy chains or light chains
HC.df <- subset(IMGT.df, subset = grepl("Homsap IGHV*",
                                        IMGT.df$v_gene))

HC.all.df <- subset(IMGT.all.df, subset = grepl("Homsap IGHV*",
                                        IMGT.all.df$v_gene))

#this pulls only cells with IgL (kappa or lambda) calls
LC.df <- subset(IMGT.df, subset = grepl("Homsap IGKV*|Homsap IGLV*",
                                        IMGT.df$v_gene))
LC.all.df <- subset(IMGT.all.df, subset = grepl("Homsap IGKV*|Homsap IGLV*",
                                                IMGT.all.df$v_gene))

#rename the LC and HC column names to make them unique
HC.df <- HC.df %>%
  rename(vh_region_identity = v_region_identity,
         jh_region_identity = j_region_identity,
         IgH_aa_junction = aa_junction)

LC.df <- LC.df %>%
  rename(vlk_region_identity = v_region_identity,
         jlk_region_identity = j_region_identity,
         IgL_aa_junction = aa_junction)

HC.all.df <- HC.all.df %>%
  rename(vh_region_identity = v_region_identity,
         jh_region_identity = j_region_identity,
         IgH_aa_junction = aa_junction)

LC.all.df <- LC.all.df %>%
  rename(vlk_region_identity = v_region_identity,
         jlk_region_identity = j_region_identity,
         IgL_aa_junction = aa_junction)

#identify and return df for rows containing all duplicated cell_id
#in heavy.chains and light.chains to decide what to do with them
dup.HC <- HC.df[duplicated(HC.df$cell_id)| duplicated(HC.df$cell_id,
                                                      fromLast = TRUE), ] 

dup.LC <- LC.df[duplicated(LC.df$cell_id)| duplicated(LC.df$cell_id, 
                                                     fromLast = TRUE), ] 

dup.HC.all <- HC.all.df[duplicated(HC.all.df$cell_id)| duplicated(HC.all.df$cell_id,
                                                      fromLast = TRUE), ] 

dup.LC.all <- LC.all.df[duplicated(LC.all.df$cell_id)| duplicated(LC.all.df$cell_id, 
                                                      fromLast = TRUE), ] 

#this keeps the rows for which barcodes are not duplicated
unique.HC <- subset(HC.df, !(HC.df$cell_id %in% dup.HC$cell_id))
unique.LC <- subset(LC.df, !(LC.df$cell_id %in% dup.LC$cell_id))

unique.HC.all <- subset(HC.all.df, !(HC.all.df$cell_id %in% dup.HC.all$cell_id))
unique.LC.all <- subset(LC.all.df, !(LC.all.df$cell_id %in% dup.LC.all$cell_id))

# Note: light chain allelic inclusion is known to be increased in autoimmunity,
# so RHB says don't remove cells on this basis alone. Rather, we'll flag them as
# allelic includers to support filtering if desired in downstream analysis

#change values in the indicated columns of dup.HC and dup.LC to either 
#"allelic_includer" or "NA". Ignore the error if it's an empty data frame
#HC
dup.HC$vh_region_identity <- "allelic_includer"
dup.HC$jh_region_identity <- "allelic_includer"
dup.HC$IgH_aa_junction <- "allelic_includer"
#LC
dup.LC$vlk_region_identity <- "allelic_includer"
dup.LC$jlk_region_identity <- "allelic_includer"
dup.LC$IgL_aa_junction <- "allelic_includer"

#HC
dup.HC.all$vh_region_identity <- "allelic_includer"
dup.HC.all$jh_region_identity <- "allelic_includer"
dup.HC.all$IgH_aa_junction <- "allelic_includer"
#LC
dup.LC.all$vlk_region_identity <- "allelic_includer"
dup.LC.all$jlk_region_identity <- "allelic_includer"
dup.LC.all$IgL_aa_junction <- "allelic_includer"

#now return one row of each duplicated heavy or light chain so you can add these
#barcodes back into the main V gene object
dup.HC <- dup.HC %>%
  group_by(cell_id) %>%
  filter(row_number( ) == 1)

dup.LC <- dup.LC %>%
  group_by(cell_id) %>%
  filter(row_number( ) == 1)

HC.df <- rbind(unique.HC, dup.HC) 
LC.df <- rbind(unique.LC, dup.LC)
rm(unique.HC, unique.LC, dup.HC, dup.LC)

##
dup.HC.all <- dup.HC.all %>%
  group_by(cell_id) %>%
  filter(row_number( ) == 1)

dup.LC.all <- dup.LC.all %>%
  group_by(cell_id) %>%
  filter(row_number( ) == 1)

HC.all.df <- rbind(unique.HC.all, dup.HC.all) 
LC.all.df <- rbind(unique.LC.all, dup.LC.all)
rm(unique.HC.all, unique.LC.all, dup.HC.all, dup.LC.all)

#merge the HC and LC data frames back together again
HC.LC.df <- full_join(HC.df, LC.df,
                      by = c("cell_id" = "cell_id"))

#merge the HC and LC data frames back together again
HC.LC.all.df <- full_join(HC.all.df, LC.all.df,
                          by = c("cell_id" = "cell_id"))

#merge the HC.LC.df and clonotypes.df together
seurat.metadata.df <- full_join(clonotypes.df, HC.LC.df,
                                by = c("cell_id" = "cell_id"))

rm(clonotypes.df, HC.df, HC.LC.df, LC.df)

seurat.metadata.all.df <- full_join(clonotypes.all.df, HC.LC.all.df,
                                    by = c("cell_id" = "cell_id"))

rm(clonotypes.all.df, HC.all.df, HC.LC.all.df, LC.all.df)

#add missing barcodes as rows with NA values
seurat.metadata.df <- full_join(seurat.barcodes.df, seurat.metadata.df,
                                by = c("seurat_barcodes" = "cell_id")) 

seurat.metadata.all.df <- full_join(seurat.barcodes.df, seurat.metadata.all.df,
                                    by = c("seurat_barcodes" = "cell_id"))

#remove the column we don't want to add as meta data
seurat.metadata.df$v_gene.x <- NULL
seurat.metadata.df$v_gene.y <- NULL
seurat.metadata.df$lane_id.y <- NULL
seurat.metadata.all.df$v_gene.x <- NULL
seurat.metadata.all.df$v_gene.y <- NULL
seurat.metadata.all.df$lane_id.y <- NULL

# create clonotypes table
# use heavy chains only to ensure something weird doesn't happen
# with clonotype counting (count HC clonotype but not twice for 
#paired LC clonotype)

clone.count.df <- seurat.metadata.df %>%
  filter(clonotype_id != "NA")

clone.count.df <- clone.count.df %>%
  mutate(lane_clonotype_id = paste0(lane_id.x, "_", clonotype_id, sep = ""))

clone.count.df$clonotype_id <- NULL

clone.count.df <- clone.count.df %>%
  group_by(lane_clonotype_id) %>%
  dplyr::summarise(counts = n())

clone.count.df$clonal.expansion <- clone.count.df$counts

# stratify expanded clonotypes as factors
#clone.count.df$factor[clone.count.df$counts >= 2 & clone.count.df$counts < 4] <- "duplicate_triplicate_clones"
#d,c,b,a ensures they plot in the right order down stream; had issues
#where it wouldn't change the plotting order even though I told it to.
clone.count.df$clonal.expansion[clone.count.df$counts >= 4] <- "4_and_up"
clone.count.df$clonal.expansion[clone.count.df$counts == 3] <- "triplets"
clone.count.df$clonal.expansion[clone.count.df$counts == 2] <- "doublets"
clone.count.df$clonal.expansion[clone.count.df$counts == 1] <- "singlets"
clone.count.df$clonal.expansion[clone.count.df$counts == 0] <- NA

clone.count.df$counts <- NULL

seurat.metadata.df <- seurat.metadata.df %>%
  mutate(lane_clonotype_id = paste0(lane_id.x, "_", clonotype_id, sep = ""))

seurat.metadata.df <- full_join(seurat.metadata.df, clone.count.df,
                                by = c("lane_clonotype_id" = "lane_clonotype_id"))

seurat.metadata.df$barcode <- NULL
seurat.metadata.df$lane_id.x <- NULL
seurat.metadata.df$lane_id.y <- NULL
seurat.metadata.df$cell_id.x <- NULL
seurat.metadata.df$cell_id.y <- NULL
seurat.metadata.df$clonotype_id <- NULL

dx.metadata <- data.frame (barcodes = colnames(seurat.obj@assays[["RNA"]]),
                           disease_stage = seurat.obj$Disease_Stage,
                           SortPop = seurat.obj$SortPop,
                           seurat_cluster = seurat.obj$seurat_clusters,
                           DonorID = seurat.obj$DonorID)

seurat.metadata.df <- merge(seurat.metadata.df, dx.metadata,
                            by.x = "seurat_barcodes", by.y = "barcodes")

write.csv(seurat.metadata.df, file = paste0(dir_out, 
                                            project_name, 
                                            "_clonal_expansion.csv", sep = ""))

#add barcodes as rownames instead of as column
rownames(seurat.metadata.df) <- seurat.metadata.df$seurat_barcodes
seurat.metadata.df$seurat_barcodes <- NULL
seurat.metadata.df$Igh.lane_contig_id <- NULL
seurat.metadata.df$Igkl.lane_contig_id <- NULL
seurat.metadata.df$disease_stage <- NULL
seurat.metadata.df$SortPop <- NULL
seurat.metadata.df$seurat_cluster <- NULL
seurat.metadata.df$DonorID <- NULL

seurat.metadata.df <- seurat.metadata.df %>%
  dplyr::rename(clonotype_id = lane_clonotype_id)

#Add clonotype data as new metadata in seurat object
seurat.obj <- AddMetaData(seurat.obj, seurat.metadata.df)

rm(IMGT.df, seurat.barcodes.df, seurat.metadata.df)
gc()

#save seurat object as RDS file
saveRDS(seurat.obj, file = paste0(as.character(dir_out), "4_",
                                  as.character(project_name),
                                  "_integrated.rds"))

#write out session info to record what packages/versions were used
sessionInfo() %>% capture.output(file = paste0(session_dir_out, "4_",
                                               project_name,
                                               "_sessionInfo.txt", 
                                               sep = NULL))
