# This Rscript will correct IgH-only-based clonotype assignments from running
# changeo and will generate a new clonotype.csv file that will be used in the
# next Rscript to add clonotype assignments and clonal expansion data 
#to the seurat.obj

# define libraries
library(dplyr)
library(tidyr)

########################### METADATA ####################
#Define the directory in (folder where you are keeping the data for the project),  
main_path <- "/my_path/"

#these are the same whether it's PC or Mac
analysis_path <- paste0(main_path, "Seurat/",
                        sep = "")

project.name <- "MyBDProjectID"
project.name2 <- "MyBDProjectID_alt"
changeo.dir.in <- paste0(analysis_path, project.name, 
                    "_analysis/changeo_output/", sep = "")
VDJ.dir.in <- paste0(analysis_path, project.name, "_analysis/", sep = "")

#define the changeo file that made IgH-only clonotype assignments
igh_clone_pass.file <- paste0(changeo.dir.in, 
                                  "data_ph_parse-select_clone-pass.tsv", sep = "")

#define the changeo-parsed IgKL file
igl.file <- paste0(changeo.dir.in, "data_pl_parse-select.tsv", sep = "")

#define the merged VDJ annotations file
annotations.file <- paste0(VDJ.dir.in, project.name2, 
                           "merged_VDJ_annotations.csv", sep = "")

dir.out <- changeo.dir.in
session.dir.out <- paste0(dir.out, "Session/", sep = "")
file.date <- Sys.Date()
#need to remove hyphens so python/changeo doesn't get agitated.
file.date <- gsub("-", "", file.date)

############################################################

# read in the changeo file that made IgH-only clonotype assignments as a df
clonotype.df <- read.delim(file = igh_clone_pass.file, sep = "\t")

# read in the changeo file that parsed the IgKL data as a df
igl.df <- read.delim(file = igl.file, sep = "\t")

#read in merged VDJ annotations file
merged.annotations.df <- read.csv(file = annotations.file)

igh.annotations.df <- merged.annotations.df %>%
  filter(locus %in% "IGH")

igl.annotations.df <- merged.annotations.df %>%
  filter(grepl("IGK|IGL", locus))

igh.annotations.df <- igh.annotations.df %>%
  select(sequence_id, umi_count, c_call)
igl.annotations.df <- igl.annotations.df %>%
  select(sequence_id, umi_count, c_call)

clonotype.df <- left_join(clonotype.df, igh.annotations.df,
                           by = join_by(sequence_id == sequence_id))

igl.df <- left_join(igl.df, igl.annotations.df,
                          by = join_by(sequence_id == sequence_id))

rm(igh.annotations.df, igl.annotations.df, merged.annotations.df)
gc()

#create lane_contig_id to have all info: lane, barcode, contig, as this will
#help with downstream code to decide which to keep/toss
clonotype.df$lane_contig_id <- clonotype.df$sequence_id

clonotype.df <- clonotype.df %>%
  separate(sequence_id, into = c("lane_id", "barcode", "contig_id_A", "contig_id_B"), 
           sep = "_")

clonotype.df <- clonotype.df %>%
  mutate(contig_id = paste0(contig_id_A, "_", contig_id_B, sep = ""),
         cell_id = paste0(lane_id, "_", barcode, sep = ""))

#Remove duplicates and. unnecessary columns
clonotype.df <- clonotype.df %>%
  #select specific columns from clonotype.df and remove cell_id duplicates by
  #keeping the row that has the highest umi_count value
  select(lane_contig_id, cell_id, v_call, j_call, junction_aa, 
         c_call, umi_count, clone_id) %>%
  group_by(cell_id) %>%
  filter(umi_count == max(umi_count)) %>%
  ungroup() %>%
  #then rename columns with unique names
  rename(IgH_v_call = v_call,
         IgH_j_call = j_call,
         IgH_junction_aa = junction_aa,
         IgH_c_call = c_call,
         IgH_umi_count = umi_count,
         IgH_clone_id = clone_id)

dup_cell_id <- clonotype.df$cell_id[duplicated(clonotype.df$cell_id) |
                                      duplicated(clonotype.df$cell_id, fromLast = TRUE)]

#return index for duplicated cell_id
dup_indices <- which(clonotype.df$cell_id %in% dup_cell_id)

#inspect duplicates to figure out why they're not being removed above.
#spoiler alert, it's because umi_count ties are both kept
dup_cell_id_df <- clonotype.df %>%
  filter(cell_id %in% dup_cell_id)

#safest to toss out the duplicated barcodes
clonotype.df <- subset(clonotype.df, !(cell_id %in% dup_cell_id))

rm(dup_cell_id_df, dup_indices, dup_cell_id)

#we need to pull the lane_id and create cell_id (which doesn't contain the
#contig information)
igl.df$lane_contig_id <- igl.df$sequence_id

igl.df <- igl.df %>%
  separate(sequence_id, into = c("lane_id", "barcode", "contig_id_A", "contig_id_B"), 
           sep = "_")

igl.df <- igl.df %>%
  mutate(contig_id = paste0(contig_id_A, "_", contig_id_B, sep = ""),
         cell_id = paste0(lane_id, "_", barcode, sep = ""))

#Remove duplicates and. unnecessary columns
igl.df <- igl.df %>%
  #select specific columns from clonotype.df and remove cell_id duplicates by
  #keeping the row that has the highest umi_count value
  select(lane_contig_id, cell_id, v_call, j_call, junction_aa, 
         c_call, umi_count) %>%
  group_by(cell_id) %>%
  filter(umi_count == max(umi_count)) %>%
  ungroup() %>%
  #then rename columns with unique names
  rename(IgKL_v_call = v_call,
         IgKL_j_call = j_call,
         IgKL_junction_aa = junction_aa,
         IgKL_c_call = c_call,
         IgKH_umi_count = umi_count)

dup_cell_id <- igl.df$cell_id[duplicated(igl.df$cell_id) |
                                      duplicated(igl.df$cell_id, fromLast = TRUE)]

#return index for duplicated cell_id
dup_indices <- which(igl.df$cell_id %in% dup_cell_id)

#put duplicates into a separate dataframe and keep only the unique elements
dup_cell_id_df <- igl.df %>%
  filter(cell_id %in% dup_cell_id)

dup_cell_id_df <- dup_cell_id_df %>%
  group_by(cell_id) %>%
  slice(1) %>%
  ungroup()
                         
#rename these as allelic includers, as this is a biological possibility
dup_cell_id_df$IgKL_v_call <- "allelic_includer"
dup_cell_id_df$IgKL_j_call <- "allelic_includer"
dup_cell_id_df$IgKL_junction_aa <- "allelic_includer"
dup_cell_id_df$IgKL_c_call <- "allelic_includer"

#remove the duplicated (allelic includer) cells from this dataframe
igl.df <- subset(igl.df, !(cell_id %in% dup_cell_id))
igl.df <- rbind(igl.df, dup_cell_id_df)
rm(dup_cell_id_df)

clonotype.df <- clonotype.df %>%
  rename(Igh.lane_contig_id = lane_contig_id)

igl.df <- igl.df %>%
  rename(Igkl.lane_contig_id = lane_contig_id)

#left_join the two dataframes together 
combined.df <- left_join(clonotype.df, igl.df,
                         by = join_by(cell_id == cell_id))

#remove the original dataframes we no longer need for efficiency
rm(clonotype.df, igl.df)
combined.df$IgH_umi_count <- NULL
combined.df$IgKL_umi_count <- NULL

#assign new light chain based clonotype IDs within each IgH clonotype using
#IgH clonotype assignments, LC V calls, and LC junction length
combined.df <- combined.df %>%
  group_by(IgH_clone_id, IgKL_v_call, nchar(IgKL_junction_aa)) %>%
  mutate(IgKL_clone_id = cur_group_id()) %>%
  ungroup()

#delete intermediate column we no longer need
combined.df$`nchar(IgKL_junction_aa)` <- NULL

#generate new clonotype_id based on combination of IgH and IgKL clone IDs
combined.df <- combined.df %>%
  mutate(clonotype_id = paste0(IgH_clone_id, "_", IgKL_clone_id, sep = ""))

#get rid of the IgH and IgKL only clone_id columns
combined.df$IgH_clone_id <- NULL
combined.df$IgKL_clone_id <- NULL

#fix the v.geneID column contents to drop the species info
combined.df <- separate(combined.df, col = IgH_v_call,
                       into = c("species", "Vh.geneID"),
                       sep = "Homsap ",
                       remove = TRUE,
                       extra = "drop")

#fix the j.geneID column contents to drop the species info
combined.df <- separate(combined.df, col = IgH_j_call,
                        into = c("species", "Jh.geneID"),
                        sep = "Homsap ",
                        remove = TRUE,
                        extra = "drop")

#fix the v.geneID column contents to drop the species info
combined.df <- separate(combined.df, col = IgKL_v_call,
                        into = c("species", "Vkl.geneID"),
                        sep = "Homsap ",
                        remove = TRUE,
                        fill = "left", #this keeps "allelic includer"
                        extra = "drop")

#fix the j.geneID column contents to drop the species info
combined.df <- separate(combined.df, col = IgKL_j_call,
                        into = c("species", "Jkl.geneID"),
                        sep = "Homsap ",
                        remove = TRUE,
                        fill = "left",
                        extra = "drop")

#drop the allele info we don't care about
combined.df <- separate(combined.df, col = Vh.geneID,
                       into = c("Vh.geneID", "extra"),
                       sep = "\\*",
                       remove = TRUE,
                       extra = "drop")

combined.df <- separate(combined.df, col = Vkl.geneID,
                        into = c("Vkl.geneID", "extra"),
                        sep = "\\*",
                        remove = TRUE,
                        fill = "right", # this keeps "allelic includer"
                        extra = "drop")

combined.df <- separate(combined.df, col = Jh.geneID,
                        into = c("Jh.geneID", "extra"),
                        sep = "\\*",
                        remove = TRUE,
                        extra = "drop")

combined.df <- separate(combined.df, col = Jkl.geneID,
                        into = c("Jkl.geneID", "extra"),
                        sep = "\\*",
                        remove = TRUE,
                        fill = "right", # this keeps "allelic includer"
                        extra = "drop")

#ditch the extra columns we don't need
combined.df$species <- NULL
combined.df$extra <- NULL

write.csv(combined.df, file = paste0(dir.out, "new_clonotype_assignments.csv",
                                     sep = ""))
