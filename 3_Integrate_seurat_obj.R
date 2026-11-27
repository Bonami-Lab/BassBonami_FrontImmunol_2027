#This reads in RDS files and merges into one single seurat object
#that retains Hash_Max_ID calls and donor metadata added previously
#run after opening 3_etc_metadata.R file and clicking "Source" (upper right)

# Load libraries
library(tidyverse)
library(readr)
library(dplyr)
library(tidyr)
library(Seurat)

########################## METADATA ########################

#Define the directories
#dir_in will be the folder where you are keeping the data for the project
#dir_out will be a different folder, this is where all the analysis files go
data_name1 <- "MyBDProjectRun1"
data_name2 <- "MyBDProjectRun2"
data_name3 <- "MyBDProjectRun3"
combined_data_name <- paste0(data_name1, "_", data_name2, 
                             "_", data_name3, sep = "")

project_name1 <- "MyBDProjectRun1_alt"
project_name2 <- "MyBDProjectRun2_alt"
project_name3 <- "MyBDProjectRun3_alt"

combined_project_name <- "Run1_Run2_Run3"

main_path <- "my_path/"

local_path <- "/my_local_path/"

#these are the same whether it's PC or Mac
dir_in1 <- paste0(main_path, "Seurat/", data_name1, "_analysis", sep = "")
dir_in2 <- paste0(main_path, "Seurat/", data_name2, "_analysis", sep = "")
dir_in3 <- paste0(main_path, "Seurat/", data_name3, "_analysis", sep = "")

dir_out <- paste0(local_path, combined_data_name, "_analysis/", sep = "")
session_dir_out <- paste0(dir_out, "Session/", sep = "")

directories <- c(dir_out, session_dir_out)

check_create_dir <- function(the_dir) {
  if (!dir.exists(the_dir)) {
    dir.create(the_dir, recursive = TRUE) }
}

lapply(directories,
       FUN = check_create_dir)

#file.list <- list.files(dir_in, pattern = "*.rds")
file.list1 <- list.files(dir_in1, 
                         pattern = "1_*Run1+.*.rds",
                         full.names = TRUE)

file.list2 <- list.files(dir_in2, 
                         pattern = "1_*Run2+.*.rds",
                         full.names = TRUE)

file.list3 <- list.files(dir_in3, 
                         pattern = "1_*Run3+.*.rds",
                         full.names = TRUE)

file.list <- c(file.list1, file.list2, file.list3)

rm(file.list1, file.list2, file.list3)

rm(check_create_dir, directories, dir_in1, dir_in2, dir_in3)

############################################################

options(future.globals.maxSize = 8 * 1e9)

#initialize an empty list
seurat_list <- list()

#of note, if this is too slow to read in the individual rds files from the server,
#consider moving them locally and switch to reading them in via that local path
for (i in 1:length(file.list)) {
  #read in RDS file
  seurat_list[[i]] <- readRDS(file.list[i])
}

#check seurat.list and remove any lanes that have fewer than
#50 cells
i <- 1
while(i <= length(seurat_list)) {
  if(length(seurat_list[[i]]@meta.data[["orig.ident"]]) < 50){
    seurat_list <- seurat_list[-i]
  }
  else{
    i <- i+1
  }
}

rm(file.list, i)

#find gene names for immunoglobulin and HLA genes that we'll
#regress out for integration of lanes and determination of clusters
#and umap coordinates
gene_names <- rownames(seurat_list[[1]]@assays[["RNA"]])

#note that BD Rhapsody platform doesn't seem to measure immunoglobulin genes
#in the RNA assay. 
v.genes <- grep("IGHV|IGKV|IGLV", gene_names, value = TRUE)

regressed.genes <- c(v.genes)
rm(gene_names, v.genes)
gc()

#check rownames before proceeding
head(rownames(seurat_list[[1]]@assays[["RNA"]]), n=20L)
head(rownames(seurat_list[[1]]@assays[["HTO"]]), n=20L)

#check colnames (barcodes) match across assays before proceeding
head(colnames(seurat_list[[1]]@assays[["RNA"]]), n=20L)
head(colnames(seurat_list[[1]]@assays[["HTO"]]), n=20L)

#remove the cells with multiplet and undetermined calls
seurat_list <- lapply(seurat_list, function(seurat.obj) {
  seurat.obj <- subset(seurat.obj, 
                       subset = Sample_Tag != "Multiplet" & Sample_Tag != "Undetermined")
  return(seurat.obj)
})

#scale the data for each lane individually
#note that SCTransform will not normalize values in the RNA slot
#the normalization from this function goes into new SCT assay
seurat_list <- lapply(seurat_list, FUN = SCTransform)
gc()

# find integration anchors
features <- SelectIntegrationFeatures(object.list = seurat_list, 
                                      nfeatures = 3000)
features <- setdiff(features, regressed.genes)

#it wants the same features here as for what's used in 
#FindIntegrationAnchors
#this seems to be running with the amended features list
seurat_list <- PrepSCTIntegration(object.list = seurat_list,
                                  anchor.features = features)

#consider adjusting principal components (npcs) accordingly if low # cells in any lane (default is 50)
seurat_list <- lapply(X = seurat_list, FUN = RunPCA, 
                      features = features)

gc()

# note: can reduce dims default and k.filter (set to a number that's lower than
#min cell # per object)
immune.anchors <- FindIntegrationAnchors(object.list = seurat_list, 
                                         normalization.method = "SCT", 
                                         anchor.features = features,
                                         #rpca apparently runs faster than cca
                                         reduction = "rpca",
                                         #pick a subset of the object to use as reference to 
                                         #reduce computational time required
                                         #this choice needs to be representative of
                                         #the variation you think you have in your data
                                         #here, we're using the data from an entire BD run
                                         reference = c(1, 2, 3, 4, 5, 6, 7, 8))

rm(seurat_list)
gc()

#can also reduce k.weight to a number that's lower than the minimum cell# per object
immune.combined.sct <- IntegrateData(anchorset = immune.anchors, 
                                     normalization.method = "SCT",
                                     dims = 1:15, #reduce this if needed for insufficient memory
                                     k.weight = 50) #reduce this if needed for insufficient memory
rm(immune.anchors)
gc()

immune.combined.sct <- RunPCA(immune.combined.sct, verbose = FALSE)

# note, scaling for isotype etc. assays were tossed out
# it may complain there is nothing in this slot downstream
#immune.combined.sct[["ISOTYPE"]]@scale.data <- t(isotype.counts)

# use ElbowPlot to determine dimensionality of the dataset
p1 <- ElbowPlot(immune.combined.sct)
p1
### CHANGE THIS ACCORDING TO WHEN ELBOWPLOT FLATTENS; 
### INCLUDING "TOO MANY" DIMENSIONS WON'T 
### HELP YOU, JUST TAKES LONGER TO RUN
### BUT YOU NEED TO ENSURE YOU ARE MISSING RARE BUT EXPECTED POPULATIONS
### IN THE RESULTING UMAP IT DRAWS. IF SO, INCREASE HERE AND TRY AGAIN.
EPdims <- 1:15
immune.combined.sct <- RunUMAP(immune.combined.sct, reduction = "pca", dims = EPdims)
immune.combined.sct <- RunTSNE(immune.combined.sct, reduction = "pca", dims = EPdims)

immune.combined.sct <- FindNeighbors(immune.combined.sct, 
                                     reduction = "pca", 
                                     dims = EPdims)
immune.combined.sct <- FindClusters(immune.combined.sct, resolution = 0.5)

seurat.obj <- immune.combined.sct
rm(immune.combined.sct)
gc()

DefaultAssay(seurat.obj) <- "RNA"

#need to normalize and scale RNA assay data
#note that NormalizeData uses @counts@x as input and puts normalized
#data into @data@x; if you normalize the same dataset twice, doesn't
#change anything since you're always using unmanipulated counts
#as inputs.
seurat.obj <- seurat.obj %>%
  NormalizeData(assay = "RNA") %>%
  ScaleData(assay = "RNA")

seurat.obj <- seurat.obj %>%
  NormalizeData(assay = "HTO", 
                normalization.method = "CLR") %>%
  ScaleData(assay = "HTO")

seurat.obj@assays[["SCT"]] <- NULL
seurat.obj@assays[["integrated"]] <- NULL

#save seurat object as RDS file
saveRDS(seurat.obj, file = paste0(dir_out, "3_", combined_data_name, "integrated.rds"))

#write out session info to record what packages/versions were used
sessionInfo() %>% capture.output(file = paste0(session_dir_out, 
                                               combined_data_name,
                                               "_3_sessionInfo.txt", 
                                               sep = NULL))
