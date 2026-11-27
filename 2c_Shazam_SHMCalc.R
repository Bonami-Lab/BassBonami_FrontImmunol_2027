#This R script will use the shazam package to determine the 
#clustering threshold to use in DefineClones.py

#libary calls
library(alakazam)
library(shazam)
library(dplyr)
library(ggplot2)

######################### METADATA ########################

#Define the directories
#dir_in will be the folder where you are keeping the data for the project
#dir_out will be a different folder, this is where all the analysis files go
data_name1 <- "My_BD_Project_ID"

main_path <- "/my_path/"

#these are the same whether it's PC or Mac
analysis_path <- paste0(main_path, "Seurat/", sep = "")
db.dir.in <- paste0(analysis_path, data_name1, "_analysis/changeo_output/", sep = "")
db.filename <- paste0(data_name1, "-db.tsv", sep = "")

dir_out <- db.dir.in
session.dir.out <- paste0(dir_out, "Session/", sep = "")
file.date <- Sys.Date()
#need to remove hyphens so python/changeo doesn't get agitated.
file.date <- gsub("-", "", file.date)

###########################################################

changeo_file <- paste0(db.dir.in, db.filename, sep = "")
db_changeo <- alakazam::readChangeoDb(changeo_file)

# Use nucleotide Hamming distance and normalize by junction length
dist_ham <- distToNearest(db_changeo, 
                          sequenceColumn="junction", 
                          jCallColumn="j_call",
                          model="ham", normalize="len", nproc=1)

# Use a 5-mer model and no normalization
dist_s5f <- distToNearest(db_changeo, 
                          sequenceColumn="junction",
                          jCallColumn="j_call",
                          model="hh_s5f", normalize="none", nproc=1)

# Find threshold using density method
output <- findThreshold(dist_ham$dist_nearest, method="density")
threshold <- output@threshold

# Plot distance histogram, density estimate and optimum threshold
plot(output, title="Density Method")

# Print threshold
print(output)

#####MANUAL INSPECTION - alternative to above
#p1 <- ggplot(subset(dist_ham, !is.na(dist_nearest)),
#             aes(x=dist_nearest)) + 
#  theme_bw() + 
#  xlab("Hamming distance") + 
#  ylab("Count") +
#  scale_x_continuous(breaks=seq(0, 1, 0.1)) +
#  geom_histogram(color="white", binwidth=0.02) +
#  geom_vline(xintercept=0.12, color="firebrick", linetype=2)
#plot(p1)

# Generate HH_S5F distance histogram
#p2 <- ggplot(subset(dist_s5f, !is.na(dist_nearest)),
#             aes(x=dist_nearest)) + 
#  theme_bw() + 
#  xlab("HH_S5F distance") + 
#  ylab("Count") +
#  scale_x_continuous(breaks=seq(0, 50, 5)) +
#  geom_histogram(color="white", binwidth=1) +
#  geom_vline(xintercept=7, color="firebrick", linetype=2)
#plot(p2)
