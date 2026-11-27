# -*- coding: utf-8 -*-
"""
Spyder Editor

This is code to perform clonotype assignments on BDRhapsody data. 
Lane_ID is already added to barcode so sequence names are unique,
even if barcodes are repeated across lanes.

You can edit this using Spyder to check filepath names and such,
but it unltimately needs to be run on the command line (Terminal for Mac)
 
 First we need to generate the merged IMGT file so it contains sequence names
 that conform to the convention LaneID_barcode, as is used for the merged
 fasta file. Simplest to just re-run a new IMGT job using the 
 merged_nt.fasta file to create this new merged.txz file

Here is an example of how to run this python script in Terminal:

bash
    
cd '/Volumes/Bonami Lab/ResearchData/08_scRNAseq_BCRseq/Seurat/12462-RB_Rscripts'
    
python3 2b_12462_terminal_AssignClonotypes_v1_1.py     

"""

######### METADATA START
project_name = 'My_BDExperiment_ID'
lane_id = '01'
sample_name = project_name + '_' + lane_id

#Mac
main_path = 'my_path/'

#PC
#main_path = 'H:/ResearchData/08_scRNAseq_BCRseq/'

#These will be the same regardless of Mac vs. PC
data_path = main_path + 'BDRhapsody/my_data_folder/'

analysis_path = main_path + 'Seurat/'
exp_name = 'My_BDExperiment_ID2'
exp_name2 = 'My_BDExperiment_ID3'
txz_filename = exp_name2 + 'merged_IMGT.txz'

IMGT_dir_in = data_path + 'IMGT/'
data_dir_in = analysis_path + exp_name + '_analysis/'
dir_out =  analysis_path + exp_name + '_analysis/changeo_output/'

merged_fasta_filename = data_dir_in + exp_name2 + 'merged_nt.fasta'

db_filename = "/" + exp_name + "-db.tsv"
db_tsv_file = data_dir_in + db_filename

########## METADATA END
"""
Each lane of data was merged using 2a Rscript to generate 'merged_fastafile', 
used as input here and also as input fasta file that was run through 
IMGT High/V-Quest to generate 'IMGT_file' input here.
"""
import os
import shlex

# Here I am writing out the path for the IMGT file and the VDJ file to 
# feed into the ChangeO command
#ignore the errors for the variables defined in the metadata.py file
IMGT_file = IMGT_dir_in + txz_filename
merged_fastafile = merged_fasta_filename

# Concatenating a string of our ChangeO command to feed into the command line
#using shlex.quote to deal with space in main_path name.
makedb = 'MakeDb.py imgt -i ' + shlex.quote(IMGT_file) + ' -s ' + \
    shlex.quote(merged_fastafile) + ' -o ' + shlex.quote(dir_out + exp_name + '-db.tsv')

# os.system feeds a string into the command line
os.system(makedb)