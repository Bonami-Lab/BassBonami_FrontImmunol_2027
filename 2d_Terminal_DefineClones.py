"""
This python script will run DefineClones.py from the changeo suite
to generate IgH-based clonotype assignments. We will refine clonotype 
assignments based on LC pairings as the next part of our analysis pipeline.

run this in terminal from Mac as follows:

cd '/my_path'
python3 2d_Terminal_DefineClones.py
"""

#uncomment either the Mac main_path or the PC main_path below to path to the lab server
#Mac
main_path = '/my_path2/'

#PC
#main_path = 'H:/ResearchData/08_scRNAseq_BCRseq/'

import os

analysis_path = os.path.join(main_path, 'Seurat/')
#analysis_path = '/Users/henryra/Desktop/Seurat/'
exp_name = 'My_BDProjectID'

#Change this value based on what you calculated in Rscript 2c
shazam_dist = '0.1057'

# Concatenating a string of our ChangeO command to feed into the command line
#to deal with the irritating fact that IT put a space in our Bonami Lab server path name.
data_dir_in = os.path.join(analysis_path, f'{exp_name}_analysis/changeo_output/')

os.chdir(data_dir_in)

db_file = exp_name + '-db.tsv'

#subset the data to include only productive heavy chain sequences
#subset rows that have productive rearrangements
parsedb = 'ParseDb.py select -d' + db_file + ' -f productive -u T --outname data_p'
os.system(parsedb)

#subset on heavy chains
parsedb2 = 'ParseDb.py select -d data_p_parse-select.tsv -f v_call -u \
    IGHV --regex --outname data_ph'
os.system(parsedb2)

del parsedb, parsedb2

#need to calculate distance using shazam package in R,
#then enter that dist here (e.g., 0.18)
define_clones_igh = 'DefineClones.py -d data_ph_parse-select.tsv \
    --act set --model ham --norm len --dist ' + shazam_dist
os.system(define_clones_igh)

#subset on light chains
parsedb3 = 'ParseDb.py select -d data_p_parse-select.tsv -f v_call -u \
    IG[LK]V --regex --outname data_pl'
os.system(parsedb3)

del parsedb3  
