import pybedtools
import pandas as pd
import os


###################################
#Load Edsall open resion data
###################################
open_human_and_chimp= pd.read_csv('/home/labs/davidgo/lihier/wound_healing/tables/Edsall_open_in_human_or_chimp.csv', index_col=0)
diff_open_in_human= pd.read_csv('/home/labs/davidgo/lihier/wound_healing/tables/Edsall_diff_open_in_human.csv', index_col=0)

#convert to 0 base brd file
open_human_and_chimp_bed_df = open_human_and_chimp.copy()
open_human_and_chimp_bed_df["start"] = open_human_and_chimp_bed_df["start"].map(int) - 1 # zero-based
open_human_and_chimp_bed_df["end"] = open_human_and_chimp_bed_df["end"].map(int)
open_human_and_chimp_bed = pybedtools.BedTool.from_dataframe(open_human_and_chimp_bed_df)

diff_open_in_human_bed_df = diff_open_in_human.copy()
diff_open_in_human_bed_df["start"] = diff_open_in_human_bed_df["start"].map(int) - 1 # zero-based
diff_open_in_human_bed_df["end"] = diff_open_in_human_bed_df["end"].map(int)
diff_open_in_human_bed = pybedtools.BedTool.from_dataframe(diff_open_in_human_bed_df)

###################################
#Load SCREEN fibro data
###################################
fibro_screen = pd.read_csv('/home/labs/davidgo/lihier/wound_healing/tables/screen_skin_fibroblasts_4db.csv', sep='\t')
screen_bed_filtered_df = fibro_screen[["chr", "start", "end", "screen_class"]].copy()
screen_bed_filtered_df["start"] = screen_bed_filtered_df["start"].map(int) # already zero-based --> data downloaded from screen
screen_bed_filtered_df["end"] = screen_bed_filtered_df["end"].map(int)
fibro_screen_bed_filtered = pybedtools.BedTool.from_dataframe(screen_bed_filtered_df)

fibro_screen_full = pd.read_csv('/home/labs/davidgo/lihier/wound_healing/tables/screen_skin_fibroblasts_4db_with_CAonly.csv')
screen_full_bed_filtered_df = fibro_screen_full[["chr", "start", "end", "screen_class"]].copy()
screen_full_bed_filtered_df["start"] = screen_full_bed_filtered_df["start"].map(int) # already zero-based --> data downloaded from screen
screen_full_bed_filtered_df["end"] = screen_full_bed_filtered_df["end"].map(int)
fibro_screen_full_bed_filtered = pybedtools.BedTool.from_dataframe(screen_full_bed_filtered_df)

fibro_screen_8_db = pd.read_csv('/home/labs/davidgo/lihier/wound_healing/tables/screen_skin_fibroblasts_8_db.csv', sep= '\t')
screen_8_db_bed_df = fibro_screen_8_db[["chr", "start", "end", "screen_class"]].copy()
screen_8_db_bed_df["start"] = screen_8_db_bed_df["start"].map(int) # already zero-based --> data downloaded from screen
screen_8_db_bed_df["end"] = screen_8_db_bed_df["end"].map(int)
fibro_screen_8_db_bed = pybedtools.BedTool.from_dataframe(screen_8_db_bed_df)

fibro_screen_all_cre = pd.read_csv('/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/ENCODE SCREEN/V4/all_cell_types/GRCh38-cCREs-hg19LiftOver.bed', sep='\t', header=None)
fibro_screen_all_cre= fibro_screen_all_cre.drop(fibro_screen_all_cre.columns[[3,4]], axis=1)
col_names= ["chr", "start", "end", "screen_class"] 
fibro_screen_all_cre.columns= col_names
screen_all_cre_bed_df = fibro_screen_all_cre[["chr", "start", "end", "screen_class"]].copy()
screen_all_cre_bed_df["start"] = screen_all_cre_bed_df["start"].map(int) # already zero-based --> data downloaded from screen
screen_all_cre_bed_df["end"] = screen_all_cre_bed_df["end"].map(int)
fibro_screen_all_cre_bed = pybedtools.BedTool.from_dataframe(screen_all_cre_bed_df)

###################################
# Load Human variants data
###################################
human_var_99= pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_5/Human_derived_0.3_genotyped_good_samples3_with_gnomad_0_99/INDEL_filtered/catalog.bed', sep='\t', header= None)
human_var_99= human_var_99.iloc[:,:-1]
human_var_99.columns = ['chromosome', 'start', 'end', 'variant']
print(f'Human variances in 99%: {len(human_var_99)}')

human_var_100 = pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_6/FILTER_INCLUSIVE_STRICT_6/INDEL_filtered/catalog2.bed',
                       sep='\s+', header= None, engine='python')
human_var_100.columns = ['chromosome', 'start', 'end', 'variant']
print(f'Human variances in 100%: {len(human_var_100)}')

human_var_99_bed_df = human_var_99.copy()
human_var_99_bed_df.loc[:,"start"] = human_var_99_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_var_99_bed_df.loc[:,"end"] = human_var_99_bed_df["end"].map(int)
human_var_99_bed_df=human_var_99_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_var_99_bed = pybedtools.BedTool.from_dataframe(human_var_99_bed_df)

human_var_100_bed_df = human_var_100.copy()
human_var_100_bed_df.loc[:,"start"] = human_var_100_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_var_100_bed_df.loc[:,"end"] = human_var_100_bed_df["end"].map(int)
human_var_100_bed_df=human_var_100_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_var_100_bed = pybedtools.BedTool.from_dataframe(human_var_100_bed_df)

human_MPRA_var = pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_6/FILTER_INCLUSIVE_STRICT_6/sequences/sequence_variants.bed',
                       sep='\s+', header=None, engine='python', skiprows=1)
human_MPRA_var.columns = ['chromosome', 'start', 'end', 'variant']
print(f'MPRA human variances: {len(human_MPRA_var)}')

human_MPRA_var_bed_df = human_MPRA_var.copy()
human_MPRA_var_bed_df.loc[:,"start"] = human_MPRA_var_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_MPRA_var_bed_df.loc[:,"end"] = human_MPRA_var_bed_df["end"].map(int)
human_MPRA_var_bed_df=human_MPRA_var_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_MPRA_var_bed = pybedtools.BedTool.from_dataframe(human_MPRA_var_bed_df)

output_path = "/home/labs/davidgo/lihier/wound_healing/tables/Edsall_intersections"

###################################
# Perform intersection
###################################
def intersection(intersect_main, intersect_second, main_name, second_name, output_path):
    '''
    intersect_main = the dataset that we wast to do the intersect with all the other dataset - this will be the cordinates in the output

    intersect_second = the dataset the we want to check if included in the main dataset
    '''  
    intersect = intersect_main.intersect(intersect_second, wao=True)
    intersect_df = intersect.to_dataframe(header=None)

    if 'var' in second_name:
        intersect_df.columns = [f'{main_name}_chr', f'{main_name}_start', f'{main_name}_end', f'{main_name}_flag_change_type',
                               f'{second_name}_chr', f'{second_name}_start', f'{second_name}_end', f'{second_name}_var', 'overlap']
    elif 'screen' in second_name:
        intersect_df.columns = [f'{main_name}_chr', f'{main_name}_start', f'{main_name}_end', f'{main_name}_flag_change_type',
                               f'{second_name}_chr', f'{second_name}_start', f'{second_name}_end', f'{second_name}_screen_id', 'overlap']
    else:
        # Default case if neither 'var' nor 'screen' is in the name
        intersect_df.columns = [f'{main_name}_chr', f'{main_name}_start', f'{main_name}_end', f'{main_name}_flag_change_type',
                               f'{second_name}_chr', f'{second_name}_start', f'{second_name}_end', f'{second_name}_more_info', 'overlap']

    #intersect_df = intersect_df[intersect_df['overlap'] > 0]

    print(f"Preformed intersection for {len(intersect_df)} from dataset {main_name} with dataset {second_name}")

    intersect_df.to_csv(f'{output_path}/{main_name}_intersect_with_{second_name}.csv', index=False)

    print(f'Results saved to: {output_path}/{main_name}_intersect_with_{second_name}.csv')

    return len(intersect_df)

# Run intersections
#count_99_open_human_and_chimp = intersection(open_human_and_chimp_bed, human_var_99_bed,'open_human_and_chimp','human_var_99',output_path)
#count_100_open_human_and_chimp = intersection(open_human_and_chimp_bed, human_var_100_bed, 'open_human_and_chimp', 'human_var_100', output_path)
#count_mpra_open_human_and_chimp = intersection(open_human_and_chimp_bed, human_MPRA_var_bed,'open_human_and_chimp', 'human_MPRA_var', output_path)
#count_screen_open_human_and_chimp = intersection(open_human_and_chimp_bed, fibro_screen_bed_filtered,'open_human_and_chimp', 'fibro_screen', output_path)
# count_screen_full_open_human_and_chimp = intersection(open_human_and_chimp_bed, fibro_screen_full_bed_filtered,'open_human_and_chimp', 'fibro_full_screen', output_path)
#count_screen_all_db_open_human_and_chimp = intersection(open_human_and_chimp_bed, fibro_screen_8_db_bed,'open_human_and_chimp', 'fibro_8_db_screen', output_path)
count_screen_all_cre_open_human_and_chimp = intersection(open_human_and_chimp_bed, fibro_screen_all_cre_bed,'open_human_and_chimp', 'fibro_all_cre_screen', output_path)


#count_99_diff_open_in_human = intersection(diff_open_in_human_bed, human_var_99_bed, 'diff_open_in_human','human_var_99' , output_path)
#count_100_diff_open_in_human= intersection(diff_open_in_human_bed, human_var_100_bed,'diff_open_in_human', 'human_var_100', output_path)
#count_mpra_diff_open_in_human = intersection(diff_open_in_human_bed, human_MPRA_var_bed, 'diff_open_in_human', 'human_MPRA_var', output_path)
#count_screen_diff_open_in_human = intersection(diff_open_in_human_bed, fibro_screen_bed_filtered,'diff_open_in_human', 'fibro_screen', output_path)
