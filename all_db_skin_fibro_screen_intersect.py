import pybedtools
import pandas as pd
import os

###################################
#Load SCREEN fibro data
###################################
fibro_screen = pd.read_csv('/home/labs/davidgo/lihier/wound_healing/tables/screen_skin_fibroblasts_all_db.csv', sep='\t')


screen_bed_filtered_df = fibro_screen[["chr", "start", "end", "screen_class"]].copy()
screen_bed_filtered_df["start"] = screen_bed_filtered_df["start"].map(int) # already zero-based --> data downloaded from screen
screen_bed_filtered_df["end"] = screen_bed_filtered_df["end"].map(int)
fibro_screen_bed_filtered = pybedtools.BedTool.from_dataframe(screen_bed_filtered_df)

###################################
# Load Human variants data
###################################
human_var_99= pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_5/Human_derived_0.3_genotyped_good_samples3_with_gnomad_0_99/INDEL_filtered/catalog.bed', sep='\t', header= None)
human_var_99= human_var_99.iloc[:,:-1]
human_var_99.columns = ['chromosome', 'start', 'end', 'variant']
print(f'Human variances in 99%: {len(human_var_99)}')

human_var_95 = pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_6/FILTER_INCLUSIVE_STRICT_6/INDEL_filtered/catalog2.bed',
                       sep='\s+', header= None, engine='python')
human_var_95.columns = ['chromosome', 'start', 'end', 'variant']
print(f'Human variances in 95%: {len(human_var_95)}')

human_var_99_bed_df = human_var_99.copy()
human_var_99_bed_df.loc[:,"start"] = human_var_99_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_var_99_bed_df.loc[:,"end"] = human_var_99_bed_df["end"].map(int)
human_var_99_bed_df=human_var_99_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_var_99_bed = pybedtools.BedTool.from_dataframe(human_var_99_bed_df)

human_var_95_bed_df = human_var_95.copy()
human_var_95_bed_df.loc[:,"start"] = human_var_95_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_var_95_bed_df.loc[:,"end"] = human_var_95_bed_df["end"].map(int)
human_var_95_bed_df=human_var_95_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_var_95_bed = pybedtools.BedTool.from_dataframe(human_var_95_bed_df)

human_MPRA_var = pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_6/FILTER_INCLUSIVE_STRICT_6/sequences/sequence_variants.bed',
                       sep='\s+', header=None, engine='python', skiprows=1)
human_MPRA_var.columns = ['chromosome', 'start', 'end', 'variant']
print(f'MPRA human variances: {len(human_MPRA_var)}')

human_MPRA_var_bed_df = human_MPRA_var.copy()
human_MPRA_var_bed_df.loc[:,"start"] = human_MPRA_var_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_MPRA_var_bed_df.loc[:,"end"] = human_MPRA_var_bed_df["end"].map(int)
human_MPRA_var_bed_df=human_MPRA_var_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_MPRA_var_bed = pybedtools.BedTool.from_dataframe(human_MPRA_var_bed_df)

output_path = "/home/labs/davidgo/lihier/wound_healing/tables/"

###################################
# Perform intersection
###################################
def intersection(human_var_bed, dataset_name, output_path):  
    intersect = fibro_screen_bed_filtered.intersect(human_var_bed, wao=True)
    intersect_df = intersect.to_dataframe(header=None)

    intersect_df.columns = ['screen_chr', 'screen_start', 'screen_end', 'screen_class',
                        'human_var_bed_chr', 'human_var_bed_start', 'human_var_bed_end', 'variant', 'overlap']

    intersect_df = intersect_df[intersect_df['overlap'] > 0]

    print(f"Found {len(intersect_df)} intersections for {dataset_name}")

    intersect_df.to_csv(f'{output_path}/fibroSCREEN_{dataset_name}_intersect.csv', index=False)

    print(f'Results saved to: {output_path}/fibroSCREEN_{dataset_name}_intersect.csv')

    return len(intersect_df)

# Run intersections with dataset names
count_99 = intersection(human_var_99_bed, "all_db_human_var_99", output_path)
count_95 = intersection(human_var_95_bed, "all_db_human_var_95", output_path)
count_mpra = intersection(human_MPRA_var_bed, "all_db_human_MPRA_var", output_path)