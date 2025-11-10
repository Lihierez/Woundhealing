import pybedtools
import pandas as pd
import os

#Load SCREEN fibro data
fibro_screen = pd.read_csv('/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/ENCODE SCREEN/V4/cells/foreskin_fibroblast_male_newborn_ENCFF261OJD_ENCFF123FVI_ENCFF168UPV/lift_ENCFF261OJD_ENCFF123FVI_ENCFF168UPV.bed', 
                           sep='\t', header=None)

#adding columns names
new_col_names = fibro_screen.columns.tolist()
new_col_names[0] = 'chr'
new_col_names[1] = 'start'
new_col_names[2] = 'end'
new_col_names[8] = 'classification'
fibro_screen.columns = new_col_names

# Load Human variants data
human_var = pd.read_csv('/home/labs/davidgo/Collaboration/Tomas_Apes_Catalog_parsing_6/FILTER_INCLUSIVE_STRICT_6/INDEL_filtered/catalog2.bed',
                       sep='\s+', header=None, engine='python')
human_var.columns = ['chromosome', 'start', 'end', 'variant']
print('Number of variance:', len(human_var))
print(human_var.head())

human_var_bed_df = human_var.copy()
human_var_bed_df.loc[:,"start"] = human_var_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
human_var_bed_df.loc[:,"end"] = human_var_bed_df["end"].map(int)
human_var_bed_df=human_var_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
human_var_bed = pybedtools.BedTool.from_dataframe(human_var_bed_df)

output_path = "/home/labs/davidgo/lihier/wound_healing/tables/"

# Perform intersection
def intersection(classifications_to_drop, human_var_bed, output_path):
    # Handle both single string and list inputs
    if isinstance(classifications_to_drop, str):
        classifications_to_drop = [classifications_to_drop]
    
    # Filter the original DataFrame
    fibro_screen_filter = fibro_screen[~fibro_screen['classification'].isin(classifications_to_drop)]
    
    # Create a new BED object from the filtered DataFrame
    screen_bed_filtered_df = fibro_screen_filter[["chr", "start", "end", "classification"]].copy()
    screen_bed_filtered_df["start"] = screen_bed_filtered_df["start"].map(int) - 1  # zero-based
    screen_bed_filtered_df["end"] = screen_bed_filtered_df["end"].map(int)
    fibro_screen_bed_filtered = pybedtools.BedTool.from_dataframe(screen_bed_filtered_df)
    
    # Now use the FILTERED BedTool for intersection
    intersect = fibro_screen_bed_filtered.intersect(human_var_bed, wao=True)
    intersect_df = intersect.to_dataframe(header=None)

    # Assign meaningful column names to intersection result
    intersect_df.columns = ['screen_chr', 'screen_start', 'screen_end', 'classification',
                        'human_var_bed_chr', 'human_var_bed_start', 'human_var_bed_end', 'variant', 'overlap']

    # Filter out non-overlapping entries (overlap = 0 means no intersection)
    intersect_df = intersect_df[intersect_df['overlap'] > 0]

    print(f"Found {len(intersect_df)} intersections")
    print(intersect_df.head())

    classifications_str = "_".join(classifications_to_drop)
    intersect_df.to_csv(f'{output_path}/fibroSCREEN_HumanVar_intersect_without_{classifications_str}.csv')

    print(f"Results saved to: {output_path}/fibroSCREEN_HumanVar_intersect_without_{classifications_str}.csv")

    print("\nSummary:")
    print(f"Total intersections (without classifications: {classifications_to_drop}): {len(intersect_df)}")

# Run intersections
without_low_dnase_intersection = intersection(['Low-DNase'], human_var_bed, output_path)
without_lowdnase_and_caonly_intersection = intersection(['Low-DNase', 'CA-only'], human_var_bed, output_path)