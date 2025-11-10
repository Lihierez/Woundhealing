import pybedtools
import pandas as pd
import os

#Load SCREEN ficro data
fibro_screen = pd.read_csv('/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/ENCODE SCREEN/V4/cells/foreskin_fibroblast_male_newborn_ENCFF261OJD_ENCFF123FVI_ENCFF168UPV/lift_ENCFF261OJD_ENCFF123FVI_ENCFF168UPV.bed', 
                           sep='\t', header=None)

#adding columns names
new_col_names = fibro_screen.columns.tolist()
new_col_names[0] = 'chr'
new_col_names[1] = 'start'
new_col_names[2] = 'end'
new_col_names[8] = 'classification'
fibro_screen.columns = new_col_names

#filtering out 'Low-DNase'
fibro_screen_filter = fibro_screen[fibro_screen['classification'] != 'Low-DNase']

# Create a copy for BED format
screen_bed_df = fibro_screen_filter[["chr", "start", "end","classification"]].copy()
screen_bed_df["start"] = screen_bed_df["start"].map(int) - 1  # zero-based
screen_bed_df["end"] = screen_bed_df["end"].map(int)
fibro_screen_bed = pybedtools.BedTool.from_dataframe(screen_bed_df)

# Load Human MPRA data
oligos = pd.read_csv(f'/home/labs/davidgo/Collaboration/humanMPRA/top_candidates/chondrocytes/humanMPRA_annotations_v3.csv',
                     #usecols=range(0, 25),
                     header=0)
print('Number of oligos in hMPRA:', len(oligos))
oligos = oligos.drop_duplicates(subset=["oligo"], keep = "first") #There are several HH oligos which are duplicated
print('Number of oligos in hMPRA without duplicates:', len(oligos))
oligos_bed_df = oligos[["chromosome","start","end","oligo"]]
oligos_bed_df.loc[:,"start"] = oligos_bed_df["start"].map(int) # already zero-based - Make sure with Simon!!
oligos_bed_df.loc[:,"end"] = oligos_bed_df["end"].map(int)
oligos_bed_df=oligos_bed_df.sort_values(['chromosome','start'], ascending = [True, True])
oligos_bed = pybedtools.BedTool.from_dataframe(oligos_bed_df)

# Perform intersection
intersect = fibro_screen_bed.intersect(oligos_bed, wao=True)
intersect_df = intersect.to_dataframe(header=None)

# Assign meaningful column names to intersection result
# Columns from fibro_screen_bed: chr, start, end, classification
# Columns from oligos_bed: chromosome, start, end, oligo
# Plus overlap column from wao=True
intersect_df.columns = ['screen_chr', 'screen_start', 'screen_end', 'classification',
                       'oligo_chr', 'oligo_start', 'oligo_end', 'oligo', 'overlap']

# Filter out non-overlapping entries (overlap = 0 means no intersection)
intersect_df = intersect_df[intersect_df['overlap'] > 0]

print(f"Found {len(intersect_df)} intersections")
print(intersect_df.head())

output_path=f"/home/labs/davidgo/lihier/wound_healing/tables/fibro_HMPRA_screen_intersect.csv"

intersect_df.to_csv(output_path)

print(f"Results saved to: {output_path}")

print("\nSummary:")
print(f"Total intersections: {len(intersect_df)}")
print(f"Unique oligos with intersections: {intersect_df['oligo'].nunique()}")
print(f"Unique screen regions with intersections: {len(intersect_df[['screen_chr', 'screen_start', 'screen_end']].drop_duplicates())}")