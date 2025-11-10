
genome=/home/labs/davidgo/lihier/references/bowtie1/hg19
# input_fastq=$1
input_fastq=SRR5371573

curr_folder="/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/DNase/Babbitt_PMID_9608722_DNase_fibroblasts/alignment_"$input_fastq"/"
fastq_folder="/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/DNase/Babbitt_PMID_9608722_DNase_fibroblasts/"
mkdir -p $curr_folder

bowtie -v 0 -m 1 -l 20 -p 8 -S \
  "$genome" \
  "${fastq_folder}${input_fastq}.fastq" \
  "${curr_folder}${input_fastq}_tier1.sam"

samtools view -f 4 -b $curr_folder$input_fastq"_tier1.sam" > $curr_folder"unmapped.bam"
samtools bam2fq $curr_folder"unmapped.bam" > $curr_folder"unmapped.fastq"

bowtie -v 1 -m 1 -l 20 -p 8 -S \
  $genome \
  $curr_folder"unmapped.fastq" \
  $curr_folder$input_fastq"_tier2.sam"

# Convert both SAMs to BAM
samtools view -bS $curr_folder$input_fastq"_tier1.sam" > $curr_folder$input_fastq"_tier1.bam"
samtools view -bS $curr_folder$input_fastq"_tier2.sam" > $curr_folder$input_fastq"_tier2.bam"

# Merge the BAMs
samtools merge $curr_folder$input_fastq"_combined.bam" $curr_folder$input_fastq"_tier1.bam" $curr_folder$input_fastq"_tier2.bam"

# Sort and index
samtools sort -o $curr_folder$input_fastq"_combined.sorted.bam" $curr_folder$input_fastq"_combined.bam"
mv $curr_folder$input_fastq"_combined.sorted.bam" $curr_folder$input_fastq"_combined.bam"
samtools index $curr_folder$input_fastq"_combined.bam"

