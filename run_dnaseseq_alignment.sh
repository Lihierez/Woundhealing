sample_metadata_file=/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/DNase/Babbitt_PMID_9608722_DNase_fibroblasts/srr_list.txt

# read sample metadata
mapfile -t lines < <(tr -d '\r' < "$sample_metadata_file")

for srr in "${lines[@]}"; do
    echo "Processing: $srr"
    bsub -q short -e /home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/DNase/Babbitt_PMID_9608722_DNase_fibroblasts/log/log_${srr}.e.txt \
       -o /home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/DNase/Babbitt_PMID_9608722_DNase_fibroblasts/log/log_${srr}.o.txt \
       /home/labs/davidgo/lihier/wound_healing/scripts/dnaseseq_alignment.sh $srr
done

grep -l Successfully /home/labs/davidgo/Collaboration/USEFUL_DATASETS/Chromatin/DNase/Babbitt_PMID_9608722_DNase_fibroblasts/log/*.o.* | wc -l