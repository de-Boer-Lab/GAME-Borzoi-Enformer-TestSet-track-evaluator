"""
sequence_design.py -- build `enformer_borzoi_test_seqs.parquet` for the Full Track Evaluator.
 
This Evaluator benchmarks track predictions on the genomic regions that are held out
as TEST data by BOTH Enformer and Borzoi, so that neither of these models has seen
them during training.
 
The pipeline runs in three steps. Steps 1 and 3 are in this file; step 2 is bedtools
on the command line (see evaluator_data/README.md for details).
 
    Step 1  filter_enformer_bed()   Enformer BED -> test regions, extended to 196,608 bp
            filter_borzoi_bed()     Borzoi BED   -> fold3 (Borzoi's test set)
    Step 2  bedtools sort | merge on each, then bedtools intersect of the two
            -> enformer_borzoi_test_merged.bed  (13 regions;)
    Step 3  pull_sequences_from_bed()  fetch hg38 sequence per region -> parquet
 
COORDINATE CONVENTION
    Every coordinate here is 0-based, half-open [start, end): the region covers
    start .. end-1 and its length is end - start.
    This is BED's native convention and matches pysam's FastaFile.fetch() and
    pyBigWig's values().
 
    Regions range from ~9.7 kb to ~23 Mb.
    Variable length is intentional: it exercises how Predictors handle sequences
    longer or shorter than their native input size. A Predictor that cannot accept a
    given length is expected to return `prediction_request_failed` per the GAME spec.


# REQUIREMENTS
#     Run on a machine with:
#       - pandas, pyarrow (the parquet write pins engine='pyarrow')
#       - pysam, and an indexed hg38 FASTA at the path in pull_sequences_from_bed()
#       - bedtools on PATH for step 2
#     Input BED files and all output paths are hardcoded below and will need
#     updating for a different location.
"""
import pandas as pd
import pysam


def filter_enformer_bed():
    #Load in .bed files for Enformer and keep test set regions only and extend to 196,608 (Enformer input length)
    input_bed = "/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_game_dev/Evaluators/Full_track_evaluator/evaluator_data/enformer_human_hg38_sequences.bed"
    output_bed = "/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_game_dev/Evaluators/Full_track_evaluator/evaluator_data/enformer_human_hg38_sequences_test196kb.bed"
    EXTEND = 32768
    with open(input_bed) as infile, open(output_bed, "w") as outfile:
        for line in infile:
            if line.strip() == "" or line.startswith("#"):
                continue

            fields = line.strip().split("\t")
            if len(fields) < 4:
                continue

            chrom, start, end, label = fields[:4]

            # Keep only test entries
            if label != "test":
                continue

            start = int(start)
            end = int(end)

            # Extend each side by 32,768 bp
            new_start = start - EXTEND
            new_end = end + EXTEND

            # Write out updated BED line (preserve extra columns if they exist)
            new_fields = [chrom, str(new_start), str(new_end), label] + fields[4:]
            outfile.write("\t".join(new_fields) + "\n")

def filter_borzoi_bed():

    ##Load in .bed files for Borzoi and keep test set regions only
    input_bed = "/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_game_dev/Evaluators/Full_track_evaluator/evaluator_data/sequences_human_borzoi.bed"
    output_bed = "/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_game_dev/Evaluators/Full_track_evaluator/evaluator_data/sequences_human_borzoi_test.bed"

    with open(input_bed) as infile, open(output_bed, "w") as outfile:
        for line in infile:
            if line.strip() == "" or line.startswith("#"):
                continue

            fields = line.strip().split("\t")

            # Check if there is a 4th column and it's equal to "fold3"
            #Fold 3 is the borzoi test set
            if len(fields) >= 4 and fields[3] == "fold3":
                outfile.write(line)


def pull_sequences_from_bed():
    fasta_path = "/arc/project/st-cdeboer-1/iluthra/hg38.fa"
    genome = pysam.FastaFile(fasta_path)
    regions= pd.read_csv("/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_game_dev/Evaluators/Full_track_evaluator/evaluator_data/enformer_borzoi_test_merged.bed", sep="\t", header=None, names=["chrom", "start", "end"])

    sequences = []
    for i in range(0,len(regions)):
        chrom_current = regions['chrom'].iloc[i]
        start_current = regions['start'].iloc[i]
        end_current =regions['end'].iloc[i]
        seq = genome.fetch(chrom_current, start_current,  end_current)
        seq = seq.upper()
        print(len(seq))
        sequences.append(seq)

    regions['sequence'] = sequences
    regions["region"] = regions["chrom"] + ":" + regions["start"].astype(str) + "-" + regions["end"].astype(str)
    #Sequences are saved to .parquet
    regions.to_parquet("/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_game_dev/Evaluators/Full_track_evaluator/evaluator_data/enformer_borzoi_test_seqs.parquet", engine='pyarrow', compression='snappy')


if __name__ == "__main__":
    #Step 1:
    filter_enformer_bed()
    filter_borzoi_bed()

    #Step 2 Use bedtools to intersect the files
    # bedtools sort -i enformer_human_hg38_sequences_test196kb.bed > enformer_human_hg38_sequences_test196kb_sorted.bed

    # bedtools merge -i enformer_human_hg38_sequences_test196kb_sorted.bed > enformer_human_hg38_sequences_test196kb_merged.bed

    # wc -l enformer_human_hg38_sequences_test196kb_merged.bed

    # 85 enformer_human_hg38_sequences_test196kb_merged.bed

    # bedtools sort -i sequences_human_borzoi_test.bed > sequences_human_borzoi_test_sorted.bed

    # bedtools merge -i sequences_human_borzoi_test_sorted.bed > sequences_human_borzoi_test_merged.bed

    # wc -l sequences_human_borzoi_test_merged.bed

    # 46 sequences_human_borzoi_test_merged.bed

    # bedtools intersect -a enformer_human_hg38_sequences_test196kb_merged.bed -b sequences_human_borzoi_test_merged.bed > enformer_borzoi_test_merged.bed

    #Step 3 - uncomment after step 1 and 2 are done
    #pull_sequences_from_bed()