# DiffExpToBed.py


import pandas as pd
import numpy as np
import sys

# Input and output file paths
input_file = sys.argv[1]
output_file = sys.argv[2]

# Load the data
data = pd.read_csv(input_file, sep="\t", skiprows=1)

# Prepare BED data
bed_data_upregulated = []
bed_data_downregulated = []


for index, row in data.iterrows():
    # Split the first column (e.g., "chr11_6527993_6528193_-")
    chrom, start, end, strand = row[0].split("_")

    # Prepare the bed line [chromosome, start, end, name, score, strand]
    bed_line = [chrom, start, end, row[1], ".", strand]  # row[1] as the name (e.g., baseMean)

    padj = float(row[6])
    logP = -np.log10(padj)
    log2FoldChange = float(row[2])
    logFC_cutoff = 1
    pval_cutoff = 0.05

    if padj < pval_cutoff and log2FoldChange > logFC_cutoff :
        bed_data_upregulated.append(bed_line)

    elif padj < pval_cutoff and log2FoldChange < logFC_cutoff :
        bed_data_downregulated.append(bed_line)


# Write to BED file
with open(output_file+'.upregulated.bed', "w") as f:
    for line in bed_data_upregulated:
        f.write("\t".join(map(str, line)) + "\n")

with open(output_file+'.downregulated.bed', "w") as f:
    for line in bed_data_downregulated:
        f.write("\t".join(map(str, line)) + "\n")