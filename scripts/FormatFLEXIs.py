# FormatFLEXIs.py

__author__ = 'Wilfried Guiblet'

import sys

infile = open(sys.argv[1], 'rt')
outfile = open(sys.argv[2], 'w+')

for line in infile:
	GeneName, tag1, tag2, TranscriptID, coordinates, strand = line.strip().split('\t')
	chrom, coordinates = coordinates.split(':')
	start, end = coordinates.split('-')
	strand = strand.replace('STRAND=', '')
	outfile.write(f"{chrom}\t{start}\t{end}\t{GeneName}\t{TranscriptID}\t{strand}\n")
