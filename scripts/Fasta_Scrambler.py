# Fasta_Scrambler.py

__author__ = 'Wilfried Guiblet'


from Bio import SeqIO
import random
import sys

def Scrambler(FASTA_FILE, OUTFILE):

	for fasta in SeqIO.parse(open(FASTA_FILE),'fasta'):
		name, sequence = fasta.id, str(fasta.seq)

		sequence = list(sequence)
		random.shuffle(sequence)
		sequence = "".join(sequence)

		OUTFILE.write('>'+name+'\n'+sequence+'\n')


def main():
	Scrambler(FASTA_FILE, OUTFILE)



FASTA_FILE = sys.argv[1]
OUTFILE = open(sys.argv[2], 'w+')


if __name__ == '__main__':
	main()
