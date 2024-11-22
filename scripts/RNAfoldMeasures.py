# RNAfoldMeasures.py
  
__author__ = 'Wilfried Guiblet'



import pandas as pd
import itertools
import sys
import re
import argparse
import numpy as np
import RNA
from Bio import SeqIO
import random

def MFE_flat(seq):
        # compute minimum free energy (MFE) and corresponding structure
        (ss, mfe) = RNA.fold(seq)
        return(mfe)


def MFE_oriented(seq):
        # create new fold_compound object
        fc = RNA.fold_compound(seq)
        # compute minimum free energy (mfe) and corresponding structure
        (ss, mfe) = fc.mfe()
        return(mfe)

def compute_z_score(fastafile, num_randomizations=100):
        Zscore_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)



                # Compute the minimum free energy (MFE) of the original sequence
                original_mfe = MFE_flat(sequence)
                
                # Generate random sequences and compute their MFEs
                randomized_mfes = []
                for _ in range(num_randomizations):
                        # Randomly shuffle the sequence
                        randomized_seq = ''.join(random.sample(sequence, len(sequence)))
                        mfe = MFE_flat(randomized_seq)
                        randomized_mfes.append(mfe)
                
                # Calculate the mean and standard deviation of the randomized MFEs
                mean_mfe = np.mean(randomized_mfes)
                stddev_mfe = np.std(randomized_mfes)
                
                # Compute the z-score
                z_score = (original_mfe - mean_mfe) / stddev_mfe if stddev_mfe != 0 else float('inf')

                if fasta.id not in Zscore_dict:
                        Zscore_dict[fasta.id] = z_score                


        Zscore = pd.DataFrame.from_dict(Zscore_dict, orient='index')
        Zscore.columns = ['Zscore']
        return Zscore

def ComputeGCcontent(fastafile):
        GCcontent_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)

                GCcontent = sequence.upper().count('G') / float(len(sequence))
                GCcontent += sequence.upper().count('C') / float(len(sequence))

                if fasta.id not in GCcontent_dict:
                        GCcontent_dict[fasta.id] = [GCcontent]
                else:
                    print('Error: duplicate coordinates')
                    break

        GCcontent = pd.DataFrame.from_dict(GCcontent_dict, orient='index')
        GCcontent.columns = ['GCcontent']
        return GCcontent

def ComputeMFE(fastafile, colnames):
        MFE_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)

                if fasta.id not in MFE_dict:
                        MFE_dict[fasta.id] = [MFE_flat(sequence), MFE_oriented(sequence)]
                else:
                    print('Error: duplicate coordinates')
                    break

        MFE = pd.DataFrame.from_dict(MFE_dict, orient='index')
        MFE.columns = colnames
        return MFE

def main():

        parser = argparse.ArgumentParser()
        parser.add_argument('--FastaFile', type=str, required=True)
        parser.add_argument('--FastaFileScrambled', type=str, required=True)
        parser.add_argument('--OutFile', type=str, required=True)

        args = parser.parse_args()
        GCcontent = ComputeGCcontent(args.FastaFile)
        MFE = ComputeMFE(args.FastaFile, ['MFE_flat', 'MFE_oriented'])
        MFE_Scrambled = ComputeMFE(args.FastaFileScrambled, ['MFE_scrambled_flat', 'MFE_scrambled_oriented'])
        MFE = ComputeMFE(args.FastaFile, ['MFE_flat', 'MFE_oriented'])
        Zscore = compute_z_score(args.FastaFile)

        result = pd.concat([GCcontent, MFE, MFE_Scrambled, Zscore], axis=1, join='outer')
        result.to_csv(args.OutFile)

if __name__ == '__main__':
        main()


