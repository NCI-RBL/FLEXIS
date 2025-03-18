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


def MFE(seq, g4):
        # create new fold_compound object
        model_details = RNA.md()
        model_details.gquad = g4
        fc = RNA.fold_compound(seq, model_details)
        # compute minimum free energy (mfe) and corresponding structure
        (ss, mfe) = fc.mfe()
        return([ss,mfe])
        #return(mfe)

def compute_z_score(fastafile, g4, colnames, num_randomizations=100):
        Zscore_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)
                
                # Compute the minimum free energy (MFE) of the original sequence
                original_mfe = MFE(sequence, g4)[1]
                
                # Generate random sequences and compute their MFEs
                randomized_mfes = []
                for _ in range(num_randomizations):
                        # Randomly shuffle the sequence
                        randomized_seq = ''.join(random.sample(sequence, len(sequence)))
                        mfe = MFE(randomized_seq, g4)[1]
                        randomized_mfes.append(mfe)
                
                # Calculate the mean and standard deviation of the randomized MFEs
                mean_mfe = np.mean(randomized_mfes)
                stddev_mfe = np.std(randomized_mfes)
                
                # Compute the z-score
                z_score = (original_mfe - mean_mfe) / stddev_mfe if stddev_mfe != 0 else float('inf')

                if fasta.id not in Zscore_dict:
                        Zscore_dict[fasta.id] = z_score                


        Zscore = pd.DataFrame.from_dict(Zscore_dict, orient='index')
        Zscore.columns = [colnames]
        return Zscore

def ComputeGCcontent(fastafile):
        GCcontent_dict = {}
        Gcontent_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)

                Gcontent = sequence.upper().count('G') / float(len(sequence))
                GCcontent = Gcontent + sequence.upper().count('C') / float(len(sequence))

                if fasta.id not in GCcontent_dict:
                        GCcontent_dict[fasta.id] = [GCcontent]
                        Gcontent_dict[fasta.id] = [Gcontent]
                else:
                    print('Error: duplicate coordinates')
                    break

        Gcontent = pd.DataFrame.from_dict(Gcontent_dict, orient='index')
        Gcontent.columns = ['Gcontent']
        GCcontent = pd.DataFrame.from_dict(GCcontent_dict, orient='index')
        GCcontent.columns = ['GCcontent']
        return [Gcontent, GCcontent]

def ComputeMFE(fastafile, colnames):
        MFE_dict = {}
        g4_out = open(fastafile+'.g4', 'w+')

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)
                

                if fasta.id not in MFE_dict:
                        MFE_noG4 = MFE(sequence, 0)
                        MFE_G4 = MFE(sequence, 1)
                        MFE_dict[fasta.id] = [MFE_noG4[1], MFE_G4[1]]
                        
                        if '+' in MFE_G4[0]:
                                #print(MFE_G4[0])
                                g4_out.write(str(fasta.id) + '\t' + str(MFE_G4[0])+'\n')

                else:
                    print('Error: duplicate coordinates')
                    break

        MFE_values = pd.DataFrame.from_dict(MFE_dict, orient='index')
        MFE_values.columns = colnames
        return MFE_values

def main():

        parser = argparse.ArgumentParser()
        parser.add_argument('--FastaFile', type=str, required=True)
        #parser.add_argument('--FastaFileScrambled', type=str, required=True)
        parser.add_argument('--OutFile', type=str, required=True)

        args = parser.parse_args()
        [Gcontent, GCcontent] = ComputeGCcontent(args.FastaFile)
        MFE = ComputeMFE(args.FastaFile, ['MFE', 'MFE_G4'])
        #MFE_Scrambled = ComputeMFE(args.FastaFileScrambled, ['MFE_scrambled', 'MFE_G4_scrambled'])
        Zscore = compute_z_score(args.FastaFile, 0, 'Zscore')
        Zscore_G4 = compute_z_score(args.FastaFile, 1, 'Zscore_G4')

        result = pd.concat([Gcontent, GCcontent, MFE, Zscore, Zscore_G4], axis=1, join='outer')
        result.to_csv(args.OutFile)

if __name__ == '__main__':
        main()


