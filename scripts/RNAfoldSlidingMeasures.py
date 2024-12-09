# RNAfoldSlidingMeasures.py
  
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
        #return([ss,mfe])
        return(mfe)



def ComputeGCcontent(fastafile, windowsize, rollavg):
        GCcontent_dict = {}
        Gcontent_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)
                sequence = sequence.strip()

                if fasta.id not in GCcontent_dict:
                        Gcontent_dict[fasta.id] = []
                        GCcontent_dict[fasta.id] = []
                        window_start = 0
                        window_end = windowsize 
                        Position_list = []

                        while window_end < len(sequence):
                                Gcontent_window = sequence[window_start:window_end].upper().count('G') / float(windowsize)
                                GCcontent_window = Gcontent_window + sequence[window_start:window_end].upper().count('C') / float(windowsize)
                                Gcontent_dict[fasta.id].append(Gcontent_window)
                                GCcontent_dict[fasta.id].append(GCcontent_window)
                                window_center = float(window_start) +  int(float(windowsize)/ 2) + 1
                                Position_list.append(window_center)
                                window_start += 1
                                window_end += 1

                else:
                        print('Duplicate FASTA ID')

        Gcontent = pd.DataFrame.from_dict(Gcontent_dict)
        GCcontent = pd.DataFrame.from_dict(GCcontent_dict)
        Gcontent.index = Position_list
        GCcontent.index = Position_list
        Gcontent['Total_Gcontent'] = Gcontent.mean(axis=1)
        GCcontent['Total_GCcontent'] = GCcontent.mean(axis=1)

        #for col in GCcontent.columns:
        #        GCcontent[col] = GCcontent[col].rolling(rollavg, center = True).mean()
        return [Gcontent,GCcontent]


def ComputeMFE(fastafile, windowsize, rollavg, g4, colnames):
        MFE_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)
                sequence = sequence.strip()

                if fasta.id not in MFE_dict:
                        MFE_dict[fasta.id] = []
                        Position_list = []
                        start = 0
                        end = start + int(windowsize) 

                        while end < len(sequence):
                                sub_window = sequence[start:end]
                                MFE_dict[fasta.id].append(MFE(sub_window, g4))
                                window_center = float(start) +  int(float(windowsize) / 2) + 1
                                Position_list.append(window_center)
                                start += 1
                                end += 1

        MFE_result = pd.DataFrame.from_dict(MFE_dict)
        MFE_result.index = Position_list
        MFE_result[colnames] = MFE_result.mean(axis=1)
        #for col in MFE.columns:
        #        MFE[col] = MFE[col].rolling(rollavg, center = True).mean()
        return MFE_result


def compute_z_score(fastafile, windowsize, rollavg, g4, colnames, num_randomizations=100):
        Zscore_dict = {}

        for fasta in SeqIO.parse(open(fastafile),'fasta'):
                sequence = str(fasta.seq)
                sequence = sequence.strip()

                if fasta.id not in Zscore_dict:
                        Zscore_dict[fasta.id] = []    
                        Position_list = []
                        start = 0
                        end = start + int(windowsize) 

                        while end < len(sequence):
                                sub_window = sequence[start:end]
                                # Compute the minimum free energy (MFE) of the original sequence
                                original_mfe = MFE(sub_window, g4)
                                #print(sub_window, original_mfe)
                                # Generate random sequences and compute their MFEs
                                randomized_mfes = []

                                for _ in range(num_randomizations):
                                        # Randomly shuffle the sequence
                                        randomized_seq = ''.join(random.sample(sub_window, len(sub_window)))
                                        mfe = MFE(randomized_seq, g4)
                                        randomized_mfes.append(mfe)
                                
                                # Calculate the mean and standard deviation of the randomized MFEs
                                mean_mfe = np.mean(randomized_mfes)
                                stddev_mfe = np.std(randomized_mfes)
                                #print(original_mfe, mean_mfe)
                                # Compute the z-score
                                z_score = (original_mfe - mean_mfe) / stddev_mfe if stddev_mfe != 0 else np.nan
                                Zscore_dict[fasta.id].append(z_score)
                                #print(original_mfe, mean_mfe, stddev_mfe, z_score)
                                window_center = float(start) +  int(float(windowsize) / 2) + 1
                                Position_list.append(window_center)
                                start += 1
                                end += 1

        Zscore = pd.DataFrame.from_dict(Zscore_dict)
        Zscore.index = Position_list
        Zscore[colnames] = Zscore.mean(axis=1)
        #for col in Zscore.columns:
        #        Zscore[col] = Zscore[col].rolling(rollavg, center = True).mean()
        return Zscore


def main():

        parser = argparse.ArgumentParser()
        parser.add_argument('--FastaFile', type=str, required=True)
        #parser.add_argument('--FastaFileScrambled', type=str, required=True)
        parser.add_argument('--WindowSize', type=int, required=True)
        parser.add_argument('--RollAvg', type=int, required=True)
        parser.add_argument('--OutFile', type=str, required=True)

        args = parser.parse_args()
        [Gcontent,GCcontent] = ComputeGCcontent(args.FastaFile, args.WindowSize, args.RollAvg)
        print('GCcontent done')
        MFE = ComputeMFE(args.FastaFile, args.WindowSize, args.RollAvg, 0, 'Total_MFE')
        MFE_G4 = ComputeMFE(args.FastaFile, args.WindowSize, args.RollAvg, 1, 'Total_MFE_G4')
        #MFE_Scrambled = ComputeMFE(args.FastaFileScrambled, args.WindowSize, args.RollAvg)
        print('MFE done')
        ZScore = compute_z_score(args.FastaFile, args.WindowSize, args.RollAvg, 0, 'Total_ZScore')
        ZScore_G4 = compute_z_score(args.FastaFile, args.WindowSize, args.RollAvg, 1, 'Total_ZScore_G4')
        print('ZScore done')

        #print(GCcontent)
        #print(MFE)
        #print(MFE_G4)
        #print(ZScore)
        #print(ZScore_G4)

        result = pd.concat([Gcontent, GCcontent, MFE, MFE_G4, ZScore, ZScore_G4], axis=1, join='outer')
        result = result.sort_index()
        result[['Total_Gcontent','Total_GCcontent','Total_MFE', 'Total_MFE_G4', 'Total_ZScore', 'Total_ZScore_G4']].to_csv(args.OutFile)

if __name__ == '__main__':
        main()


