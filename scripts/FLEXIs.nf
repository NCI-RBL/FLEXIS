"""
Author : Wilfried Guiblet

* Overview *
- Call ELI and NLI from COLA-SEQ

* Requirements *
- TBD

"""


// Necessary for syntax
nextflow.enable.dsl=2


// Create channels from the input paths
//rawfiles_ch = Channel.fromList(params.rawfilesnames)
samplefiles_ch = Channel.fromList(params.samplenames)

// Create a channel with a unique value. Useful for processes that do not iterate through multiple samples.
unique_ch = Channel.fromList(['unique'])



process PeakCalling {
    """
    Call peaks with lanceotron
    """

    input:
        val samplefile

    output:
        val samplefile

    shell:
        """
        #samtools merge !{params.rawfiles}/!{samplefile}.merged.bam !{params.rawfiles}/!{samplefile}.bam -@ 64
        #samtools index !{params.rawfiles}/!{samplefile}.merged.bam

        #bamCoverage --filterRNAstrand forward --bam !{params.rawfiles}/!{samplefile}.merged.bam -o !{params.rawfiles}/!{samplefile}_forward.bw --extendReads -bs 1 --normalizeUsing RPKM
        #bamCoverage --filterRNAstrand reverse --bam !{params.rawfiles}/!{samplefile}.merged.bam -o !{params.rawfiles}/!{samplefile}_reverse.bw --extendReads -bs 1 --normalizeUsing RPKM
        #lanceotron callPeaks --threshold 500 --window 50 --format Bed --skipheader !{params.rawfiles}/!{samplefile}_forward.bw -f !{params.resultdir}/
        #lanceotron callPeaks --threshold 500 --window 50 --format Bed --skipheader !{params.rawfiles}/!{samplefile}_reverse.bw -f !{params.resultdir}/

        lanceotron callPeaks --threshold 100 --window 50 --format Bed --skipheader !{params.rawfiles}/!{samplefile}_forward.bw -f !{params.resultdir}/
        lanceotron callPeaks --threshold 100 --window 50 --format Bed --skipheader !{params.rawfiles}/!{samplefile}_reverse.bw -f !{params.resultdir}/

        """

}

process Intersect {
    """
    Intersect peaks with 5' UTR
    """

    input:
        val samplefile

    output:
        val samplefile

    shell:
        """
        bedtools intersect -wa -wb -a !{params.resultdir}/!{samplefile}_forward_L-tron.bed -b !{params.refdir}/mm10.NCBI_RefSeq.UCSC.5UTR.minus.bed  | bedtools intersect -v -wa -a - -b !{params.refdir}/blacklist.bed > !{params.resultdir}/!{samplefile}.5UTR.plus.intersect
        bedtools intersect -wa -wb -a !{params.resultdir}/!{samplefile}_reverse_L-tron.bed -b !{params.refdir}/mm10.NCBI_RefSeq.UCSC.5UTR.plus.bed  | bedtools intersect -v -wa -a - -b !{params.refdir}/blacklist.bed > !{params.resultdir}/!{samplefile}.5UTR.minus.intersect
        """

}


process MFE_Sliding {

    """
    Make windows and compute sliding MFE and GC content
    """

    input:
        val samplefile

    output:
        val samplefile

    shell:
        """

        cat !{params.resultdir}/!{samplefile}.5UTR.plus.intersect !{params.resultdir}/!{samplefile}.5UTR.minus.intersect | cut -f 1-6 | sort | uniq | awk '{print \$3-\$2}' > !{params.resultdir}/!{samplefile}.5UTR.lengths

        awk -v OFS='\t' '{ center = int(\$2 + (\$3-\$2)/2) ; print \$1,center-100,center+100,"peak",\$8,\$9}' !{params.resultdir}/!{samplefile}.5UTR.plus.intersect | sort | uniq > !{params.resultdir}/!{samplefile}.5UTR.bed
        awk -v OFS='\t' '{ center = int(\$2 + (\$3-\$2)/2) ; print \$1,center-100,center+100,"peak",\$8,\$9}' !{params.resultdir}/!{samplefile}.5UTR.minus.intersect | sort | uniq >> !{params.resultdir}/!{samplefile}.5UTR.bed

        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/!{samplefile}.5UTR.bed > !{params.resultdir}/!{samplefile}.5UTR.fa
        bedtools shuffle -noOverlapping -excl !{params.refdir}/blacklist.bed -incl !{params.refdir}/mm10.NCBI_RefSeq.UCSC.5UTR.bed -seed 1 -i !{params.resultdir}/!{samplefile}.5UTR.bed -g !{params.refdir}/mm10.genome > !{params.resultdir}/!{samplefile}.5UTR.shuff.bed
        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/!{samplefile}.5UTR.shuff.bed > !{params.resultdir}/!{samplefile}.5UTR.shuff.fa

        #python !{params.workdir}/scripts/Fasta_Scrambler.py !{params.resultdir}/!{samplefile}.5UTR.fa !{params.resultdir}/!{samplefile}.5UTR.scrambled.fa
        python !{params.workdir}/scripts/RNAfoldSlidingMeasures.py --FastaFile !{params.resultdir}/!{samplefile}.5UTR.fa --WindowSize 21 --RollAvg 3 --OutFile !{params.resultdir}/!{samplefile}.5UTR.MFE.sliding.csv
        python !{params.workdir}/scripts/RNAfoldSlidingMeasures.py --FastaFile !{params.resultdir}/!{samplefile}.5UTR.shuff.fa --WindowSize 21 --RollAvg 3 --OutFile !{params.resultdir}/!{samplefile}.5UTR.shuff.MFE.sliding.csv

        """

}


process Bam2bed {

    """
    Bam 2 Bed
    """

    input:
        val samplefile

    output:
        val samplefile

    shell:
        """
        bedtools bamtobed -i !{params.rawfiles}/!{samplefile}.merged.bam >  !{params.resultdir}/!{samplefile}.bed
        """

}


process DiffExp {

    """
    Counts and Different Expression analysis with DESeq2
    """

    input:
        val uniq

    output:
        val uniq

    shell:
        """
        # Concatenate all BED files
        awk -v OFS='\t' '{print \$0,"peak","0","+"}' !{params.resultdir}/dedNA_*_reverse_L-tron.bed > !{params.resultdir}/all_peaks.bed
        awk -v OFS='\t' '{print \$0,"peak","0","-"}' !{params.resultdir}/dedNA_*_forward_L-tron.bed >> !{params.resultdir}/all_peaks.bed
        bedtools sort -i !{params.resultdir}/all_peaks.bed > !{params.resultdir}/all_peaks_sorted.bed


        # Merge overlapping regions
        bedtools merge -s -c 6,6 -o distinct,count -i !{params.resultdir}/all_peaks_sorted.bed | awk -v OFS='\t' '{print \$1,\$2,\$3,"merged_peak","0",\$4,\$5}' | bedtools sort -i - > !{params.resultdir}/merged_peaks.bed
        #bedtools intersect -s -wa -wb -a !{params.resultdir}/merged_peaks.bed -b !{params.refdir}/gencode.vM23.annotation.UTR.protein_coding.bed | bedtools intersect -v -wa -a - -b !{params.refdir}/blacklist.bed | awk -v OFS='\t' '{ center = int(\$2 + (\$3-\$2)/2) ; print \$1,\$2,\$3,\$11,\$5,\$6 }'  | bedtools sort -i - > !{params.resultdir}/merged_peaks.5UTR.bed 
        bedtools intersect -s -wa -wb -a !{params.resultdir}/merged_peaks.bed -b !{params.refdir}/mm10.NCBI_RefSeq.UCSC.5UTR.bed| bedtools intersect -v -wa -a - -b !{params.refdir}/blacklist.bed | awk -v OFS='\t' '{ center = int(\$2 + (\$3-\$2)/2) ; print \$1,\$2,\$3,\$11,\$5,\$6 }'  | bedtools sort -i - > !{params.resultdir}/merged_peaks.5UTR.bed 
        bedtools merge -s -c 4,5,6 -o distinct,distinct,distinct -i !{params.resultdir}/merged_peaks.5UTR.bed > !{params.resultdir}/merged_peaks.5UTR.collapsed.bed 
        bedtools annotate -counts -s -i !{params.resultdir}/merged_peaks.5UTR.collapsed.bed  -files !{params.resultdir}/dedNA_EV1.bed !{params.resultdir}/dedNA_EV2.bed !{params.resultdir}/dedNA_EV3.bed !{params.resultdir}/dedNA_EV4.bed !{params.resultdir}/dedNA_EV5.bed !{params.resultdir}/dedNA_WC1.bed !{params.resultdir}/dedNA_WC2.bed !{params.resultdir}/dedNA_WC3.bed !{params.resultdir}/dedNA_WC4.bed !{params.resultdir}/dedNA_WC5.bed > !{params.resultdir}/merged_peaks.5UTR.counts.bed
        #Rscript !{params.workdir}/scripts/DiffExp.r !{params.resultdir}/merged_peaks.5UTR.counts.bed !{params.resultdir}/merged_peaks.5UTR.DiffExp.tsv
        #python !{params.workdir}/scripts/DiffExpToBed.py !{params.resultdir}/results/merged_peaks.5UTR.DiffExp.tsv !{params.resultdir}/results/merged_peaks.5UTR.DiffExp   
        """

}



process MFE_Sliding_2 {

    """
    Make windows and compute sliding MFE and GC content
    """

    input:
        val uniq

    output:
        val uniq

    shell:
        """

        # 200bp windows center around peak center

        awk -v OFS='\t' '{ center = int(\$2 + (\$3-\$2)/2) ; print \$1,center-100,center+100,\$4,\$5,\$6}' !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.bed | sort | uniq > !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.200bp.bed
        awk -v OFS='\t' '{ center = int(\$2 + (\$3-\$2)/2) ; print \$1,center-100,center+100,\$4,\$5,\$6}' !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.bed | sort | uniq > !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.200bp.bed


        # Fasta file for 200bp windows and sliding MFE

        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.200bp.bed > !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.200bp.fa
        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.200bp.bed > !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.200bp.fa

        python !{params.workdir}/scripts/RNAfoldSlidingMeasures.py --FastaFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.200bp.fa --WindowSize 51 --RollAvg 3 --OutFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.200bp.MFE.sliding.csv
        python !{params.workdir}/scripts/RNAfoldSlidingMeasures.py --FastaFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.200bp.fa --WindowSize 51 --RollAvg 3 --OutFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.200bp.MFE.sliding.csv


        # Fasta file of peaks and global MFE

        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.bed > !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.fa
        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.bed > !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.fa

        python !{params.workdir}/scripts/Fasta_Scrambler.py !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.fa !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.scrambled.fa
        python !{params.workdir}/scripts/Fasta_Scrambler.py !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.fa !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.scrambled.fa

        python !{params.workdir}/scripts/RNAfoldMeasures.py --FastaFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.fa --FastaFileScrambled !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.scrambled.fa --OutFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.folding.csv
        python !{params.workdir}/scripts/RNAfoldMeasures.py --FastaFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.fa --FastaFileScrambled !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.scrambled.fa --OutFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.folding.csv


        # Randomized peaks in UTRs # This may be an issue due to size and includes range

        bedtools shuffle -noOverlapping -excl !{params.refdir}/blacklist.bed -incl !{params.refdir}/mm10.NCBI_RefSeq.UCSC.5UTR.bed -seed 1 -i !{params.resultdir}/merged_peaks.5UTR.DiffExp.upregulated.bed -g !{params.refdir}/mm10.genome > !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.bed
        bedtools shuffle -noOverlapping -excl !{params.refdir}/blacklist.bed -incl !{params.refdir}/mm10.NCBI_RefSeq.UCSC.5UTR.bed -seed 1 -i !{params.resultdir}/merged_peaks.5UTR.DiffExp.downregulated.bed -g !{params.refdir}/mm10.genome >> !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.bed
        bedtools getfasta -fi !{params.refdir}/mm10.fa -bed !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.bed > !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.fa
        python !{params.workdir}/scripts/Fasta_Scrambler.py !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.fa !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.scrambled.fa
        python !{params.workdir}/scripts/RNAfoldMeasures.py --FastaFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.fa --FastaFileScrambled !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.scrambled.fa --OutFile !{params.resultdir}/merged_peaks.5UTR.DiffExp.shuff.folding.csv



        """

}




workflow {
    //PeakCalling(samplefiles_ch)  | Intersect | MFE_Sliding //| Bam2bed
    //Intersect(samplefiles_ch) | MFE_Sliding
    //MFE_Sliding(samplefiles_ch)
    //Bam2bed(samplefiles_ch)
    //DiffExp(unique_ch) //| MFE_Sliding_2
    MFE_Sliding_2(unique_ch)
}