#!/bin/bash

#SBATCH --job-name FLEXI
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=1
#SBATCH --partition=ccr,norm
#SBATCH --time=12:00:00
#SBATCH --gres=lscratch:24 
#SBATCH --mem=150g

module load nextflow
module load singularity
module load R
module load bedtools
module load STAR
module load samtools
module load umitools
module load manorm
module load ultraplex
module load multiqc
module load fastqc
module load fastq_screen
module load bowtie
module load seqkit
module load mafft
module load weblogo
#module load jvarkit
module load bwa
module load ucsc
module load deeptools
module load macs
module load pear
module load pigz
module load python

timestamp=$(date +%Y%m%d_%H%M)
project="flexis_run_"$timestamp
Arguments=$1

export NXF_SINGULARITY_CACHEDIR=${PWD}/.singularity
export SINGULARITY_CACHEDIR=${PWD}/.singularity

nextflow run scripts/FLEXIs.nf -c nextflow.config \
        -params-file parameters/FLEXIs.parameters.yaml \
        -with-report ${WorkDir}/${project}/Report.html \
        -with-dag ${WorkDir}/${project}/Flowchart.html \
        -with-timeline ${WorkDir}/${project}/Timeline.html \
        ${Arguments}


