#!/bin/bash
#SBATCH -J scrna
#SBATCH -c 8
#SBATCH -p general
#SBATCH --qos=general
#SBATCH --mem=100G
#SBATCH -o sample_MakeFastq-%j.out

module load cellranger/7.0.1
module load bcl2fastq/2.20
cellranger mkfastq --id=sample \
--run=/seqdata/CGI/Fastq_Files/10x_Chromium_basespace_RUNS/DJS_EC_LYpilot_10xSC_16Sept2024/Files/ \
--csv=/home/FCAM/edenker/SCRNA/DmpCre_RosaNotch_SC/Sample_Sheet.csv \
--output-dir=./fastq \
--localcores=8 \
--chemistry=SC3Pv4
