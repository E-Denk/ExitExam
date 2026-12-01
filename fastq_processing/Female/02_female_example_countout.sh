#!/bin/bash
#SBATCH -J RNWT
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -o /home/FCAM/edenker/SCRNA/RNWT/count_out/sample-%j.out
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu
#SBATCH --constraint="SSE42"

export PATH=/home/FCAM/edenker/testfol/8.0.1:/home/FCAM/edenker/testfol/8.0.1/bin:$PATH

cellranger count --id=run_sample1 \
--create-bam=true \
--output-dir=/home/FCAM/edenker/SCRNA/RNWT/sample1_run \
--transcriptome=/home/FCAM/edenker/SCRNA/NovaSeq/NovaSeqS2_10Xsc_Kanadia_Canalis_Conover/Files/mm10-2020-A_build/refdata-gex-mm10-2020-A/ \
--fastqs=/home/FCAM/edenker/SCRNA/DmpCre_RosaNotch_SC/fastq/HJL2FDRX5/ \
--sample=Rosa_Notch_WT1_080224 \
--localcores=8 \
--localmem=60
