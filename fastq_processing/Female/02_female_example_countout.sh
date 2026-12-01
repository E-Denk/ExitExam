#!/bin/bash
#SBATCH -J RNWT
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -o /path/to/count_out/sample-%j.out
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu
#SBATCH --constraint="SSE42"

export PATH=/path/to/testfol/8.0.1:/path/to/testfol/8.0.1/bin:$PATH

cellranger count --id=run_sample1 \
--create-bam=true \
--output-dir=/path/to/sample/output/directory \
--transcriptome=/path/to/mm10-2020-A_build/refdata-gex-mm10-2020-A/ \
--fastqs=/path/to/fastq/ \
--sample=Rosa_Notch_WT1_080224 \
--localcores=8 \
--localmem=60
