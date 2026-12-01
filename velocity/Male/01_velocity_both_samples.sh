#!/bin/bash
#SBATCH -J controlvelocity
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -o /path/to/omnition/omni_out/contvelo-%j.out
#SBATCH -e /path/to/omnition/omni_out/contvelo-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu

module load velocyto/0.17
module load samtools

# Must be done on *final.bam* files. Use tree |grep "final.bam" to find the files and cp to directory

samtools view -h out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.bam > out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.sam
sed 's/XM/UB/g;s/XC/CB/g' out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.sam > out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.sam
samtools view -bS out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.sam > out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.bam
samtools index out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.bam

velocyto run -b /path/to/omnition/LepRMWB/out/Sample_Files/LepRN3NICD_control_S3/countMatrix/LepRN3NICD_control_S3.filtered.barcodes.tsv \
            -o /path/to/omnition/LepRMWB/velo/ \
            -m /path/to/velocity/mm10_rmsk.gtf \
            /path/to/omnition/LepRMWB/out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.bam \
            /path/to/mm10-2020-A_build/refdata-gex-mm10-2020-A/genes/genes.gtf
