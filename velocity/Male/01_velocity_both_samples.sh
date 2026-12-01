#!/bin/bash
#SBATCH -J controlvelocity
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -o /home/FCAM/edenker/SCRNA/omnition/omni_out/contvelo-%j.out
#SBATCH -e /home/FCAM/edenker/SCRNA/omnition/omni_out/contvelo-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu

module load velocyto/0.17
module load samtools

samtools view -h out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.bam > out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.sam
sed 's/XM/UB/g;s/XC/CB/g' out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.sam > out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.sam
samtools view -bS out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.sam > out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.bam
samtools index out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.bam

velocyto run -b /home/FCAM/edenker/SCRNA/omnition/LepRMWB/out/Sample_Files/LepRN3NICD_control_S3/countMatrix/LepRN3NICD_control_S3.filtered.barcodes.tsv \
            -o /home/FCAM/edenker/SCRNA/omnition/LepRMWB/velo/ \
            -m /home/FCAM/edenker/velocity/mm10_rmsk.gtf \
            /home/FCAM/edenker/SCRNA/omnition/LepRMWB/out/Sample_Files/LepRN3NICD_control_S3/alignment/LepRN3NICD_control_S3.final.convert.bam \
            /home/FCAM/edenker/SCRNA/mm10-2020-A_build/refdata-gex-mm10-2020-A/genes/genes.gtf

##################################

#!/bin/bash
#SBATCH -J n3icdvelocity
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -o /home/FCAM/edenker/SCRNA/omnition/omni_out/n3icdvelo-%j.out
#SBATCH -e /home/FCAM/edenker/SCRNA/omnition/omni_out/n3icdvelo-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu

module load velocyto/0.17
module load samtools

samtools view -h out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.bam > out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.sam
sed 's/XM/UB/g;s/XC/CB/g' out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.sam > out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.convert.sam
samtools view -bS out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.convert.sam > out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.convert.bam
samtools index out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.convert.bam

velocyto run -b /home/FCAM/edenker/SCRNA/omnition/LepRMWB/out/Sample_Files/LepRN3NICD_RN26_S4/countMatrix/LepRN3NICD_RN26_S4.filtered.barcodes.tsv \
            -o /home/FCAM/edenker/SCRNA/omnition/LepRMWB/velo/ \
            -m /home/FCAM/edenker/velocity/mm10_rmsk.gtf \
            /home/FCAM/edenker/SCRNA/omnition/LepRMWB/out/Sample_Files/LepRN3NICD_RN26_S4/alignment/LepRN3NICD_RN26_S4.final.convert.bam \
            /home/FCAM/edenker/SCRNA/mm10-2020-A_build/refdata-gex-mm10-2020-A/genes/genes.gtf
