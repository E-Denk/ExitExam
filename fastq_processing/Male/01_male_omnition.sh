#!/bin/bash
#SBATCH -J omnitionrna
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -o /home/FCAM/edenker/SCRNA/omnition/omni_out/leprwb-%j.out
#SBATCH -e /home/FCAM/edenker/SCRNA/omnition/omni_out/leprwb-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu

module load nextflow/23.10.1
module load singularity/3.9.2

nextflow run BioRadOpenSource/omnition -params-file /home/FCAM/edenker/SCRNA/omnition/LepRMWB/rna.yaml
