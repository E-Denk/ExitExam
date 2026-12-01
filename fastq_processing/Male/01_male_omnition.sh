#!/bin/bash
#SBATCH -J omnitionrna
#SBATCH -p general
#SBATCH -q general
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -o /path/to/omnition/omni_out/leprwb-%j.out
#SBATCH -e /path/to/omnition/omni_out/leprwb-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=denker@uchc.edu

module load nextflow/23.10.1
module load singularity/3.9.2

nextflow run BioRadOpenSource/omnition -params-file /path/to/omnition/LepRMWB/rna.yaml
