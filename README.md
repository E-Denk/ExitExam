# ExitExam

This is the Git Repository for my Exit Exam for the UConn PSM program.

This contains only the code from processing FASTQs, R Studio analysis, and RNA velocity analysis. Data is not provided as the paper is not published (as of 11/26) and GEO accession number cannot be given. This repository is a companion to the Exit Exam written component and should be used as reference.

Included is code to process scRNAseq data using 10x Genomics Cell Ranger and Bio-Rad Omnition software. All software was pre-installed on the UCHC-HPC.

Each directory is divided by the experiment. The Female subdirectories were done with the 10x kit and the Male subdirectories were done with the Bio-Rad kit.

```Project Structure
exitexam/
├── fastq_processing/
│   ├── Female/
│   │   ├── 01_female_mkfastq.sh
│   │   └── 02_female_example_countout.sh
│   ├── Male/
│   │   ├── 01_male_omnition.sh
│   │   └── rna.yaml
├── r_analysis/
│   ├── Female/
│   │   └── 01_female_analysis.R
│   ├── Male/
│   │   └── 01_male_analysis.R
├── velocity/
│   ├── Male/
│   │   ├── 01_velocity_botch_samples.sh
│   │   ├── 02_male_intron_ranalysis.R
│   │   └── 03_male_velocity.ipynb
└── README.md
```

The velocity directory only contains Male data because that is what was used in the paper. 
# ExitExam
