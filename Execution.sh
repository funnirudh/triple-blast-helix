#!/bin/bash
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --mail-user=ajakhmola1@sheffield.ac.uk
#SBATCH --mail-type=ALL

module purge
module load Python/3.10.4-GCCcore-11.3.0
module load Biopython/1.79-foss-2022a
module load matplotlib/3.5.2-foss-2022a
module load SciPy-bundle/2022.05-foss-2022a
module load BLAST+/2.13.0-gompi-2022a
module load SAMtools/1.16.1-GCC-11.3.0

python yurK_detection.py