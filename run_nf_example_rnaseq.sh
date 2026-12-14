#!/bin/bash
#SBATCH --time=01:00:00
#SBATCH --account=def-jdilwort
#SBATCH --nodes=1
#SBATCH --mem=64G
#SBATCH --cpus-per-task=48
#SBATCH --job-name=RNAseq
#SBATCH --array=0-1
#SBATCH --output=%x-%j.out

module load nextflow
module load apptainer

export NXF_DISABLE_CHECK_LATEST=true

cd ~/scratch/RNAseq/

files=(WT-1 KO-1)

nextflow run process_reads.nf -c process_reads.config \
        -with-dag -with-report -with-timeline -w ${files[SLURM_ARRAY_TASK_ID]}/work/ \
        --target ${files[SLURM_ARRAY_TASK_ID]}/ \
        --reads_type paired \
        --assembly mm10 \
        --length 100 \
        --assay rnaseq \
        --normalize_by BPM \
        --multiqc_config multiqc_config.yaml \
        --genome_index ~/projects/def-jdilwort/Reference_Files/star_genomes/mm10/ucsc/readlength100/ \
        --salmon_index ~/projects/def-jdilwort/Reference_Files/salmon_genomes/mm10/salmon_index_mm10/ \
        --gtf ~/projects/def-jdilwort/Reference_Files/mm10.knownGene.gtf

