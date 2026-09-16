#!/bin/bash -e
#SBATCH --job-name      mosdepth
#SBATCH --output        log/%x.%j.out
#SBATCH --error         log/%x.%j.err
#SBATCH --time          02:00:00
#SBATCH --mem           10G
#SBATCH --cpus-per-task 4
#SBATCH --account       ga02470

module purge && ml mosdepth/0.3.4-GCC-11.3.0
cd /nesi/nobackup/ga02470/sex_chromosome/axw2_X/axx_A1_map

for bam in mismatch2/*.bam mismatch0/*.bam
do
    base=$(basename $bam .bam)
    samtools index -c -@ $SLURM_CPUS_PER_TASK ${bam}
    #mosdepth -n -t ${SLURM_CPUS_PER_TASK} --fast-mode --by 100 --mapq 60 cov.100bpwin.mq60.${base} ${bam}
    mosdepth -n -t ${SLURM_CPUS_PER_TASK} --fast-mode --by 100000 --mapq 60 cov.100kbpwin.mq60.${base} ${bam}
    mosdepth -n -t ${SLURM_CPUS_PER_TASK} --fast-mode --by 500000 --mapq 60 cov.500kbpwin.mq60.${base} ${bam}
done


