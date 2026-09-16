#!/bin/bash -e
#SBATCH -J mismatch
#SBATCH -t 1-00:00:00
#SBATCH --mem 30G
#SBATCH --cpus-per-task 16
#SBATCH --output log/%x.%j.out
#SBATCH --error log/%x.%j.err
#SBATCH -A ga02470

module purge && module load SAMtools/1.22-GCC-12.3.0

## strict filtering: 0 mismatches allowed

cd /nesi/nobackup/ga02470/sex_chromosome/axw2_X/axx_A1_map/mismatch0
for bam in ../unfiltered/*.bam
do
    base=$(basename $bam .bam)
    samtools view -h $bam | awk 'substr($0,1,1)=="@" || $0 ~ /NM:i:0/' | samtools view -b - > mismatch0_$base.bam
done
                                                                                                 
## intermediate filtering: <= 2 mismatches allowed

cd /nesi/nobackup/ga02470/sex_chromosome/axw2_X/axx_A1_map/mismatch2
for bam in ../unfiltered/*.bam
do
    base=$(basename $bam .bam)
    samtools view -h $bam | awk 'substr($0,1,1)=="@" || $0 ~ /NM:i:[0-2]/' | samtools view -b - > mismatch2_$base.bam
done

