#!/bin/bash -e
#SBATCH --job-name=minimap
#SBATCH --time=1-00:00:00
#SBATCH --mem=200G 
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=16 

INDIR="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/X_and_neoX"

module purge && ml minimap2/2.28-GCC-12.3.0
cd /nesi/nobackup/ga02470/svbyeye/1.minimap

# axg_chr02_11_13_17_B vs chr02_A1
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/axg_chr02_A1.fasta ${INDIR}/axg_chr02_11_13_17_B.fasta > axg_A1_vs_B_aln.paf
 
# axp_chr02_11_13_17_B vs chr02_A1
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/axp_chr02_A1.fasta ${INDIR}/axp_chr02_11_13_17_B.fasta > axp_A1_vs_B_aln.paf

# axi_chr02_11_13_17_B1 vs chr02_A
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/axi_chr02_A.fasta ${INDIR}/axi_chr02_11_13_17_B1.fasta > axi_A_vs_B1_aln.paf
 
# chr02_A1 vs chr02_A3
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/axx_chr02_A1.fasta ${INDIR}/axx_chr02_A3.fasta > axx_A1_vs_A3_aln.paf

# cli_scaffold_2_11_13_17 vs axg_chr02_11_13_17_B
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/cli_scaffold_2_11_13_17.fasta ${INDIR}/axg_chr02_11_13_17_B.fasta > cli_vs_axg_B_aln.paf

# cli_scaffold_2_11_13_17 vs axp_chr02_11_13_17_B
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/cli_scaffold_2_11_13_17.fasta ${INDIR}/axp_chr02_11_13_17_B.fasta > cli_vs_axp_B_aln.paf
 
# cli_scaffold_2_11_13_17 vs axi_chr02_11_13_17_B1
minimap2 -x asm20 -c --eqx --secondary=no -t 16 ${INDIR}/cli_scaffold_2_11_13_17.fasta ${INDIR}/axi_chr02_11_13_17_B1.fasta > cli_vs_axi_B1_aln.paf
 
