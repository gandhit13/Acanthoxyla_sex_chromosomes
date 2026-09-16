
# X-linked scaffolds from 1Mb filtered AXW2_hap1 chromium assembly

module purge && ml SAMtools/1.9-GCC-7.4.0 seqtk/1.4-GCC-11.3.0

# Index asm
cd /nesi/nobackup/ga02470/sex_chromosome/axw2_X/inputs
samtools faidx AXW2_hap1_softmasked_min10kb.fa

# Get list of scaffold names
cd /nesi/nobackup/ga02470/sex_chromosome/axw2_X/3.X.fasta
cut -f1 axw2_hap1_X_scf_1mb.tsv > axw2_hap1_X_scf_1mb.txt

# Extract sequences by name using seqtk subseq
seqtk subseq ../inputs/AXW2_hap1_softmasked_min10kb.fa axw2_hap1_X_scf_1mb.txt > AXW2_hap1_Xscf_min1mb.fa

