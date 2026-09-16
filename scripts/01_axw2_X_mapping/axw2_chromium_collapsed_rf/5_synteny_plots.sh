
#---------------------- AXW2_X_vs_AXX_chr02A1 --------------------------------------------

module purge && ml minimap2/2.28-GCC-12.3.0 R
export PATH=$PATH:/nesi/project/ga02470/software/dotPlotly

REF2="/nesi/nobackup/ga02470/sex_chromosome/axw2_X/3.X.fasta/AXW2_hap1_Xscf_min1mb.fa" #y-axis
REF1="/nesi/nobackup/ga02470/sex_chromosome/axw2_X/inputs/AXX_chr02_A1.fa" #x-axis
OUT_PRE="AXW2_X_vs_AXX_chr02A1"
OUTDIR="/nesi/nobackup/ga02470/sex_chromosome/axw2_X/4.synteny"
PAF=$OUT_PRE.paf
cd ${OUTDIR}

###### Mapping #######

minimap2 -cx asm10 -t 8 ${REF1} ${REF2} > ${OUT_PRE}.paf
echo "Mapped ref2 to ref1"

pafCoordsDotPlotly.R -i ${OUT_PRE}.paf -o $OUT_PRE -m 1000 -s -t -l -p 12

####### dotplotly ######

module purge && module load R
export PATH=$PATH:/nesi/nobackup/ga02470/software/dotPlotly
pafCoordsDotPlotly.R -i $PAF -o $OUT_PRE -m 1000 -s -t -l -p 12


#---------------------- AXW2_X_vs_CLI_X --------------------------------------------

module purge && ml minimap2/2.28-GCC-12.3.0 R
export PATH=$PATH:/nesi/project/ga02470/software/dotPlotly

REF1="/nesi/nobackup/ga02470/sex_chromosome/axw2_X/inputs/CLI_X.fa" #x-axis
REF2="/nesi/nobackup/ga02470/sex_chromosome/axw2_X/3.X.fasta/AXW2_hap1_Xscf_min1mb.fa" #y-axis
OUT_PRE="AXW2_X_vs_CLI_X"
OUTDIR="/nesi/nobackup/ga02470/sex_chromosome/axw2_X/4.synteny"
PAF=$OUT_PRE.paf
cd ${OUTDIR}

###### Mapping #######

minimap2 -cx asm10 -t 8 ${REF1} ${REF2} > ${OUT_PRE}.paf
echo "Mapped ref2 to ref1"

pafCoordsDotPlotly.R -i ${OUT_PRE}.paf -o $OUT_PRE -m 1000 -s -t -l -p 12

####### dotplotly ######

module purge && module load R
export PATH=$PATH:/nesi/nobackup/ga02470/software/dotPlotly
pafCoordsDotPlotly.R -i $PAF -o $OUT_PRE -m 1000 -s -t -l -p 12

