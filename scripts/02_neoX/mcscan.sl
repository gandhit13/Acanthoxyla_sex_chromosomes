#!/bin/bash -l
#SBATCH -J MCscan
#SBATCH -o log/mcscan.%j.out
#SBATCH -e log/mcscan.%j.err
#SBATCH -t 1:00:00 
#SBATCH -A ga02470
#SBATCH -n 4
#SBATCH --mem=2G

VENV=/nesi/project/ga02470/software/jcvi
OUTDIR=/nesi/nobackup/ga02470/mcscan/01_all13 #copied cds.fa and .bed files to this dir
# Ordered pairs: [ref, query]
PAIRS=(
    "cli_superscf_AGcombined        axp_B_AGcombined_NoUnloc"
    "axp_B_AGcombined_NoUnloc       axg_A3_B_AGcombined_NoUnloc"
    "axg_A3_B_AGcombined_NoUnloc    axi_B1_AGcombined_NoUnloc"
    "axi_B1_AGcombined_NoUnloc      axi_B2_AGcombined_NoUnloc"
    "axi_B2_AGcombined_NoUnloc      axi_A_AGcombined_NoUnloc"
    "axi_A_AGcombined_NoUnloc       axp_A1_AGcombined_NoUnloc"
    "axp_A1_AGcombined_NoUnloc      axp_A2_AGcombined_NoUnloc"
    "axp_A2_AGcombined_NoUnloc      axg_A1_AGcombined_NoUnloc"
    "axg_A1_AGcombined_NoUnloc      axg_A2_AGcombined_NoUnloc"
    "axg_A2_AGcombined_NoUnloc      axx_A1_AGcombined_NoUnloc"
    "axx_A1_AGcombined_NoUnloc      axx_A2_AGcombined_NoUnloc"
    "axx_A2_AGcombined_NoUnloc      axx_A3_AGcombined_NoUnloc"
)

module purge && module load Python/3.9.9-gimkl-2020a
source ${VENV}/bin/activate
export PYTHONNOUSERSITE=1
ml LAST/1060-gimkl-2020a

cd ${OUTDIR}

for PAIR in "${PAIRS[@]}"; do
    REF=$(echo $PAIR | awk '{print $1}')
    QUERY=$(echo $PAIR | awk '{print $2}')
    
    echo "Running: ${REF} vs ${QUERY}"
    python3 -m jcvi.compara.catalog ortholog "${REF}" "${QUERY}" --cpus 8 --no_strip_names
done

rm -f *.last.filtered
# Note: it'll throw some errors like "WARNING  g53470.t1 not in axp_A2.bed" - that's because .bed has only 1 transcript per gene, while the cds.fa has all isoforms. Ignore it.
