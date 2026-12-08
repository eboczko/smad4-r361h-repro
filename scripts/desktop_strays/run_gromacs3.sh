#!/bin/bash
# =============================================================================
# GROMACS Simulation Pipeline  —  usage: bash run_gromacs.sh MyProtein.pdb
# =============================================================================
# Runs the full pipeline: structure prep → solvation → ionization →
# energy minimization → NVT → NPT → production MD → trajectory processing
# → RMSD / RMSF analysis → MM-PBSA energy scoring.
# Old XTC files are removed as soon as they are superseded.
#
# Required files in the same directory before running:
#   ions.mdp, minim.mdp, nvt.mdp, npt.mdp, md.mdp, mmpbsa_dna.in
# =============================================================================

set -euo pipefail   # exit on error, unset variable, or pipe failure

# =============================================================================
# ARGUMENT PARSING  —  accept the PDB filename from the command line
# =============================================================================
if [[ $# -lt 1 ]]; then
    echo "Usage: bash run_gromacs.sh <input.pdb>"
    echo "  e.g. bash run_gromacs.sh PIK3CA_Tumor.pdb"
    exit 1
fi

PDB_INPUT="$1"                          # e.g. PIK3CA_Tumor.pdb
NAME="${PDB_INPUT%.pdb}"                # strip .pdb  →  PIK3CA_Tumor

# Derived filenames — all built from NAME so nothing is ever hardcoded
GRO="${NAME}.gro"
GRO_SOLV="${NAME}_solv.gro"
GRO_IONS="${NAME}_solv_ions.gro"

# ── Colour helpers ────────────────────────────────────────────────────────────
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; NC='\033[0m'

log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${NC}"; }
ok()   { echo -e "${GREEN}[✔] $*${NC}"; }
warn() { echo -e "${YELLOW}[!] $*${NC}"; }
die()  { echo -e "${RED}[✘] $*${NC}" >&2; exit 1; }

# ── Helper: run a command, capture exit code, abort on failure ────────────────
run() {
    log "Running: $*"
    if ! "$@"; then
        die "Command failed: $*"
    fi
}

# ── Helper: delete a file only if it exists ───────────────────────────────────
cleanup() {
    for f in "$@"; do
        if [[ -f "$f" ]]; then
            rm -f "$f"
            warn "Removed: $f"
        fi
    done
}

# =============================================================================
# 0.  PRE-FLIGHT CHECKS
# =============================================================================
log "=== Pre-flight checks ==="

command -v gmx >/dev/null 2>&1 || die "gmx not found in PATH. Source the GROMACS environment first."

log "Input PDB : $PDB_INPUT"
log "Base name : $NAME"

REQUIRED_FILES=(
    "$PDB_INPUT"
    "ions.mdp"
    "minim.mdp"
    "nvt.mdp"
    "npt.mdp"
    "md.mdp"
    "mmpbsa_dna.in"
)
for f in "${REQUIRED_FILES[@]}"; do
    [[ -f "$f" ]] || die "Required file missing: $f"
done
ok "All required input files present."

# =============================================================================
# 1.  STRUCTURE PREPARATION
# =============================================================================
log "=== Step 1: pdb2gmx ==="
printf "2\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n" | run gmx pdb2gmx \
    -f "$PDB_INPUT" \
    -o "$GRO" \
    -water tip3p \
    -his
ok "pdb2gmx complete."

# =============================================================================
# 2.  DEFINE SIMULATION BOX
# =============================================================================
log "=== Step 2: editconf ==="
run gmx editconf \
    -f "$GRO" \
    -o "$GRO" \
    -c -d 1.0 -bt cubic
ok "editconf complete."

# =============================================================================
# 3.  SOLVATION
# =============================================================================
log "=== Step 3: solvate ==="
run gmx solvate \
    -cp "$GRO" \
    -cs spc216.gro \
    -o "$GRO_SOLV" \
    -p topol.top
ok "solvate complete."

# =============================================================================
# 4.  ADD IONS  (pre-processing)
# =============================================================================
log "=== Step 4a: grompp for ions ==="
run gmx grompp -f ions.mdp -c "$GRO_SOLV" -p topol.top -o ions.tpr -maxwarn 2
ok "grompp (ions) complete."

log "=== Step 4b: genion ==="
echo "SOL" | run gmx genion \
    -s ions.tpr \
    -o "$GRO_IONS" \
    -p topol.top \
    -pname NA -nname CL -neutral
ok "genion complete."

# ions.tpr no longer needed
cleanup ions.tpr

# =============================================================================
# 5.  ENERGY MINIMISATION
# =============================================================================
log "=== Step 5a: grompp for EM ==="
run gmx grompp -f minim.mdp -c "$GRO_IONS" -p topol.top -o em.tpr -maxwarn 2
ok "grompp (EM) complete."

log "=== Step 5b: mdrun EM ==="
run gmx mdrun -v -deffnm em
ok "Energy minimisation complete."

# =============================================================================
# 6.  NVT EQUILIBRATION
# =============================================================================
log "=== Step 6a: grompp for NVT ==="
run gmx grompp \
    -f nvt.mdp \
    -c em.gro \
    -r em.gro \
    -p topol.top \
    -o nvt.tpr
ok "grompp (NVT) complete."

log "=== Step 6b: mdrun NVT ==="
run gmx mdrun -deffnm nvt
ok "NVT equilibration complete."

# NVT xtc no longer needed after NPT starts
cleanup nvt.xtc

# =============================================================================
# 7.  NPT EQUILIBRATION
# =============================================================================
log "=== Step 7a: grompp for NPT ==="
run gmx grompp \
    -f npt.mdp \
    -c nvt.gro \
    -r nvt.gro \
    -t nvt.cpt \
    -p topol.top \
    -o npt.tpr
ok "grompp (NPT) complete."

log "=== Step 7b: mdrun NPT ==="
run gmx mdrun -deffnm npt
ok "NPT equilibration complete."

# NPT xtc no longer needed after production starts
cleanup npt.xtc

# =============================================================================
# 8.  PRODUCTION MD
# =============================================================================
log "=== Step 8a: grompp for production MD ==="
run gmx grompp \
    -f md.mdp \
    -c npt.gro \
    -t npt.cpt \
    -p topol.top \
    -o md_0_1.tpr
ok "grompp (MD) complete."

log "=== Step 8b: mdrun production MD (GPU) ==="
# Primary run with full GPU offloading and performance tuning.
# If the GPU flags are incompatible with your hardware, comment out this block
# and uncomment the fallback below.
run gmx mdrun -v -deffnm md_0_1 \
    -cpi md_0_1.cpt \
    -nb gpu -pme gpu -bonded gpu -update gpu \
    -gpu_id 0 \
    -pin on \
    -ntmpi 1 -ntomp 16 \
    -tunepme

# ── Fallback (CPU / basic GPU) ─────────────────────────────────────────────
# Uncomment the two lines below and comment out the block above if needed:
# run gmx mdrun -deffnm md_0_1 -nb gpu

ok "Production MD complete."

# =============================================================================
# 9.  BUILD INDEX FILE
# =============================================================================
log "=== Step 9: make_ndx ==="
echo "q" | run gmx make_ndx \
    -f em.gro \
    -o index.ndx
ok "index.ndx created."

# =============================================================================
# 10.  TRAJECTORY PROCESSING
# =============================================================================

# ── 10a: Fix PBC (make molecules whole) ──────────────────────────────────────
log "=== Step 10a: trjconv → whole.xtc ==="
echo "0" | run gmx trjconv \
    -s md_0_1.tpr \
    -f md_0_1.xtc \
    -o whole.xtc \
    -pbc mol
ok "whole.xtc created."

# Raw production XTC no longer needed
cleanup md_0_1.xtc

# ── 10b: Centre and remove jumps ─────────────────────────────────────────────
log "=== Step 10b: trjconv → centered.xtc ==="
printf "18\n0\n" | run gmx trjconv \
    -s md_0_1.tpr \
    -f whole.xtc \
    -o centered.xtc \
    -center -pbc nojump -ur compact
ok "centered.xtc created."

# whole.xtc no longer needed
cleanup whole.xtc

# ── 10c: Fit (rot+trans) ──────────────────────────────────────────────────────
log "=== Step 10c: trjconv → final_complex.xtc ==="
printf "6\n0\n" | run gmx trjconv \
    -s md_0_1.tpr \
    -f centered.xtc \
    -o final_complex.xtc \
    -fit rot+trans
ok "final_complex.xtc created."

# centered.xtc no longer needed
cleanup centered.xtc

# =============================================================================
# 11.  RMSD ANALYSIS
# =============================================================================
log "=== Step 11: RMSD ==="
# Protein backbone RMSD
printf "Backbone\nBackbone\n" | run gmx rms \
    -s em.tpr -f final_complex.xtc \
    -n index.ndx -tu ns -o rmsd_protein.xvg

# DNA RMSD
printf "DNA\nDNA\n" | run gmx rms \
    -s em.tpr -f final_complex.xtc \
    -n index.ndx -tu ns -o rmsd_dna.xvg
ok "RMSD written to rmsd_dna.xvg."

# =============================================================================
# 12.  RMSF ANALYSIS
# =============================================================================

# Rebuild index from the production GRO for RMSF
log "=== Step 12a: make_ndx (for RMSF) ==="
echo "q" | run gmx make_ndx \
    -f md_0_1.gro \
    -o index.ndx
ok "index.ndx (RMSF) created."

log "=== Step 12b: RMSF ==="
echo "DNA" | run gmx rmsf \
    -f final_complex.xtc \
    -s md_0_1.tpr \
    -n index.ndx \
    -o rmsf_dna.xvg \
    -res
ok "RMSF written to rmsf_dna.xvg."

# =============================================================================
# 13.  MM-PBSA ENERGY SCORING
# =============================================================================
log "=== Step 13: MM-PBSA ==="

# Activate the gmxmpbsa conda environment
# 'conda run' lets us call conda env commands from inside a bash script
# without needing to source conda init manually
CONDA_BASE=$(conda info --base 2>/dev/null) || \
    die "conda not found. Is conda installed and on PATH?"

log "Activating gmxmpbsa conda environment..."
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate gmxmpbsa || die "Failed to activate gmxmpbsa environment. Does it exist?"

# Verify gmx_MMPBSA is available in the environment
command -v gmx_MMPBSA >/dev/null 2>&1 || \
    die "gmx_MMPBSA not found in gmxmpbsa environment."

gmx_MMPBSA \
    -O \
    -i mmpbsa_dna.in \
    -cs md_0_1.tpr \
    -ct final_complex.xtc \
    -ci index.ndx \
    -cg 4 1 \
    -cp topol.top \
    -o FINAL_RESULTS_MMPBSA.dat \
    -eo FINAL_RESULTS_MMPBSA.csv

ok "MM-PBSA complete."

# Deactivate environment when done
conda deactivate

# =============================================================================
# DONE
# =============================================================================
echo ""
echo -e "${GREEN}============================================${NC}"
echo -e "${GREEN}  Pipeline completed successfully!          ${NC}"
echo -e "${GREEN}============================================${NC}"
echo -e "  Input PDB  : $PDB_INPUT"
echo -e "  Base name  : $NAME"
echo -e "  Key outputs:"
echo -e "    final_complex.xtc       – processed trajectory"
echo -e "    rmsd_protein.xvg        – protein backbone RMSD vs time"
echo -e "    rmsd_dna.xvg            – DNA RMSD vs time"
echo -e "    rmsf_dna.xvg            – per-residue RMSF"
echo -e "    index.ndx               – atom groups"
echo -e "    FINAL_RESULTS_MMPBSA.dat  – MM-PBSA binding energies"
echo -e "    FINAL_RESULTS_MMPBSA.csv  – MM-PBSA results (CSV)"
echo -e "    FINAL_DECOMP_MMPBSA.dat   – per-residue decomposition"
echo -e "${GREEN}============================================${NC}"
