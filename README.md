# SMAD4(R361H)–SMAD3 restoration — reproducibility deposit (v1: protein systems)

Input files, force field, and run settings to reproduce the molecular-dynamics
systems behind *"In-silico repurposing of FDA-approved drugs to restore the
SMAD4(R361H)–SMAD3 tumor-suppressor complex."*

This v1 covers the **protein (apo) systems** — the wild-type and R361H mutant
SMAD3–SMAD4 heterotrimer MD. Ligand parameterization, docking, and holo/apo
MM/GBSA (Parts C–E of the protocol) will be added in v2.

Large trajectories (`.xtc`, ~7 GB each) are **not** in this repo; they are
deposited separately on Zenodo (DOI: **PENDING — insert before submission**).

## What's here

```
forcefield/charmm36-sp2local.ff/   CHARMM36 (Jul-2022) + CGenFF 4.6 GROMACS port,
                                   with the dianionic phosphoserine residue SP2
                                   registered locally. Drop this in the working dir.
charmm2gmx.in                      Reconstructed recipe used to build that force field
                                   (see header; original not retained — rebuilt from
                                   forcefield.doc).
inputs/                            1U7F_original.pdb (the crystal) + the cleaned,
                                   chain-split PDBs fed to pdb2gmx (WT and R361H).
topology/{wt,mut}/                 pdb2gmx output: chain_*.itp, topol.top, complex.pdb,
                                   residuetypes.dat, and the pdb2gmx preparation logs
                                   (record the HSE/terminus/charge assignments; wt has prep_A/B/C,
                                   mut currently has prep_B only).
mdp/{wt,mut}/                      The actual simulation parameter files:
                                   em, ions, nvt, npt, npt_weak, npt_free, md_100ns.
scripts/                           The build/run scripts: prepare_topologies.sh,
                                   run_{initial_em,nvt,npt,npt_weak}.sh,
                                   prepare_production_100ns.sh, meeko_serine_wrapper.py.
frame/                             Five evenly spaced mutant inspection snapshots
                                   (20/40/60/80/100 ns) + snapshot_centers.csv.
                                   The 142 ns build frame and the 160 ns docking
                                   receptor frame are NOT here — see Scope below.
pocket/                            fpocket on the mutant snapshots, ranked by
                                   proximity to the His361/Asp408 LESION — not to
                                   S2 — plus the raw fpocket report. See Scope below.
```

## The pipeline (rough path)

The full assume-nothing protocol lives in the project doc *"SMAD4(R361H) system
preparation — step-by-step protocol."* In brief:

1. **Structure.** Start from PDB **1U7F** (2.60 Å phosphorylated SMAD3–SMAD4
   heterotrimer; chains A/C = SMAD3, B = SMAD4). Clean; keep the crystallographic
   phosphoserines at Ser423/425 on each SMAD3 chain. They are `SEP` in 1U7F and are
   **already renamed to the local `SP2` residue (as `HETATM`)** in the
   `inputs/smad3{A,C}.pdb` deposited here. `pdb2gmx` does *not* perform that rename —
   feeding it raw `SEP` will fail.
2. **Mutation.** R361H introduced in SMAD4 (chain B) with the PyMOL mutagenesis
   wizard; wild-type kept as the matched control. Identical coordinates except
   residue 361.
3. **Force field.** `charmm36-sp2local.ff` — stock CHARMM36 (Jul-2022) + CGenFF 4.6
   via awacha `charmm2gmx`, with the dianionic phosphoserine `SP2`
   (from `toppar_all36_prot_na_combined.str`; phospho params: Feng et al.,
   *JACS* 1996). `pdb2gmx` reads the pre-renamed `SP2` residues
   directly (see step 1); His361 → HSE.
4. **Topology.** `prepare_topologies.sh` → `pdb2gmx -ff charmm36-sp2local -water tip3p -ignh`.
5. **Solvate/ionize.** Cubic box, 1.5 nm padding; TIP3P; Na⁺/Cl⁻ to neutral + 0.15 M.
6. **Equilibration ladder.** Restrained EM → 100 ps NVT → 500 ps NPT (full
   restraints) → 500 ps NPT (reduced restraints, k = 100) → 1 ns NPT (free).
7. **Production.** 2 fs timestep, V-rescale / C-rescale at 310 K / 1 bar, CHARMM36
   nonbonded (PME, Force-switch, rvdw = rcoulomb = 1.2 nm, DispCorr = no); 100 ns
   per segment ×2 → 200 ns, GPU. See `mdp/` for exact values.

## Scope and known limits of v1

- **Window covered.** The deposited frames and the apo analysis they came from span
  **20–100 ns**. The 100–200 ns production segment is not represented here, and neither
  are the two frames the ligand campaign is built on: the **142 ns** holo build frame and
  the **160 ns** rigid docking receptor. Both ship with v2.
- **`pocket/` is the lesion screen.** `interface_pocket_ranking.csv` ranks fpocket
  cavities by distance to His361 and Asp408 (columns `His_distance_A`, `Asp_distance_A`),
  and `frame/snapshot_centers.csv` holds provisional His/Asp midpoints that are
  explicitly *not* validated docking boxes. Neither file is evidence for the S2 site. By
  construction it could not be: fpocket detects no enclosed cavity within 31 Å of the S2
  anchor, because S2 is a shallow cryptic interfacial groove rather than a classic pocket.
- **Force field completeness.** `charmm36-sp2local.ff` carries the full CGenFF *atomtype*
  set but only the subset of *bonded* types exercised by these apo protein systems (e.g.
  133 `CG2R67` bonded lines). A new CGenFF ligand will therefore fail at `grompp` with
  `No default Bond/U-B/Proper Dih. types`, with no atom indices printed. v2 ships the
  per-ligand backfilled `<RESN>_parameters.itp` files and the `grompp -pp` procedure used
  to identify the missing tuples; this force field alone is not sufficient to build a holo
  system. See `V2_MANIFEST.md`.
- **Matched-pair integrity (wt vs mut).** The two `mdp/` sets are byte-identical except
  for the random seeds — `gen-seed`/`ld-seed` = 20260931 (wt) and 20260932 (mut). All
  physics, cutoffs, coupling and run lengths are identical, so the WT↔mutant comparison is
  a genuine matched pair. It is also one trajectory per state: there is no independent-seed
  replicate in this deposit.
- **Trajectories.** Not in git (see `.gitignore`); Zenodo only.

## Software

GROMACS 2025.4 · CHARMM36 Jul-2022 + CGenFF 4.6 · charmm2gmx 0.7.dev45 · PyMOL
(mutagenesis). Ligand/docking tooling (RDKit, Meeko, AutoDock Vina, CGenFF
**5.0**, gmx_MMPBSA, MDAnalysis) ships with v2. Note the version split: the protein
force field here is the CGenFF **4.6** port; the v2 ligand parameters were generated
on CGenFF **5.0**.

## Citing the structure and force field

- Chacko et al., *Mol Cell* 2004, 15:813–823 (PDB 1U7F).
- CHARMM36 protein FF; phosphoamino-acid parameters: Feng, Philippopoulos,
  MacKerell & Lim, *J. Am. Chem. Soc.* 1996, 118:11265–11277.
- GROMACS→CHARMM port: awacha charmm2gmx.
