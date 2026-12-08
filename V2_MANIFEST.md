# v2 collection manifest — the ligand half

What still has to come off the Linux workstation to make the drug results in
*"In-silico repurposing of FDA-approved drugs to restore the SMAD4(R361H)–SMAD3
tumor-suppressor complex"* reproducible. v1 (this repo) covers the apo protein systems
only.

Paths are as recorded in the project provenance docs, relative to the campaign root on
the Linux box (`/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/` unless noted).
**Verify each path before collecting — this list is built from the provenance docs, not
from a filesystem walk.**

Legend: **[C]** critical path, nothing reproduces without it · **[S]** supporting ·
**[Z]** too large for git, Zenodo.

---

## 1. Frames and receptors — [C]

| Item | Path | Why |
|---|---|---|
| Mutant **142 ns** frame | `04_R361H/production_100_200ns/` (`-dump 142000`) | Every holo system is built from it |
| Mutant **160 ns** docking receptor | `06_docking/20_literature_benchmarks/site_discovery_v1/inputs/receptor_160ns.pdbqt` | The rigid target for the S2 screen; required for any pose-vs-receptor contact analysis |
| Native (0 ns) mutant receptor | `06_docking/22_wt_vs_mut_dock/receptors/mut/0ns/` | Negative control for the native-seed hold test |
| Apo-mutant fitted trajectory | `apo_fit.xtc` (200 ns) | Source of the 21-frame ensemble dock and the pocket-openness scan |

Note the two-frame split that trips everyone: poses live in **160 ns** coordinates, MD
lives in **142 ns** coordinates. Pose-vs-receptor work uses `receptor_160ns.pdbqt`;
trajectory work uses the per-window `reference.pdb` (§4).

## 2. Ligand parameters — [C], and the real blocker

The force field in v1 has all CGenFF atomtypes but only a subset of bonded types, so a
fresh ligand cannot be built from it (see README Scope). Collect, per ligand:

- The CGenFF server `.str`, the `.mol2` input, and the neutral-microspecies SDF.
- `<RESN>.itp`, `<RESN>.prm`, `<RESN>.top`.
- **`<RESN>_parameters.itp` after backfill** — the file that actually makes `grompp` pass.
  Worked tuple counts: SOR 0 (needed none), REV 16, NIL 19, AVA 40, ZAV 51, LAR 58,
  ENT 61; IMT 1/5/24 and BIL 1/4/15 bond/angle/dihedral.

Locations: `07_ligand_md/fda_cgenff_20261103/<ligand>/` (batch 2),
`07_ligand_md/.../<ligand>_gromacs/` (batch 1, server GROMACS export),
`07_ligand_md/fda_cgenff_20261105/<ligand>/` (batch 3).

Ligands: **NIL, ZAV, SOR, BIL, LAR** (restorers / weak) · **ENT, REV, IMT** (negatives) ·
**AVA** (built, never run) · plus **Ro-31-8220 (R31)** and **Gö-6983 (GOP)**.

Two special cases to capture explicitly:

- **Ro-31-8220 core torsion refit** — the `CG2R57`⁴ dihedral refit against the GFN2-xTB
  scan (k₂ 1.88 → 15.2 kJ/mol). Without it Ro MD does not run at all. Collect the scan
  and the fitted parameter.
- **Sorafenib halogen lone pair** — the CGenFF 5.0 `.str` *before* and *after* stripping
  the `ATOM LP1` / `LONEPAIR COLI` lines and folding +0.05 onto Cl (−0.167 → −0.117).

## 3. Builds and run settings — [C]

- `07_ligand_md/campaign_builds/<KEY>_<timestamp>/` for each ligand above, including the
  matched **same-start apo** controls. Named builds called out in the provenance:
  `Ro_S2_142_20261021_174412`, `Ro_S2_native_20261102_134806`,
  `apo_S2_native_20261102_134812`, `NIL_S2_142_20261103_154122`,
  `GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/{holo,apo}`.
- Lesion screens: `lesion_ens_screen_20261026/ens{1..6}_*` (Ro),
  `lesion_ens_screen_Go_20261026/ens{1..6}_*` (Gö),
  `lesion_apo_20261027/apo_{126,150,153,156}ns`, `campaign_builds/apo_LESION_162_*`.
- The ligand-ladder `.mdp` set from a completed build's `prep/`: em, nvt, npt, npt_weak,
  **md_50ns** (and the 100/200 ns extension mdps). v1 only has the apo 100 ns ladder.
- `groups.ndx` convention — must be `[ Solute ]` + `[ Solvent ]`, not `PROT`.

## 4. MM/GBSA and decomposition inputs — [C]

- Scorer settings as used: `protein_B_vs_AC`, `igb=5`, `intdiel=1.0`, `extdiel=78.5`,
  `saltcon=0.15`, `PBRadii=3`, 310 K, no entropy.
- `mmpbsa_decomp.in` (within-6, superseded) and **`mmpbsa_decomp8.in`** (within-8, the
  reference) — the cutoff change is what fixed the A-protomer mislabeling.
- The per-dir chain index `abc.ndx` and the Python that writes it atom-by-atom from
  `reference.pdb` (named `gmx select` syntax fails under GROMACS 2025).
- Per window and per run, from each `full_protein_B_vs_AC/`: **`reference.pdb`** (author
  chains + native resids — the mapping everything else depends on), `complex.tpr`,
  `analysis.xtc`, `topol.top`, `DECOMP_BA_c8.dat`, `DECOMP_BC_c8.dat`, `DECOMP_PAIRS.dat`.
  Windows: 20–50, 50–100, 100–200 ns. **[Z]** for the `.xtc`.
- WT/mut source for the +33.5 damage number:
  `05_analysis/mmpbsa_gb_pairwise_20_100ns/{03_wt,04_R361H}/` —
  `_GMXMMPBSA_COM.pdb` **and** `COM_traj_0.xtc`. Use the COM `.pdb` as topology, not
  `COM.prmtop` (Chamber-style, MDAnalysis cannot parse it). Sequential→author resid
  offsets A+227 / B+115 / C−202.
- `05_analysis/mmpbsa_gb_pairwise_shared_200ns/100_200ns/{03_wt,04_R361H}/` and the
  pending `FINAL_DECOMP_MMPBSA.dat` files.

## 5. Docking screens — [C] for the S2 screen, [S] for the rest

| Item | Path |
|---|---|
| S2 focused re-dock of the approved library (4,333 variants) | `06_docking/s2_focused_redock_20261102/redock_results.csv` |
| Its driver | `scripts/focused_redock_S2_20261102.py` |
| wt-vs-mut dock (2,527 poses, focused + full_surface) | `06_docking/22_wt_vs_mut_dock/` |
| Pose consolidation / site clustering (53 clusters → 19 sites) | `20_literature_benchmarks/pose_consolidation_20261005_082758/site_clusters.json`, `indexes/site_representatives.json` |
| Gö/Ro discovery docks | `06_docking/20_literature_benchmarks/{site_discovery_v1,focused_followup_v1,boundary_correction_v1}` |
| Lesion ensemble dock (100 frames) + best pose | `06_docking/23_lesion_ensemble_dock_20261022_085452/`, `best_pose_Ro.pdb` |
| Ensemble re-dock of the four restorers (21 frames) | `scripts/ensemble_dock_restorers_20261109.sh` |

## 6. Pocket-openness analysis — [C] for the cryptic-site claim

`/home/rad/Desktop/eboczko/pocket_analysis_20261109/` plus `nil_pocket.pdb`,
`scripts/pocket_persist_20261109.sh`, `scripts/pocket_fix_20261109.sh`,
`pocket_openness_20261116.py`, `pocket_openness_perframe_20261116.csv`,
`pocket_openness_20261116.png`. This is the evidence for the corrected
open-and-engaged figure (35/2001 = 1.7%), and for why the naive "10% clash-free" is an
overcount.

## 7. Analysis scripts — [C]

Every per-compound number in the paper comes from one of these. Collect the whole
`eboczko/scripts/` set; the ones the provenance docs name:

Build/run: `build_campaign.py` (+ `build_campaign.py.bak_20261105`),
`build_fda_s2_20261103.py`, `build_batch3_20261105.py`, `build_{bil,sor}_only*.py`,
`finish_fda_20261103.py`, `cgenff_charmm2gmx.py`, `mk_prepare_ligand.py`,
`run_fda_pilot_20261103.py`, `run_nil_extend_20261104.py`, `run_zav_extend_20261105.py`,
`run_extend200_20261106.py`, `run_extend_multi_20261101.py`, `run_hold_test_20261102.py`,
`transplant_build_20261102.py`, `build_native_hold_20261102.py`,
`build_lesion_ens_screen_20261026.py`, `run_lesion_screen_20261026.py`,
`build_lesion_apo_20261027.py`, `run_lesion_apo_score_20261027.py`,
`run_go_bridge_20261028.sh`, `run_lesion_extend_20261028.py`,
`prepare_production_100ns.sh`, `meeko_serine_wrapper.py` *(both already in v1)*.

Scoring/decomp: `score_pair.py`, `score_pair_win_20261027.py`,
`score_fda_pilot{,2,3}_20261103.py`, `decomp_pair_20261105.py`,
`decomp_split_abc_20261109.py`, `decomp_clean_split_20261116.py`,
`decomp_split_report_20261110.py`, `decomp_corrected_sheet_v3_20261117.py`,
`decomp_tabulate_20261109.py`, `decomp_shift_20261107.py`, `seg_ddg_20261029.py`,
`damage_seg_20261102.py`.

Structure/contacts: `contact_network.py`, `analyze_lig_contacts_20261024.py`,
`contacts_10ns_v2_20261105.py`, `lig_fingerprint_20261105.py`,
`iface_decomp_20261105.py`, `interface_contacts_wtmut_20261102.py`,
`interface_pairs_wtmut_20261102.py`, `s2_rescue_pairs_20261102.py`,
`s2_rescue_pairs_go_20261102.py`, `s2_rescue_pairs_ro20100_20261102.py`,
`pairs_AC_20261102.py`, `bridge_contacts_20261117.py`, `trimer_geom_20261102.py`,
`rmsd_traj_20261102.py`, `allostery_rmsf_20261106.py`,
`lig_contacts_allostery_20261106.py`, `conform_contacts_20261107.py`,
`his399_vs_ddg_20261107.py`, `arm_persistence_20261026.py`,
`lesion_bridge_persistence_20261026.py`, `decomp_lig_20261024.py`,
`analyze_pose_segments.py`, `compare_energy_poses.py`, `analyze_interface_glue.py`,
`dock_rank_v2_20261105.py`, `nil_ext_analyze_20261105.py`,
`zav_ext_analyze_20261105.py`, `ext200_deep_analyze_20261106.py`.

## 8. Derived tables and figures — [S]

`Decomp_Bridges_CORRECTED_v3clean.xlsx` (sheet `Decomp_Corrected_v3`),
`decomp_table_20261109.csv`, `Bridge_Persistence_20261117.xlsx`
(sheets `Bridge_Persistence`, `Persistence_10ns`), `bridge_contacts_20261117.csv`,
`cap_s1_pose_energy.png`, `cap_s1_binding_by_residue.png`,
`cap_s1_binding_vs_interface.png`.

## 9. Trajectories — [Z], Zenodo only

Apo WT and R361H 0–200 ns · S2 apo 0–200 ns (the shared matched control) ·
Ro@S2 holo 0–200 ns · NIL and ZAV holo 0–200 ns · SOR, BIL, IMT, ENT, LAR, REV holo
0–50 ns · Gö@S2 holo 0–100 ns · CAP@S1 and CAP-019 holo + matched apos 0–100 ns ·
the lesion screens. Roughly 290 GiB of raw production in total, so expect to select
rather than deposit everything; state the selection rule in the Zenodo record.

---

## Environment to record alongside

GROMACS 2025.4 (`/usr/local/gromacs2025.4/bin/gmx`) · CHARMM36 Jul-2022 ·
CGenFF **4.6** for the protein port, **5.0** for the ligands · gmx_MMPBSA 1.6.4 ·
AutoDock Vina (exhaustiveness 16) · Meeko · RDKit · MDAnalysis · fpocket/mdpocket ·
PyMOL. Four conda environments, which matter because scripts are not interchangeable
between them: `vina` and CGenFF tooling under `miniforge3`; `md_tools` (run/score) under
`miniconda3`; `cg2g3` (Python 3.7 + networkx 2.3, for `cgenff_charmm2gmx.py`); `gmxmpbsa`;
`pocket_tools`.

## Known gaps to resolve before v2 ships

- No WT dock of the FDA shortlist and no WT holo MD — the mutant-selectivity axis is
  untested for every repurposing hit.
- One trajectory per condition; no independent-seed replicates.
- Bilastine has no extended-window ΔΔG and no footprint/allostery analysis.
- Sorafenib is missing its 50–100 ns window.
- `topology/mut/prep_A.log` and `prep_C.log` (v1 gap, collect with v2).

---

## Path audit, 2026-12-08 (run on YULRADSIMLABP01)

Corrections to the paths above, from an existence check on the workstation.

**Second root.** Scoring and decomposition outputs are **not** under the campaign root.
They live in **`/home/rad/Desktop/claude_out/`** (17 GB) — e.g.
`claude_out/fda_<LIG>_S2_142[_ext100|_ext200]/{holo,apo}/full_protein_B_vs_AC/` and
`claude_out/decomp_clean_20261116/`. Section 4 above should be read against that root.

**Confirmed present and complete**

| Item | Finding |
|---|---|
| Clean split decomp | **40 cells intact**: 20 `DECOMP_BA_c8.dat` + 20 `DECOMP_BC_c8.dat` |
| `mmpbsa_decomp8.in` | `claude_out/decomp_clean_20261116/` |
| `abc.ndx` | 20 copies, one per decomp dir |
| `DECOMP_PAIRS.dat` | 16 copies (the earlier merged pairwise decomp) |
| Backfilled ligand params | **427 `*_parameters.itp`** |
| 160 ns docking receptor | `06_docking/20_literature_benchmarks/site_discovery_v1/inputs/receptor_160ns.pdbqt` (472 KB) |
| 100–200 ns productions | `03_wt/production_100_200ns` and `04_R361H/production_100_200ns`, 6.7 GB each |
| CGenFF conversions | `fda_cgenff_20261103` 132 MB · `fda_cgenff_20261105` 264 KB · 27 `.str` |
| `scripts/` | 101 files, 876 KB |
| Pocket-openness set | `eboczko/pocket_analysis_20261109/`, 112 files, 175 MB |

**Absent — resolve before v2**

1. **`Decomp_Bridges_CORRECTED_v3clean.xlsx`** and **`Bridge_Persistence_20261117.xlsx`**
   are not on the workstation. Both are regenerable from the `.dat` files via
   `decomp_corrected_sheet_v3_20261117.py` and `bridge_contacts_20261117.py`; regenerate
   and deposit the script plus the output, not a hand-edited sheet. If either was edited
   by hand after generation, that version is off-machine and must be recovered first.
2. **`site_representatives.json`** not found (the 12-representative file behind the
   original alpha/beta convergence analysis).
3. **`site_clusters.json` exists only as an audit copy**, at
   `05_analysis/gon_ABC_followup/audit_20261008_072855/metadata/06_docking/20_literature_benchmarks/pose_consolidation_20261005_082758_438039/site_clusters.json`.
   The live `06_docking/.../pose_consolidation_20261005_082758` directory is gone. The
   19-site / 9-convergent survey derives from this file, so deposit the audit copy and
   label it as the of-record source.

**Two collection traps**

- **Scripts are split across two locations.** `decomp_clean_split_20261116.py` sits loose
  in `/home/rad/Desktop/`, not in `eboczko/scripts/`. Sweep the Desktop top level for
  strays as well as the `scripts/` directory.
- **Do not collect from the evidence mirror.** `/home/rad/Desktop/smad4_remote_inventory_20261019_065135/evidence/`
  is a full copy of the tree as of 2026-10-19. It contains its own
  `full_protein_B_vs_AC/` directories (most of the 285 found machine-wide) and will
  silently supply October snapshots in place of current files. **Exclude
  `*smad4_remote_inventory*` from every collection command.**

**Scale, for deposit planning**

`07_ligand_md/campaign_builds` is **144 GB**; the lesion sets add ~58 GB
(`lesion_ens_screen_20261026` 26 GB, `lesion_apo_20261027` 22 GB,
`lesion_ens_screen_Go_20261026` 9.5 GB); `claude_out` 17 GB. Git takes the inputs,
parameters, scripts and verdict tables (well under 200 MB); Zenodo takes a **selected**
trajectory subset with the selection rule stated in the record.

---

## What shipped, 2026-12-08

v2 is in this repo. 325 MB, 1700 files, `CHECKSUMS.sha256` covers the whole tree.
Transfer from the workstation was verified byte-for-byte (1575/1575 files matched their
pre-transfer checksums).

| Section above | Shipped as | Notes |
|---|---|---|
| 1. Frames and receptors | `frame/`, `docking/receptor_160ns.pdbqt` | 142 ns and 160 ns frames dumped `-pbc cluster` over `frame/prot_sp2.ndx` (protein+SP2, 9676 atoms); 58 SP2 lines and 627 CA per frame |
| 2. Ligand parameters | `params/` (65 MB) | per-batch CGenFF output + the backfilled `<RESN>_parameters.itp` set |
| 3. Builds and run settings | **Zenodo** | `campaign_builds` is 144 GB; the lesion screens add ~58 GB |
| 4. MM/GBSA and decomposition | `decomp/` (218 MB) | settings, `abc.ndx`, per-run `reference.pdb` (259 distinct), verdicts. Raw `.dat` → Zenodo |
| 5. Docking screens | `docking/` | receptor, `redock_results.csv`, wt-vs-mut summaries, `site_clusters_AUDIT_COPY.json` |
| 6. Pocket openness | `pocket_openness/` | the `.pdb` of mdpocket atoms is gzipped |
| 7. Analysis scripts | `scripts/eboczko_scripts/`, `scripts/desktop_strays/` | v1's eight apo build scripts stay flat in `scripts/`; they are **not** duplicated in the campaign set |
| 8. Derived tables | `tables/` | see below |
| 9. Trajectories | **Zenodo** | ~7.2 GB of scorer trajectories and raw decomp; selection rule to be stated in the Zenodo record |

### Spreadsheets — regenerated, with two deliberate exclusions

Both missing `.xlsx` were regenerated rather than recovered, so the deposit carries
script-plus-output with no manual step:

- `Decomp_Bridges_CORRECTED_v3.xlsx` and `_v3clean.xlsx` from
  `decomp_corrected_sheet_v3_20261117.py` and `decomp_corrected_sheet_v3clean_20261208.py`
  (the latter is the former with the invalid 20–200 aggregate excluded). 149 and 113 data
  rows; the 36-row difference is 4 ligands × 9 bridges × 1 window. All 40 split cells loaded.
- `Bridge_Persistence_20261117.xlsx` from `bridge_persistence_sheet_20261208.py`, written
  against the spec in `decomp_clean_provenance.md` §9 because the original sheet builder was
  not retained (`bridge_contacts_20261117.py` emits CSV only). 135 whole-window rows
  (9 bridges × 3 windows × 5 runs) and 810 binned rows (× 18 bins), with the absolute-time
  offset applied: all 18 bins from 20–30 to 190–200 ns, no collisions.

**Deliberately excluded.** `Decomp_Bridges_CORRECTED.xlsx` (16 Nov) is the **superseded
within-6 merged** decomposition — the file carrying ZAV's old −5.6 figure that the within-8
split corrects to **−12.0**. It is not in this repo and should not be cited.

**Open items**

1. `SMAD4_S2_tabulation_20261109*.xlsx` — five near-identical files on the workstation
   (`_v2`, `_v3`, `_v4`, `_newest`, and the bare name; two byte-identical at 24,652 bytes).
   None is deposited. Either pick one as of-record and add it, or record that
   `tables/decomp_table_20261109.csv` supersedes them.
2. `contact_persystem_20261118.csv` is deposited alongside `bridge_contacts_20261117.csv`.
   It is **newer** (18 Nov) and adds `state` and `group` columns, and its structure matches
   the two sheets of the persistence workbook — but **no generating script was found for
   it**, so the 17 Nov CSV (which has one) remains the of-record source.
3. Minor numeric discrepancy: `contact_persystem_20261118.csv` gives apo
   `Arg268C–Asp537B` occupancy **44.7%** at 20–50 ns where the project record says
   **44.5%**. Quote whichever file the manuscript cites.
