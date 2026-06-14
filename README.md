# Superoxide Pipeline README

This README documents the currently implemented 5-step workflow:

1. Step 1: Detect O2-FAD binding events and export GRO snapshots
2. Step 1.1: FHM-specific conversion from O2 to O2M
3. Step 2: Extract FAD+O2 coordinates to XYZ
4. Step 3: Build MD-ready per-case input folders
5. Step 4: Prepare Gromacs run folders (no simulation yet)
6. Step 5: Run single-case Gromacs workflow (solvate, ions, EM, NVT, NPT, MD, trajectory post-process)

## 1. Python Environment

### Development environment used

- Conda env: `gmx_clean`
- Python: `3.9.x`
- numpy: `1.26.4`
- tqdm: `4.67.1`
- MDAnalysis: `2.7.0`

### Suggested Linux setup

```bash
conda create -n gmx_clean python=3.9 -y
conda activate gmx_clean
pip install numpy==1.26.4 tqdm==4.67.1 MDAnalysis==2.7.0
```

Notes:

- `os/sys/argparse/re/shutil/subprocess` are standard-library modules.
- Step 4 and Step 5 rely on a working `gmx` command on Linux.

## 2. Project Layout

Expected folders:

- `Trajectory/`: input trajectory files (for example `em.gro`, `md_sysfit50ps.xtc`)
- `Script/`: Python and shell scripts
- `MDParameters/`: topology and `.itp` templates for Step 3
- `MDReference/`: `.mdp` files for Step 4/5
- `Binding_Analysis_Results/`: output root for pipeline artifacts

## 3. Main Entrypoint

Main orchestrator: `Script/0_Superoxide.py`

You can skip individual steps:

- `--skip-step1`
- `--skip-step1-1`
- `--skip-step2`
- `--skip-step3`
- `--skip-step4`
- `--skip-step5`

Example (run only Step 3 onward prerequisites already done):

```bash
python Script/0_Superoxide.py --skip-step1 --skip-step1-1 --skip-step2
```

Common no-oxygen switch:

- Use `--no-o2` when you also want an oxygen-free `Protein + FAD` branch.

## 4. Step 1: Binding Detection and GRO Export

Script: `Script/1_xtc2gro.py`

Core behavior:

- Reads `gro + xtc` trajectory data.
- Detects O2/FAD binding events by minimum atom distance.
- Writes all merged events and long events CSV.
- For long events, exports frame snapshots at fixed interval.
- Supports explicit frame whitelist export via `--target-frames` (for example `241` or `241,300-320`).
- Removes solvent/ions (`SOL/SOD/CLA`) before downstream exports.
- Writes O2-processed system files where only the target event oxygen residue is kept.

Typical outputs:

- `Binding_Analysis_Results/1_binding_events_all.csv`
- `Binding_Analysis_Results/1_binding_events_over_5ns.csv`
- `Binding_Analysis_Results/1_Frame_Full/`
- `Binding_Analysis_Results/1_Frame_O2_Processed/O2_Original/`
- `Binding_Analysis_Results/1_Frame_O2_Processed/O2_NoVSite/`
- `Binding_Analysis_Results/1_Frame_O2_Processed/System_No_O2/` (when enabled)

Important detail:

- Exported `O2_Original` / `O2_NoVSite` systems keep only the event-target oxygen molecule(s) and drop other oxygen residues.
- Optional `System_No_O2` export drops all oxygen residues, which is useful when you want the protein/FAD structure directly.
- If `--target-frames` is set, only those frame indices are exported into case files.

## 5. Step 1.1: FHM-specific O2M Conversion

Script: `Script/1-1_FHM.py`

Core behavior:

- Input: `1_Frame_O2_Processed/O2_NoVSite/*.gro`
- Processes only FHM-containing cases.
- Renames `FHM -> FDH`.
- Renames oxygen residue `O2/O2Q -> O2M` and oxygen atom names to `O1/O2/...`.
- Output: `1_Frame_O2_Processed/O2M_NoVSite/*.gro`

## 6. Step 2: Extract FAD+O2 XYZ

Script: `Script/2_gro2xyz.py`

Core behavior:

- Reads processed GRO files from Step 1 outputs.
- Extracts FAD + oxygen coordinates.
- If `System_No_O2` exists, also writes oxygen-free FAD-only XYZ files.
- Writes XYZ files for inspection and analysis.

Typical output:

- `Binding_Analysis_Results/2_FAD_O2_XYZ/*.xyz`
- `Binding_Analysis_Results/2_FAD_XYZ/*.xyz` (when `System_No_O2` exists)

## 7. Step 3: Prepare MD-ready Case Folders

Script: `Script/3_prepare_md_inputs.py`

Core behavior:

- Scans `O2_Original`, `O2M_NoVSite`, and optional `System_No_O2` GRO outputs.
- Auto-detects oxygen type (`O2/O2Q/O2M`) and FAD type (`FAD/FHM/FDH/FAM`).
- Creates grouped output folders by oxygen type:
  - `Binding_Analysis_Results/3_MD_Ready_Inputs/O2/`
  - `Binding_Analysis_Results/3_MD_Ready_Inputs/O2Q/`
  - `Binding_Analysis_Results/3_MD_Ready_Inputs/O2M/`
  - `Binding_Analysis_Results/3_MD_Ready_Inputs/NO_O2/`
- Copies only required parameter files per case.
- Rewrites each case `topol.top`:
  - include correct FAD and oxygen `.itp`
  - rewrite `[ molecules ]` counts based on actual `system.gro` residue counts
- `NO_O2` cases omit oxygen `.itp` and oxygen molecule entries.

Each case contains at least:

- `system.gro`
- `topol.top`
- `Protein_chain_A.itp`
- `porse.itp`
- matched FAD `.itp` (+ optional `porse_<FAD>.itp`)
- matched oxygen `.itp`

## 8. Step 4: Prepare Gromacs Run Directories (No Run)

Script: `Script/4_prepare_gmx_inputs.py`

Design goal:

- Create independent run folders per case from Step 3 output.
- Build `input/`, `reference/`, `output/` structure.
- Optionally override production length by rewriting `nsteps` in `md-charmm.mdp`.
- Does not run `gmx`; preparation only.

Default input:

- `Binding_Analysis_Results/3_MD_Ready_Inputs/`

Default references:

- `MDReference/*.mdp`

Default output root:

- `Binding_Analysis_Results/4_GMX_Runs/`
- Includes `NO_O2/` when oxygen-free Step 3 cases exist.

Per-case folder layout:

- `input/`: copied `system.gro/topol.top/*.itp`
- `reference/`: copied `.mdp` files
- `output/`: reserved for Step 5 generated files

Production length override:

- `--prod-ns` or `--prod-ps`
- script parses `dt` from `md-charmm.mdp`
- computes `nsteps = round(prod_ps / dt)`

## 9. Step 5: Run One Case End-to-End in Gromacs

Script: `Script/5_run_gmx_step5.sh`

Single-case workflow:

1. `solvate`
2. `genion` preparation (`grompp` for ions)
3. `genion`
4. EM
5. NVT
6. NPT
7. production MD
8. trajectory post-process (`nojump`, `center`, `fit`)

Input expectations (case-root mode):

- `<case>/input/system.gro`
- `<case>/input/topol.top`
- `<case>/reference/ions.mdp`
- `<case>/reference/emin-charmm.mdp`
- `<case>/reference/nvt-charmm.mdp`
- `<case>/reference/npt-charmm.mdp`
- `<case>/reference/md-charmm.mdp`

Trajectory outputs are written to sibling folder:

- `<case>/Trajact/md_nojump.xtc`
- `<case>/Trajact/md_center50ps.xtc`
- `<case>/Trajact/md_sysfit50ps.xtc`

## 10. Step 5 Batch Runner

Script: `Script/5_run_gmx_step5_batch.py`

Core behavior:

- Traverses `4_GMX_Runs/<oxygen>/<case>/`
- Launches `5_run_gmx_step5.sh` for each case
- Supports GPU scheduling modes:
  - `auto`
  - `fixed`
  - `rotate`
- `--oxygen NO_O2` runs only oxygen-free cases, while `--oxygen ALL` includes `NO_O2` together with `O2M/O2Q`.

## 11. Recommended Execution Order

```bash
# 1) Run full pipeline
python Script/0_Superoxide.py

# 1.1) Run full pipeline but export only selected Step1 frames
python Script/0_Superoxide.py --target-frames 241

# 1.2) Export selected frames and also build the oxygen-free branch
python Script/0_Superoxide.py --target-frames 241 --no-o2

# 1.3) Export a frame outside O2-binding events in pure no-oxygen mode
python Script/0_Superoxide.py --target-frames 5081 --no-o2 --skip-step5

# 1.4) Export selected frame ranges only
python Script/0_Superoxide.py --target-frames 241,300-320

# 2) Re-run from Step 3 (if Step 1/2 outputs already available)
python Script/0_Superoxide.py --skip-step1 --skip-step1-1 --skip-step2

# 2.1) Re-run from Step 3 for the oxygen-free branch
python Script/0_Superoxide.py --skip-step1 --skip-step1-1 --skip-step2 --no-o2

# 3) Prepare run folders only
python Script/4_prepare_gmx_inputs.py

# 4) Run one oxygen-free case in Step 5
bash Script/5_run_gmx_step5.sh --case-root Binding_Analysis_Results/4_GMX_Runs/NO_O2/<case_name>

# 5) Run one O2M case in Step 5
bash Script/5_run_gmx_step5.sh --case-root Binding_Analysis_Results/4_GMX_Runs/O2M/<case_name>

# 6) Batch run Step 5
python Script/5_run_gmx_step5_batch.py --oxygen BOTH --mode auto

# 7) Batch run the oxygen-free branch only
python Script/5_run_gmx_step5_batch.py --oxygen NO_O2 --mode auto
```

## 12. Notes and Current Scope

- Step 5 currently includes EM + NVT + NPT + production MD (fully implemented in shell runner).
- Post-run deeper analysis is not part of this script set.
- If `grompp` cannot find forcefield includes, use:

```bash
bash Script/5_run_gmx_step5.sh --case-root <case_root> --forcefield-parent /path/to/parent
```

where `/path/to/parent/charmm36_2022.ff/` exists.
