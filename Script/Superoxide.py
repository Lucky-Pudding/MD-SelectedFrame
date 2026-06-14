#!/usr/bin/env python3
"""
Superoxide.py - Main orchestration script for O2-FAD binding analysis pipeline.

This script coordinates multiple analysis stages:
1. Extract GRO frames from long O2-FAD binding events (calls 1_xtc2gro.py)
2. (Future) Post-process GRO files
3. (Future) Run MD simulations on extracted structures
4. (Future) Analyze results
"""

import os
import sys
import argparse
import subprocess
from datetime import datetime


# =========================
# Pipeline configuration
# =========================
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
STEP1_SCRIPT = os.path.join(SCRIPT_DIR, "1_xtc2gro.py")
STEP1_1_SCRIPT = os.path.join(SCRIPT_DIR, "1-1_FHM.py")
STEP2_SCRIPT = os.path.join(SCRIPT_DIR, "2_gro2xyz.py")
STEP3_SCRIPT = os.path.join(SCRIPT_DIR, "3_prepare_md_inputs.py")
STEP4_SCRIPT = os.path.join(SCRIPT_DIR, "4_prepare_gmx_inputs.py")
STEP5_BATCH_SCRIPT = os.path.join(SCRIPT_DIR, "5_run_gmx_step5_batch.py")

DEFAULT_OUTPUT_DIR = "../Binding_Analysis_Results"
DEFAULT_STEP1_ALL_EVENTS_CSV = "1_binding_events_all.csv"
DEFAULT_STEP1_LONG_EVENTS_CSV = "1_binding_events_over_5ns.csv"
DEFAULT_STEP1_FULL_FRAME_DIR = "1_Frame_Full"
DEFAULT_STEP1_O2_PROCESSED_DIR = "1_Frame_O2_Processed"
DEFAULT_STEP1_SYSTEM_NO_O2_DIR = "System_No_O2"
DEFAULT_STEP1_INPUT_O2_NO_VSITE_DIR = "O2_NoVSite"
DEFAULT_STEP1_OUTPUT_O2M_DIR = "O2M_NoVSite"
DEFAULT_STEP3_INPUT_ORIGINAL_DIR = "O2_Original"
DEFAULT_STEP3_INPUT_O2M_DIR = "O2M_NoVSite"
DEFAULT_STEP3_INPUT_NO_O2_DIR = "System_No_O2"
DEFAULT_STEP3_OUTPUT_DIR = "3_MD_Ready_Inputs"
DEFAULT_STEP4_OUTPUT_DIR = "4_GMX_Runs"
DEFAULT_STEP5_OUTPUT_DIR = "4_GMX_Runs"


def run_step1_1_fhm(args):
	# Step 1.1: Convert FHM cases from O2_NoVSite to O2M_NoVSite (FHM+O2 -> FDH+O2M)
	print("=" * 70)
	print("STEP 1.1: FHM-specific O2M conversion")
	print("=" * 70)

	processed_dir = os.path.join(args.output_dir, args.step1_o2_processed_dir)
	input_dir = os.path.join(processed_dir, args.step1_1_input_o2_no_vsite_dir)
	if not os.path.isdir(input_dir):
		print(f"Skipping step 1.1: no O2 no-vsite directory found at {input_dir}")
		return True
	input_gros = sorted([f for f in os.listdir(input_dir) if f.lower().endswith(".gro")])
	if not input_gros:
		if args.write_system_no_o2:
			print("Skipping step 1.1: no oxygen-containing GRO files were exported in --no-o2 mode.")
		else:
			print(f"Skipping step 1.1: no GRO files found in {input_dir}")
		return True

	cmd = [sys.executable, STEP1_1_SCRIPT]
	if args.output_dir != DEFAULT_OUTPUT_DIR:
		cmd.extend(["--output-dir", args.output_dir])
	if args.step1_o2_processed_dir != DEFAULT_STEP1_O2_PROCESSED_DIR:
		cmd.extend(["--input-processed-dir", args.step1_o2_processed_dir])
	if args.step1_1_input_o2_no_vsite_dir != DEFAULT_STEP1_INPUT_O2_NO_VSITE_DIR:
		cmd.extend(["--input-o2-no-vsite-dir", args.step1_1_input_o2_no_vsite_dir])
	if args.step1_1_output_o2m_dir != DEFAULT_STEP1_OUTPUT_O2M_DIR:
		cmd.extend(["--output-o2m-dir", args.step1_1_output_o2m_dir])
	if args.step1_1_overwrite:
		cmd.append("--overwrite")

	try:
		result = subprocess.run(cmd, check=True)
		print(f"\nStep 1.1 completed successfully (exit code: {result.returncode})")
		return True
	except subprocess.CalledProcessError as e:
		print(f"\nStep 1.1 failed with exit code: {e.returncode}")
		return False


def run_step4_gmx(args):
	# Step 4: Prepare Gromacs EM/MD input folders (no execution)
	print("=" * 70)
	print("STEP 4: Prepare Gromacs EM/MD input folders (no execution)")
	print("=" * 70)

	cmd = [sys.executable, STEP4_SCRIPT]
	if args.output_dir != DEFAULT_OUTPUT_DIR:
		cmd.extend(["--step3-root", os.path.join(args.output_dir, args.step3_output_dir)])
	if args.step4_mdref_dir != "../MDReference":
		cmd.extend(["--mdref-dir", args.step4_mdref_dir])
	if args.output_dir != DEFAULT_OUTPUT_DIR or args.step4_output_dir != DEFAULT_STEP4_OUTPUT_DIR:
		cmd.extend(["--output-root", os.path.join(args.output_dir, args.step4_output_dir)])
	if args.step4_prod_ps is not None:
		cmd.extend(["--prod-ps", str(args.step4_prod_ps)])
	elif args.step4_prod_ns is not None:
		cmd.extend(["--prod-ns", str(args.step4_prod_ns)])
	if args.step4_oxygen:
		cmd.extend(["--oxygen", args.step4_oxygen])
	if args.step4_case_glob != "*":
		cmd.extend(["--case-glob", args.step4_case_glob])
	if args.step4_overwrite:
		cmd.append("--overwrite")

	try:
		result = subprocess.run(cmd, check=True)
		print(f"\nStep 4 completed successfully (exit code: {result.returncode})")
		return True
	except subprocess.CalledProcessError as e:
		print(f"\nStep 4 failed with exit code: {e.returncode}")
		return False


def run_step5_batch(args):
	# Step 5: Run MD + trajectory batch via external step5 python runner
	print("=" * 70)
	print("STEP 5: Run MD + trajectory batch via external step5 python runner")
	print("=" * 70)

	step5_root = os.path.join(args.output_dir, args.step5_output_dir)
	cmd = [
		sys.executable,
		STEP5_BATCH_SCRIPT,
		"--oxygen",
		args.step5_oxygen,
		"--case-glob",
		args.step5_case_glob,
		"--mode",
		args.step5_mode,
		"--gpu-o2m",
		args.step5_gpu_o2m,
		"--gpu-o2q",
		args.step5_gpu_o2q,
		"--gpu-no-o2",
		args.step5_gpu_no_o2,
		"--gmx-cmd",
		args.step5_gmx_cmd,
		"--maxwarn",
		str(args.step5_maxwarn),
		"--threads",
		str(args.step5_threads),
		"--ntomp",
		str(args.step5_ntomp),
		"--ntmpi",
		str(args.step5_ntmpi),
		"--nb",
		args.step5_nb,
		"--pname",
		args.step5_pname,
		"--nname",
		args.step5_nname,
		"--salt-conc",
		str(args.step5_salt_conc),
		"--water-gro",
		args.step5_water_gro,
	]
	if args.output_dir != DEFAULT_OUTPUT_DIR or args.step5_output_dir != DEFAULT_STEP5_OUTPUT_DIR:
		cmd.extend(["--step5-root", step5_root])
	if args.step5_gpu_list:
		cmd.extend(["--gpu-list"] + args.step5_gpu_list)
	if args.step5_forcefield_parent:
		cmd.extend(["--forcefield-parent", args.step5_forcefield_parent])
	if args.step5_no_neutral:
		cmd.append("--no-neutral")

	if args.step5_dry_run:
		cmd.append("--dry-run")
	if args.step5_stop_on_error:
		cmd.append("--stop-on-error")

	try:
		result = subprocess.run(cmd, check=True)
		print(f"\nStep 5 completed successfully (exit code: {result.returncode})")
		return True
	except subprocess.CalledProcessError as e:
		print(f"\nStep 5 failed with exit code: {e.returncode}")
		return False


def run_step1_xtc2gro(args):
	# Step 1: Extract GRO frames from XTC trajectory for long O2-FAD binding events (calls 1_xtc2gro.py)
	print("=" * 70)
	print("STEP 1: Extract GRO frames from XTC trajectory")
	print("=" * 70)

	cmd = [sys.executable, STEP1_SCRIPT]

	if args.top:
		cmd.extend(["--top", args.top])
	if args.traj:
		cmd.extend(["--traj", args.traj])
	if args.fad_resname:
		cmd.extend(["--fad-resname", args.fad_resname])
	if args.o2_resnames:
		cmd.extend(["--o2-resnames"] + args.o2_resnames)
	if args.distance_cutoff != 5.0:
		cmd.extend(["--distance-cutoff", str(args.distance_cutoff)])
	if args.min_duration != 5.0:
		cmd.extend(["--min-duration", str(args.min_duration)])
	if args.merge_gap_ns != 0.5:
		cmd.extend(["--merge-gap-ns", str(args.merge_gap_ns)])
	if args.frame_interval_ps != 500.0:
		cmd.extend(["--frame-interval-ps", str(args.frame_interval_ps)])
	if args.target_frames:
		cmd.extend(["--target-frames", args.target_frames])
	if args.output_dir != DEFAULT_OUTPUT_DIR:
		cmd.extend(["--output-dir", args.output_dir])
	if args.step1_all_events_output != DEFAULT_STEP1_ALL_EVENTS_CSV:
		cmd.extend(["--all-events-output", args.step1_all_events_output])
	if args.step1_long_events_output != DEFAULT_STEP1_LONG_EVENTS_CSV:
		cmd.extend(["--output", args.step1_long_events_output])
	if args.step1_full_frame_dir != DEFAULT_STEP1_FULL_FRAME_DIR:
		cmd.extend(["--full-frame-dir", args.step1_full_frame_dir])
	if args.step1_o2_processed_dir != DEFAULT_STEP1_O2_PROCESSED_DIR:
		cmd.extend(["--o2-processed-dir", args.step1_o2_processed_dir])
	if args.skip_step1_gro_export:
		cmd.append("--skip-gro-export")
	if args.write_system_single_o2:
		cmd.append("--write-system-single-o2")
	if args.write_system_no_o2:
		cmd.append("--no-o2")
	if args.step1_system_no_o2_dir != DEFAULT_STEP1_SYSTEM_NO_O2_DIR:
		cmd.extend(["--system-no-o2-dir", args.step1_system_no_o2_dir])

	try:
		result = subprocess.run(cmd, check=True)
		print(f"\nStep 1 completed successfully (exit code: {result.returncode})")
		return True
	except subprocess.CalledProcessError as e:
		print(f"\nStep 1 failed with exit code: {e.returncode}")
		return False


def run_step2_gro2xyz(args):
	# Step 2: Extract FAD+O2 XYZ from GRO files
	print("=" * 70)
	print("STEP 2: Extract FAD+O2 XYZ from GRO files")
	print("=" * 70)

	cmd = [sys.executable, STEP2_SCRIPT]
	if args.output_dir != DEFAULT_OUTPUT_DIR:
		cmd.extend(["--output-dir", args.output_dir])
	if args.step2_input_processed_dir != DEFAULT_STEP1_O2_PROCESSED_DIR:
		cmd.extend(["--input-processed-dir", args.step2_input_processed_dir])
	if args.step2_input_o2_no_vsite_dir != "O2_NoVSite":
		cmd.extend(["--input-o2-no-vsite-dir", args.step2_input_o2_no_vsite_dir])
	if args.step2_input_o2_original_dir != "O2_Original":
		cmd.extend(["--input-o2-original-dir", args.step2_input_o2_original_dir])
	if args.step2_input_no_o2_dir != "System_No_O2":
		cmd.extend(["--input-no-o2-dir", args.step2_input_no_o2_dir])
	if args.step2_xyz_dir != "2_FAD_O2_XYZ":
		cmd.extend(["--xyz-dir", args.step2_xyz_dir])
	if args.step2_fad_xyz_dir != "2_FAD_XYZ":
		cmd.extend(["--fad-xyz-dir", args.step2_fad_xyz_dir])

	try:
		result = subprocess.run(cmd, check=True)
		print(f"\nStep 2 completed successfully (exit code: {result.returncode})")
		return True
	except subprocess.CalledProcessError as e:
		print(f"\nStep 2 failed with exit code: {e.returncode}")
		return False


def run_step3_prepare_md_inputs(args):
	# Step 3: Prepare MD-ready per-structure folders
	print("=" * 70)
	print("STEP 3: Prepare MD-ready per-structure folders")
	print("=" * 70)

	cmd = [sys.executable, STEP3_SCRIPT]
	if args.output_dir != DEFAULT_OUTPUT_DIR:
		cmd.extend(["--output-dir", args.output_dir])
	if args.step3_input_processed_dir != DEFAULT_STEP1_O2_PROCESSED_DIR:
		cmd.extend(["--input-processed-dir", args.step3_input_processed_dir])
	if args.step3_input_original_dir != DEFAULT_STEP3_INPUT_ORIGINAL_DIR:
		cmd.extend(["--input-original-dir", args.step3_input_original_dir])
	if args.step3_input_o2m_dir != DEFAULT_STEP3_INPUT_O2M_DIR:
		cmd.extend(["--input-o2m-dir", args.step3_input_o2m_dir])
	if args.step3_input_no_o2_dir != DEFAULT_STEP3_INPUT_NO_O2_DIR:
		cmd.extend(["--input-no-o2-dir", args.step3_input_no_o2_dir])
	if args.step3_md_params_dir != "../MDParameters":
		cmd.extend(["--md-params-dir", args.step3_md_params_dir])
	if args.step3_output_dir != DEFAULT_STEP3_OUTPUT_DIR:
		cmd.extend(["--step3-output-dir", args.step3_output_dir])

	try:
		result = subprocess.run(cmd, check=True)
		print(f"\nStep 3 completed successfully (exit code: {result.returncode})")
		return True
	except subprocess.CalledProcessError as e:
		print(f"\nStep 3 failed with exit code: {e.returncode}")
		return False


def parse_args():
	# Parse command-line arguments for pipeline configuration
	parser = argparse.ArgumentParser(
		description=(
			"Superoxide - O2-FAD binding analysis pipeline orchestrator."
			"\n\n"
			"Common usage: specify target frames and sampling interval, then skip step 5."
			"\n"
			"Key options:"
			"\n  --target-frames     Select frames (e.g., '241' or '241,300-320')."
			"\n  --target-frames     Select frames (1-based, e.g., '241' or '241,300-320' as in VMD)."
			"\n  --no-o2             Also export oxygen-free structures and enable the no-oxygen branch."
			"\n  --frame-interval-ps Sampling interval in ps (e.g., 500)."
			"\n  --skip-step5        Skip external MD batch execution."
		),
		formatter_class=argparse.RawDescriptionHelpFormatter,
		epilog="""
Examples:
  python Superoxide.py --help
  python Superoxide.py --target-frames 241 --frame-interval-ps 500 --skip-step5
  python Superoxide.py --target-frames 241 --no-o2 --skip-step5
  python Superoxide.py --target-frames 5081 --no-o2 --skip-step5
  python Superoxide.py --target-frames 241,300-320 --frame-interval-ps 200 --skip-step5
  python Superoxide.py --skip-step1 --no-o2 --skip-step5
		""",
	)

	# Step selection
	parser.add_argument(
		"--skip-step1",
		action="store_true",
		help="Skip step 1 (XTC to GRO frame extraction).",
	)
	parser.add_argument(
		"--skip-step2",
		action="store_true",
		help="Skip step 2 (GRO to XYZ extraction).",
	)
	parser.add_argument(
		"--skip-step1-1",
		action="store_true",
		help="Skip step 1.1 (FHM-specific O2->O2M conversion).",
	)
	parser.add_argument(
		"--skip-step3",
		action="store_true",
		help="Skip step 3 (prepare MD-ready folders).",
	)
	parser.add_argument(
		"--skip-step4",
		action="store_true",
		help="Skip step 4 (prepare EM/MD input folders only).",
	)
	parser.add_argument(
		"--skip-step5",
		action="store_true",
		help="Skip step 5 (run external step5 batch python script).",
	)

	# Input/output
	parser.add_argument("--top", default=None, help="Topology file (.gro). Auto-detect if omitted.")
	parser.add_argument("--traj", default=None, help="Trajectory file (.xtc). Auto-detect if omitted.")
	parser.add_argument(
		"--output-dir",
		default=DEFAULT_OUTPUT_DIR,
		help=f"Output folder for all results (default: {DEFAULT_OUTPUT_DIR})",
	)

	# Detection parameters
	parser.add_argument("--fad-resname", default=None, help="FAD residue name. Auto-detect if omitted.")
	parser.add_argument(
		"--o2-resnames",
		nargs="+",
		default=None,
		help="Oxygen residue names. Auto-detect if omitted.",
	)

	# Analysis parameters
	parser.add_argument(
		"--distance-cutoff",
		type=float,
		default=5.0,
		help="Binding distance cutoff in Angstrom (default: 5.0)",
	)
	parser.add_argument(
		"--min-duration",
		type=float,
		default=5.0,
		help="Minimum binding duration to report in ns (default: 5.0)",
	)
	parser.add_argument(
		"--merge-gap-ns",
		type=float,
		default=0.5,
		help="Merge neighboring events if gap <= this value in ns (default: 0.5)",
	)
	parser.add_argument(
		"--frame-interval-ps",
		type=float,
		default=500.0,
		help="Frame export interval in ps (default: 500.0)",
	)
	parser.add_argument(
		"--target-frames",
		default="",
		help="Optional Step1 frame whitelist, e.g. '241' or '241,300-320' (1-based).",
	)

	# Step 1 specific
	parser.add_argument(
		"--skip-step1-gro-export",
		action="store_true",
		help="Skip GRO export in step 1 (CSV only).",
	)
	parser.add_argument(
		"--write-system-single-o2",
		action="store_true",
		help="Enable optional System_Single_O2 output in step 1.",
	)
	parser.add_argument(
		"--no-o2",
		"--write-system-no-o2",
		dest="write_system_no_o2",
		action="store_true",
		help="Enable System_No_O2 output in step 1 with all oxygen residues removed.",
	)
	parser.add_argument(
		"--step1-all-events-output",
		default=DEFAULT_STEP1_ALL_EVENTS_CSV,
		help=f"Step 1 all-events CSV filename (default: {DEFAULT_STEP1_ALL_EVENTS_CSV})",
	)
	parser.add_argument(
		"--step1-long-events-output",
		default=DEFAULT_STEP1_LONG_EVENTS_CSV,
		help=f"Step 1 long-events CSV filename (default: {DEFAULT_STEP1_LONG_EVENTS_CSV})",
	)
	parser.add_argument(
		"--step1-full-frame-dir",
		default=DEFAULT_STEP1_FULL_FRAME_DIR,
		help=f"Step 1 full-frame folder (default: {DEFAULT_STEP1_FULL_FRAME_DIR})",
	)
	parser.add_argument(
		"--step1-o2-processed-dir",
		default=DEFAULT_STEP1_O2_PROCESSED_DIR,
		help=f"Step 1 processed GRO folder (default: {DEFAULT_STEP1_O2_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--step1-system-no-o2-dir",
		default=DEFAULT_STEP1_SYSTEM_NO_O2_DIR,
		help=f"Step 1 oxygen-free system folder (default: {DEFAULT_STEP1_SYSTEM_NO_O2_DIR})",
	)

	# Step 1.1 specific
	parser.add_argument(
		"--step1-1-input-o2-no-vsite-dir",
		default=DEFAULT_STEP1_INPUT_O2_NO_VSITE_DIR,
		help=f"Step 1.1 input O2 no-vsite folder (default: {DEFAULT_STEP1_INPUT_O2_NO_VSITE_DIR})",
	)
	parser.add_argument(
		"--step1-1-output-o2m-dir",
		default=DEFAULT_STEP1_OUTPUT_O2M_DIR,
		help=f"Step 1.1 output O2M folder (default: {DEFAULT_STEP1_OUTPUT_O2M_DIR})",
	)
	parser.add_argument(
		"--step1-1-overwrite",
		action="store_true",
		help="Overwrite existing O2M files in step 1.1.",
	)

	# Step 2 specific
	parser.add_argument(
		"--step2-input-processed-dir",
		default=DEFAULT_STEP1_O2_PROCESSED_DIR,
		help=f"Step 2 input processed folder name (default: {DEFAULT_STEP1_O2_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--step2-input-o2-no-vsite-dir",
		default="O2_NoVSite",
		help="Step 2 input subfolder for O2 no-vsite GRO files (default: O2_NoVSite)",
	)
	parser.add_argument(
		"--step2-input-o2-original-dir",
		default="O2_Original",
		help="Step 2 input subfolder for O2 original GRO files (default: O2_Original)",
	)
	parser.add_argument(
		"--step2-input-no-o2-dir",
		default="System_No_O2",
		help="Step 2 input subfolder for oxygen-free GRO files (default: System_No_O2)",
	)
	parser.add_argument(
		"--step2-xyz-dir",
		default="2_FAD_O2_XYZ",
		help="Step 2 output XYZ folder name (default: 2_FAD_O2_XYZ)",
	)
	parser.add_argument(
		"--step2-fad-xyz-dir",
		default="2_FAD_XYZ",
		help="Step 2 oxygen-free FAD XYZ folder name (default: 2_FAD_XYZ)",
	)

	# Step 3 specific
	parser.add_argument(
		"--step3-input-processed-dir",
		default=DEFAULT_STEP1_O2_PROCESSED_DIR,
		help=f"Step 3 input processed folder name (default: {DEFAULT_STEP1_O2_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--step3-input-original-dir",
		default=DEFAULT_STEP3_INPUT_ORIGINAL_DIR,
		help=f"Step 3 input subfolder for original oxygen GRO files (default: {DEFAULT_STEP3_INPUT_ORIGINAL_DIR})",
	)
	parser.add_argument(
		"--step3-input-o2m-dir",
		default=DEFAULT_STEP3_INPUT_O2M_DIR,
		help=f"Step 3 input subfolder for O2M GRO files (default: {DEFAULT_STEP3_INPUT_O2M_DIR})",
	)
	parser.add_argument(
		"--step3-input-no-o2-dir",
		default=DEFAULT_STEP3_INPUT_NO_O2_DIR,
		help=f"Step 3 input subfolder for oxygen-free GRO files (default: {DEFAULT_STEP3_INPUT_NO_O2_DIR})",
	)
	parser.add_argument(
		"--step3-md-params-dir",
		default="../MDParameters",
		help="Step 3 MDParameters folder relative to Script (default: ../MDParameters)",
	)
	parser.add_argument(
		"--step3-output-dir",
		default=DEFAULT_STEP3_OUTPUT_DIR,
		help=f"Step 3 output folder name (default: {DEFAULT_STEP3_OUTPUT_DIR})",
	)

	# Step 4 specific
	parser.add_argument(
		"--step4-mdref-dir",
		default="../MDReference",
		help="Step 4 MDReference folder relative to Script (default: ../MDReference)",
	)
	parser.add_argument(
		"--step4-output-dir",
		default=DEFAULT_STEP4_OUTPUT_DIR,
		help=f"Step 4 output folder name under output-dir (default: {DEFAULT_STEP4_OUTPUT_DIR})",
	)
	parser.add_argument(
		"--step4-gmx-cmd",
		default="gmx",
		help="Deprecated. Kept for compatibility; ignored in prepare-only step 4.",
	)
	parser.add_argument(
		"--step4-prod-ps",
		type=float,
		default=None,
		help="Step 4 production length override in ps (recommended for short tests, e.g. 50)",
	)
	parser.add_argument(
		"--step4-prod-ns",
		type=float,
		default=None,
		help="Step 4 production length override in ns",
	)
	parser.add_argument(
		"--step4-maxwarn",
		type=int,
		default=2,
		help="Deprecated. Kept for compatibility; ignored in prepare-only step 4.",
	)
	parser.add_argument(
		"--step4-threads",
		type=int,
		default=0,
		help="Deprecated. Kept for compatibility; ignored in prepare-only step 4.",
	)
	parser.add_argument(
		"--step4-forcefield-parent",
		default="",
		help="Deprecated. Kept for compatibility; ignored in prepare-only step 4.",
	)
	parser.add_argument(
		"--step4-oxygen",
		choices=["O2", "O2Q", "O2M", "NO_O2"],
		default="",
		help="Run only one system group in step 4",
	)
	parser.add_argument(
		"--step4-case-glob",
		default="*",
		help="Shell glob to select case directories in step 4",
	)
	parser.add_argument(
		"--step4-overwrite",
		action="store_true",
		help="Rebuild existing step 4 case directories",
	)
	parser.add_argument(
		"--step4-dry-run",
		action="store_true",
		help="Deprecated. Kept for compatibility; ignored in prepare-only step 4.",
	)
	parser.add_argument(
		"--step4-stop-on-error",
		action="store_true",
		help="Deprecated. Kept for compatibility; ignored in prepare-only step 4.",
	)

	# Step 5 specific (minimal pass-through to external batch script)
	parser.add_argument(
		"--step5-output-dir",
		default=DEFAULT_STEP5_OUTPUT_DIR,
		help=f"Step 5 root folder name under output-dir (default: {DEFAULT_STEP5_OUTPUT_DIR})",
	)
	parser.add_argument(
		"--step5-oxygen",
		choices=["BOTH", "ALL", "O2M", "O2Q", "NO_O2"],
		default="BOTH",
		help="Select system group(s) for step 5",
	)
	parser.add_argument(
		"--step5-case-glob",
		default="*",
		help="Case directory glob for step 5",
	)
	parser.add_argument(
		"--step5-dry-run",
		action="store_true",
		help="Dry run external step 5 batch script",
	)
	parser.add_argument(
		"--step5-stop-on-error",
		action="store_true",
		help="Stop step 5 queue on first failed case",
	)
	parser.add_argument(
		"--step5-mode",
		choices=["auto", "fixed", "rotate"],
		default="auto",
		help="Step 5 GPU scheduling mode (default: auto)",
	)
	parser.add_argument("--step5-gpu-o2m", default="0", help="GPU id for O2M in step5 fixed mode")
	parser.add_argument("--step5-gpu-o2q", default="1", help="GPU id for O2Q in step5 fixed mode")
	parser.add_argument("--step5-gpu-no-o2", default="0", help="GPU id for NO_O2 in step5 fixed mode")
	parser.add_argument(
		"--step5-gpu-list",
		nargs="+",
		default=["0", "1"],
		help="GPU id list for step5 rotate mode (default: 0 1)",
	)
	parser.add_argument("--step5-gmx-cmd", default="gmx", help="Gromacs command for step5")
	parser.add_argument("--step5-maxwarn", type=int, default=2, help="step5 grompp -maxwarn")
	parser.add_argument("--step5-threads", type=int, default=0, help="step5 mdrun -nt, 0 disables")
	parser.add_argument("--step5-ntomp", type=int, default=12, help="step5 mdrun -ntomp")
	parser.add_argument("--step5-ntmpi", type=int, default=1, help="step5 mdrun -ntmpi")
	parser.add_argument("--step5-nb", default="gpu", help="step5 mdrun -nb mode")
	parser.add_argument("--step5-forcefield-parent", default="", help="step5 grompp include parent path")
	parser.add_argument("--step5-pname", default="SOD", help="step5 genion positive ion name")
	parser.add_argument("--step5-nname", default="CLA", help="step5 genion negative ion name")
	parser.add_argument("--step5-no-neutral", action="store_true", help="Disable step5 genion -neutral")
	parser.add_argument("--step5-salt-conc", type=float, default=0.15, help="step5 genion salt concentration")
	parser.add_argument("--step5-water-gro", default="spc216.gro", help="step5 solvate water coordinate file")

	args = parser.parse_args()
	if args.step4_prod_ps is not None and args.step4_prod_ns is not None:
		parser.error("--step4-prod-ps and --step4-prod-ns are mutually exclusive")
	if args.step4_maxwarn < 0:
		parser.error("--step4-maxwarn must be >= 0")
	if args.step4_threads < 0:
		parser.error("--step4-threads must be >= 0")
	if args.step4_prod_ps is not None and args.step4_prod_ps <= 0:
		parser.error("--step4-prod-ps must be > 0")
	if args.step4_prod_ns is not None and args.step4_prod_ns <= 0:
		parser.error("--step4-prod-ns must be > 0")
	if args.step5_maxwarn < 0:
		parser.error("--step5-maxwarn must be >= 0")
	if args.step5_threads < 0:
		parser.error("--step5-threads must be >= 0")
	if args.step5_ntomp < 0:
		parser.error("--step5-ntomp must be >= 0")
	if args.step5_ntmpi < 0:
		parser.error("--step5-ntmpi must be >= 0")
	if args.step5_salt_conc <= 0:
		parser.error("--step5-salt-conc must be > 0")

	return args


def main():
	# Main pipeline orchestration logic
	args = parse_args()
	if args.output_dir == DEFAULT_OUTPUT_DIR:
		ts = datetime.now().strftime("%Y%m%d_%H%M%S")
		args.output_dir = f"{DEFAULT_OUTPUT_DIR}_{ts}"
	os.chdir(SCRIPT_DIR)

	print(f"\n{'='*70}")
	print("Superoxide - O2-FAD Binding Analysis Pipeline")
	print(f"{'='*70}")
	print(f"Working directory: {SCRIPT_DIR}\n")

	# Step 1: XTC to GRO frame extraction
	if not args.skip_step1:
		if not run_step1_xtc2gro(args):
			sys.exit(1)
	else:
		print("Skipping step 1 (XTC to GRO frame extraction).")

	# Step 1.1: FHM-specific O2->O2M conversion
	if not args.skip_step1_1:
		if not run_step1_1_fhm(args):
			sys.exit(1)
	else:
		print("Skipping step 1.1 (FHM-specific O2->O2M conversion).")

	# Step 2: GRO to XYZ extraction
	if not args.skip_step2:
		if not run_step2_gro2xyz(args):
			sys.exit(1)
	else:
		print("Skipping step 2 (GRO to XYZ extraction).")

	# Step 3: Prepare MD-ready folders
	if not args.skip_step3:
		if not run_step3_prepare_md_inputs(args):
			sys.exit(1)
	else:
		print("Skipping step 3 (prepare MD-ready folders).")

	# Step 4: Prepare EM/MD input folders only
	if not args.skip_step4:
		if not run_step4_gmx(args):
			sys.exit(1)
	else:
		print("Skipping step 4 (prepare EM/MD input folders only).")

	# Step 5: External batch runner
	if not args.skip_step5:
		if not run_step5_batch(args):
			sys.exit(1)
	else:
		print("Skipping step 5 (external batch runner).")

	print(f"\n{'='*70}")
	print("Pipeline execution completed!")
	print(f"{'='*70}\n")


if __name__ == "__main__":
	main()
