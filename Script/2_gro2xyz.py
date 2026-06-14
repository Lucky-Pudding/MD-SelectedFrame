#!/usr/bin/env python3
import os
import argparse
from typing import List, Tuple


# =========================
# User-editable defaults
# =========================
DEFAULT_OUTPUT_DIR = "../Binding_Analysis_Results"
DEFAULT_INPUT_PROCESSED_DIR = "1_Frame_O2_Processed"
DEFAULT_INPUT_O2_NO_VSITE_DIR = "O2_NoVSite"
DEFAULT_INPUT_O2_ORIGINAL_DIR = "O2_Original"
DEFAULT_INPUT_NO_O2_DIR = "System_No_O2"
DEFAULT_OUTPUT_XYZ_DIR = "2_FAD_O2_XYZ"
DEFAULT_OUTPUT_FAD_XYZ_DIR = "2_FAD_XYZ"

FAD_CANDIDATE_RESNAMES = ["FAD", "FHM", "FDH", "FAM"]
O2_CANDIDATE_RESNAMES = ["O2", "O2Q", "O2M"]


def parse_args():
	# Parse command-line arguments for extracting FAD and O2 atoms from GRO files
	parser = argparse.ArgumentParser(
		description="Extract FAD and oxygen atoms from GRO files and write XYZ files."
	)
	parser.add_argument(
		"--output-dir",
		default=DEFAULT_OUTPUT_DIR,
		help=f"Base output directory from step 1 (default: {DEFAULT_OUTPUT_DIR})",
	)
	parser.add_argument(
		"--input-processed-dir",
		default=DEFAULT_INPUT_PROCESSED_DIR,
		help=f"Step 1 processed GRO directory name (default: {DEFAULT_INPUT_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--input-o2-no-vsite-dir",
		default=DEFAULT_INPUT_O2_NO_VSITE_DIR,
		help=f"Subdir name for O2 no-vsite GRO files (default: {DEFAULT_INPUT_O2_NO_VSITE_DIR})",
	)
	parser.add_argument(
		"--input-o2-original-dir",
		default=DEFAULT_INPUT_O2_ORIGINAL_DIR,
		help=f"Subdir name for O2 original GRO files (default: {DEFAULT_INPUT_O2_ORIGINAL_DIR})",
	)
	parser.add_argument(
		"--input-no-o2-dir",
		default=DEFAULT_INPUT_NO_O2_DIR,
		help=f"Subdir name for oxygen-free GRO files (default: {DEFAULT_INPUT_NO_O2_DIR})",
	)
	parser.add_argument(
		"--xyz-dir",
		default=DEFAULT_OUTPUT_XYZ_DIR,
		help=f"Output subdir name for XYZ files (default: {DEFAULT_OUTPUT_XYZ_DIR})",
	)
	parser.add_argument(
		"--fad-xyz-dir",
		default=DEFAULT_OUTPUT_FAD_XYZ_DIR,
		help=f"Output subdir name for oxygen-free FAD XYZ files (default: {DEFAULT_OUTPUT_FAD_XYZ_DIR})",
	)
	return parser.parse_args()


def choose_input_dir(processed_dir: str, no_vsite_dir: str, original_dir: str) -> Tuple[str, List[str]]:
	# Choose input directory and GRO files for extraction
	path_no_vsite = os.path.join(processed_dir, no_vsite_dir)
	path_original = os.path.join(processed_dir, original_dir)

	files_no_vsite = []
	files_original = []
	if os.path.isdir(path_no_vsite):
		files_no_vsite = sorted([f for f in os.listdir(path_no_vsite) if f.lower().endswith(".gro")])
	if os.path.isdir(path_original):
		files_original = sorted([f for f in os.listdir(path_original) if f.lower().endswith(".gro")])

	# O2Q case usually has no-vsite files; O2 case may only have original files.
	if files_no_vsite:
		return path_no_vsite, files_no_vsite
	if files_original:
		return path_original, files_original

	raise FileNotFoundError("No input GRO files found in O2_NoVSite or O2_Original subdirectories.")


def guess_element(atom_name: str) -> str:
	# Guess element symbol from atom name
	letters = "".join([c for c in atom_name if c.isalpha()])
	if not letters:
		return "X"
	return letters[0].upper()


def parse_gro_line(line: str):
	# Parse a GRO atom line and extract coordinates
	resname = line[5:10].strip()
	atom_name = line[10:15].strip()
	# Be tolerant to slight column drift: parse coordinates from tail tokens.
	parts = line.split()
	if len(parts) < 3:
		raise ValueError(f"Invalid GRO atom line (too few fields): {line.rstrip()}")
	x_nm = float(parts[-3])
	y_nm = float(parts[-2])
	z_nm = float(parts[-1])
	return resname, atom_name, x_nm, y_nm, z_nm


def extract_fad_o2_atoms(gro_path: str):
	# Extract FAD and O2 atoms from GRO file for XYZ output
	fad_set = set(FAD_CANDIDATE_RESNAMES)
	o2_set = set(O2_CANDIDATE_RESNAMES)

	with open(gro_path, "r", encoding="utf-8") as f:
		lines = f.readlines()

	if len(lines) < 3:
		return []

	atom_count = int(lines[1].strip())
	atom_lines = lines[2:2 + atom_count]

	selected = []
	for line in atom_lines:
		if len(line) < 44:
			continue
		resname, atom_name, x_nm, y_nm, z_nm = parse_gro_line(line)
		if (resname in fad_set) or (resname in o2_set):
			# XYZ commonly stores coordinates in Angstrom, convert nm -> Angstrom.
			x_a = x_nm * 10.0
			y_a = y_nm * 10.0
			z_a = z_nm * 10.0
			selected.append((guess_element(atom_name), atom_name, resname, x_a, y_a, z_a))

	return selected


def extract_fad_only_atoms(gro_path: str):
	# Extract FAD-only atoms from GRO file for XYZ output
	fad_set = set(FAD_CANDIDATE_RESNAMES)

	with open(gro_path, "r", encoding="utf-8") as f:
		lines = f.readlines()

	if len(lines) < 3:
		return []

	atom_count = int(lines[1].strip())
	atom_lines = lines[2:2 + atom_count]

	selected = []
	for line in atom_lines:
		if len(line) < 44:
			continue
		resname, atom_name, x_nm, y_nm, z_nm = parse_gro_line(line)
		if resname in fad_set:
			x_a = x_nm * 10.0
			y_a = y_nm * 10.0
			z_a = z_nm * 10.0
			selected.append((guess_element(atom_name), atom_name, resname, x_a, y_a, z_a))

	return selected


def write_xyz(xyz_path: str, atoms, comment: str):
	# Write extracted atoms to XYZ file
	with open(xyz_path, "w", encoding="utf-8", newline="\n") as f:
		f.write(f"{len(atoms)}\n")
		f.write(comment + "\n")
		for element, atom_name, resname, x, y, z in atoms:
			f.write(f"{element:2s} {x:12.6f} {y:12.6f} {z:12.6f}  # {resname}:{atom_name}\n")


def main():
	args = parse_args()

	script_dir = os.path.dirname(os.path.abspath(__file__))
	parent_dir = os.path.dirname(script_dir)
	traj_dir = os.path.join(parent_dir, "Trajectory")  # Data files are in Trajectory folder
	os.chdir(traj_dir)
	print(f"Working directory: {traj_dir}")

	base_output_dir = os.path.join(traj_dir, args.output_dir)
	processed_candidates = [
		args.input_processed_dir,
		"1_Frame_O2_Processed",
		"Frame_O2_Processed",
	]
	processed_dir = None
	for candidate in processed_candidates:
		candidate_path = os.path.join(base_output_dir, candidate)
		if os.path.isdir(candidate_path):
			processed_dir = candidate_path
			break
	if processed_dir is None:
		raise FileNotFoundError(
			f"Processed directory not found under {base_output_dir}. Tried: {', '.join(processed_candidates)}"
		)

	try:
		input_dir, gro_files = choose_input_dir(
			processed_dir=processed_dir,
			no_vsite_dir=args.input_o2_no_vsite_dir,
			original_dir=args.input_o2_original_dir,
		)
	except FileNotFoundError:
		input_dir, gro_files = None, []

	if input_dir is not None:
		print(f"Using GRO input folder: {input_dir}")
		print(f"Found {len(gro_files)} GRO files")

		xyz_dir = os.path.join(traj_dir, args.output_dir, args.xyz_dir)
		os.makedirs(xyz_dir, exist_ok=True)

		written = 0
		for gro_name in gro_files:
			gro_path = os.path.join(input_dir, gro_name)
			atoms = extract_fad_o2_atoms(gro_path)
			if not atoms:
				continue

			base = os.path.splitext(gro_name)[0]
			xyz_name = f"{base}.xyz"
			xyz_path = os.path.join(xyz_dir, xyz_name)
			write_xyz(xyz_path, atoms, "FAD + O2 atoms extracted from GRO")
			written += 1

		print(f"Wrote {written} XYZ files to: {xyz_dir}")
	else:
		print("No oxygen-containing GRO inputs found; skipping FAD+O2 XYZ export.")

	no_o2_dir = os.path.join(processed_dir, args.input_no_o2_dir)
	if os.path.isdir(no_o2_dir):
		no_o2_gro_files = sorted([f for f in os.listdir(no_o2_dir) if f.lower().endswith(".gro")])
		if no_o2_gro_files:
			fad_xyz_dir = os.path.join(traj_dir, args.output_dir, args.fad_xyz_dir)
			os.makedirs(fad_xyz_dir, exist_ok=True)

			fad_written = 0
			for gro_name in no_o2_gro_files:
				gro_path = os.path.join(no_o2_dir, gro_name)
				atoms = extract_fad_only_atoms(gro_path)
				if not atoms:
					continue

				base = os.path.splitext(gro_name)[0]
				xyz_name = f"{base}.xyz"
				xyz_path = os.path.join(fad_xyz_dir, xyz_name)
				write_xyz(xyz_path, atoms, "FAD-only atoms extracted from oxygen-free GRO")
				fad_written += 1

			print(f"Wrote {fad_written} oxygen-free FAD XYZ files to: {fad_xyz_dir}")
			return

	if input_dir is None:
		raise FileNotFoundError(
			f"No input GRO files found in {args.input_o2_no_vsite_dir}, {args.input_o2_original_dir}, or {args.input_no_o2_dir}."
		)


if __name__ == "__main__":
	main()
