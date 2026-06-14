#!/usr/bin/env python3
import os
import re
import shutil
import argparse
from typing import List, Optional


DEFAULT_OUTPUT_DIR = "../Binding_Analysis_Results"
DEFAULT_STEP1_PROCESSED_DIR = "1_Frame_O2_Processed"
DEFAULT_INPUT_ORIGINAL_DIR = "O2_Original"
DEFAULT_INPUT_O2M_DIR = "O2M_NoVSite"
DEFAULT_INPUT_NO_O2_DIR = "System_No_O2"
DEFAULT_MD_PARAMS_DIR = "../MDParameters"
DEFAULT_STEP3_OUTPUT_DIR = "3_MD_Ready_Inputs"

OXYGEN_RESNAMES = ("O2", "O2Q", "O2M")
FAD_RESNAMES = ("FAD", "FHM", "FDH", "FAM")
NO_OXYGEN_GROUP = "NO_O2"


def parse_args():
	# Parse command-line arguments for preparing MD-ready folders from processed GRO files
	parser = argparse.ArgumentParser(
		description="Prepare per-structure MD-ready folders from processed GRO files."
	)
	parser.add_argument(
		"--output-dir",
		default=DEFAULT_OUTPUT_DIR,
		help=f"Base output directory from previous steps (default: {DEFAULT_OUTPUT_DIR})",
	)
	parser.add_argument(
		"--input-processed-dir",
		default=DEFAULT_STEP1_PROCESSED_DIR,
		help=f"Processed GRO directory name (default: {DEFAULT_STEP1_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--input-original-dir",
		default=DEFAULT_INPUT_ORIGINAL_DIR,
		help=f"Input subfolder for original oxygen GRO files (default: {DEFAULT_INPUT_ORIGINAL_DIR})",
	)
	parser.add_argument(
		"--input-o2m-dir",
		default=DEFAULT_INPUT_O2M_DIR,
		help=f"Input subfolder for O2M GRO files (default: {DEFAULT_INPUT_O2M_DIR})",
	)
	parser.add_argument(
		"--input-no-o2-dir",
		default=DEFAULT_INPUT_NO_O2_DIR,
		help=f"Input subfolder for oxygen-free GRO files (default: {DEFAULT_INPUT_NO_O2_DIR})",
	)
	parser.add_argument(
		"--md-params-dir",
		default=DEFAULT_MD_PARAMS_DIR,
		help=f"Folder containing topology/itp templates (default: {DEFAULT_MD_PARAMS_DIR})",
	)
	parser.add_argument(
		"--step3-output-dir",
		default=DEFAULT_STEP3_OUTPUT_DIR,
		help=f"Output folder name for MD-ready cases (default: {DEFAULT_STEP3_OUTPUT_DIR})",
	)
	return parser.parse_args()


def list_gro_files(path: str) -> List[str]:
	# List all GRO files in the given directory
	if not os.path.isdir(path):
		return []
	return sorted([f for f in os.listdir(path) if f.lower().endswith(".gro")])


def detect_oxygen_resname(gro_path: str) -> str:
	# Detect oxygen residue name in GRO file
	with open(gro_path, "r", encoding="utf-8") as f:
		lines = f.readlines()

	if len(lines) < 3:
		raise ValueError(f"Invalid GRO file (too short): {gro_path}")

	try:
		atom_count = int(lines[1].strip())
	except ValueError as exc:
		raise ValueError(f"Invalid atom count in GRO header: {gro_path}") from exc

	atom_lines = lines[2:2 + atom_count]
	found = set()
	for line in atom_lines:
		if len(line) < 10:
			continue
		resname = line[5:10].strip()
		if resname in OXYGEN_RESNAMES:
			found.add(resname)

	if not found:
		raise ValueError(f"No oxygen residue detected in GRO: {gro_path}")
	if len(found) > 1:
		raise ValueError(f"Multiple oxygen residue types found {sorted(found)} in GRO: {gro_path}")
	return found.pop()


def detect_fad_resname(gro_path: str) -> str:
	# Detect FAD-like residue name in GRO file
	with open(gro_path, "r", encoding="utf-8") as f:
		lines = f.readlines()

	if len(lines) < 3:
		raise ValueError(f"Invalid GRO file (too short): {gro_path}")

	try:
		atom_count = int(lines[1].strip())
	except ValueError as exc:
		raise ValueError(f"Invalid atom count in GRO header: {gro_path}") from exc

	atom_lines = lines[2:2 + atom_count]
	found = set()
	for line in atom_lines:
		if len(line) < 10:
			continue
		resname = line[5:10].strip()
		if resname in FAD_RESNAMES:
			found.add(resname)

	if not found:
		raise ValueError(f"No FAD-like residue detected in GRO: {gro_path}")
	if len(found) > 1:
		raise ValueError(f"Multiple FAD residue types found {sorted(found)} in GRO: {gro_path}")
	return found.pop()


def count_residue_molecules(gro_path: str, resname: str) -> int:
	# Count number of molecules for a given residue name in GRO file
	with open(gro_path, "r", encoding="utf-8") as f:
		lines = f.readlines()

	if len(lines) < 3:
		raise ValueError(f"Invalid GRO file (too short): {gro_path}")

	try:
		atom_count = int(lines[1].strip())
	except ValueError as exc:
		raise ValueError(f"Invalid atom count in GRO header: {gro_path}") from exc

	atom_lines = lines[2:2 + atom_count]
	residue_keys = set()
	for line in atom_lines:
		if len(line) < 10:
			continue
		line_resname = line[5:10].strip()
		if line_resname != resname:
			continue
		resid_text = line[0:5].strip()
		try:
			resid = int(resid_text)
		except ValueError:
			continue
		residue_keys.add((line_resname, resid))

	return len(residue_keys)


def choose_o2_itp_filename(md_params_dir: str, oxygen_resname: str) -> str:
	# Choose the correct .itp filename for oxygen residue
	if oxygen_resname == "O2":
		return "O2.itp"
	if oxygen_resname == "O2M":
		return "O2M.itp"
	if oxygen_resname == "O2Q":
		candidate = os.path.join(md_params_dir, "O2Q.itp")
		if os.path.isfile(candidate):
			return "O2Q.itp"
		fallback = os.path.join(md_params_dir, "QR-O2.itp")
		if os.path.isfile(fallback):
			return "QR-O2.itp"
		raise FileNotFoundError("Neither O2Q.itp nor QR-O2.itp found in MDParameters.")
	raise ValueError(f"Unsupported oxygen residue name: {oxygen_resname}")


def choose_fad_itp_filename(md_params_dir: str, fad_resname: str) -> Optional[str]:
	# Choose the correct .itp filename for FAD residue.
	# Plain FAD is provided by the CHARMM force field, so no external .itp is needed.
	if fad_resname == "FAD":
		return None
	fad_itp = f"{fad_resname}.itp"
	fad_path = os.path.join(md_params_dir, fad_itp)
	if not os.path.isfile(fad_path):
		raise FileNotFoundError(f"Required FAD itp not found: {fad_itp}")
	return fad_itp


def choose_fad_posre_itp_filename(md_params_dir: str, fad_resname: str) -> Optional[str]:
	# Choose the correct position restraint .itp filename for FAD residue
	if fad_resname == "FAD":
		return None
	posre_name = f"porse_{fad_resname}.itp"
	if os.path.isfile(os.path.join(md_params_dir, posre_name)):
		return posre_name
	return None


def copy_selected_parameter_files(
	md_params_dir: str,
	case_dir: str,
	oxygen_itp_name: Optional[str],
	fad_itp_name: Optional[str],
	fad_posre_itp_name: Optional[str],
):
	required = [
		"Protein_chain_A.itp",
		"porse.itp",
	]
	if fad_itp_name:
		required.append(fad_itp_name)
	if oxygen_itp_name:
		required.append(oxygen_itp_name)
	if fad_posre_itp_name:
		required.append(fad_posre_itp_name)

	for name in required:
		src_path = os.path.join(md_params_dir, name)
		if not os.path.isfile(src_path):
			raise FileNotFoundError(f"Required parameter file not found: {src_path}")
		shutil.copy2(src_path, os.path.join(case_dir, name))


def build_topol_text(
	template_lines: List[str],
	oxygen_resname: Optional[str],
	oxygen_itp_name: Optional[str],
	fad_resname: str,
	fad_itp_name: Optional[str],
	fad_posre_itp_name: Optional[str],
	fad_molecule_count: int,
	oxygen_molecule_count: int,
) -> str:
	oxygen_itp_candidates = {"O2.itp", "O2Q.itp", "QR-O2.itp", "O2M.itp"}
	fad_itp_candidates = {"FAD.itp", "FHM.itp", "FDH.itp", "FAM.itp"}
	fad_posre_candidates = {"porse_FAD.itp", "porse_FHM.itp", "porse_FDH.itp", "porse_FAM.itp"}

	out_lines: List[str] = []
	inserted_o2_include = False
	inserted_fad_include = False
	inserted_fad_posre_include = False
	in_molecules_block = False
	inserted_o2_molecule = oxygen_resname is None
	inserted_fad_molecule = False

	for line in template_lines:
		include_match = re.search(r'#include\s+"([^"]+)"', line)
		include_target = include_match.group(1) if include_match else None

		if line.strip().startswith("; Include F") and "topology" in line:
			out_lines.append(f"; Include {fad_resname} topology\n")
			continue

		if line.strip().startswith("; Include F") and "restraints" in line:
			out_lines.append(f"; Include {fad_resname} restraints\n")
			continue

		if in_molecules_block:
			if line.strip().startswith("[") and line.strip().lower() != "[ molecules ]":
				if not inserted_fad_molecule:
					out_lines.append(f"{fad_resname:<16}{fad_molecule_count}\n")
					inserted_fad_molecule = True
				if oxygen_resname and (not inserted_o2_molecule):
					out_lines.append(f"{oxygen_resname:<16}{oxygen_molecule_count}\n")
					inserted_o2_molecule = True
				in_molecules_block = False
				out_lines.append(line)
				continue

			tokens = line.split()
			if len(tokens) >= 2 and tokens[0] in OXYGEN_RESNAMES and tokens[1].isdigit():
				if oxygen_resname and (not inserted_o2_molecule):
					out_lines.append(f"{oxygen_resname:<16}{oxygen_molecule_count}\n")
					inserted_o2_molecule = True
				continue
			if len(tokens) >= 2 and tokens[0] in FAD_RESNAMES and tokens[1].isdigit():
				out_lines.append(f"{fad_resname:<16}{fad_molecule_count}\n")
				inserted_fad_molecule = True
				continue
			out_lines.append(line)
			continue

		if include_target in oxygen_itp_candidates:
			if oxygen_itp_name and (not inserted_o2_include):
				out_lines.append(f'#include "{oxygen_itp_name}"\n')
				inserted_o2_include = True
			continue

		if include_target in fad_itp_candidates:
			if fad_itp_name and (not inserted_fad_include):
				out_lines.append(f'#include "{fad_itp_name}"\n')
				inserted_fad_include = True
			continue

		if include_target in fad_posre_candidates:
			if fad_posre_itp_name and (not inserted_fad_posre_include):
				out_lines.append(f'#include "{fad_posre_itp_name}"\n')
				inserted_fad_posre_include = True
			continue

		# Insert selected oxygen include immediately after forcefield include.
		out_lines.append(line)
		if oxygen_itp_name and (not inserted_o2_include) and 'forcefield.itp' in line:
			out_lines.append(f'#include "{oxygen_itp_name}"\n')
			inserted_o2_include = True

		if line.strip().lower() == "[ molecules ]":
			in_molecules_block = True

	if fad_itp_name and (not inserted_fad_include):
		out_lines.append(f'#include "{fad_itp_name}"\n')
		inserted_fad_include = True

	if fad_posre_itp_name and (not inserted_fad_posre_include):
		out_lines.append("#ifdef POSRES\n")
		out_lines.append(f'#include "{fad_posre_itp_name}"\n')
		out_lines.append("#endif\n")
		inserted_fad_posre_include = True

	if in_molecules_block:
		if not inserted_fad_molecule:
			out_lines.append(f"{fad_resname:<16}{fad_molecule_count}\n")
			inserted_fad_molecule = True
		if oxygen_resname and (not inserted_o2_molecule):
			out_lines.append(f"{oxygen_resname:<16}{oxygen_molecule_count}\n")
			inserted_o2_molecule = True

	if not inserted_fad_molecule:
		out_lines.append(f"{fad_resname:<16}{fad_molecule_count}\n")
		inserted_fad_molecule = True

	if oxygen_resname and (not inserted_o2_molecule):
		out_lines.append(f"{oxygen_resname:<16}{oxygen_molecule_count}\n")
		inserted_o2_molecule = True

	return "".join(out_lines)


def make_case_folder_name(gro_name: str, source_tag: str) -> str:
	base = os.path.splitext(gro_name)[0]
	return f"{base}__{source_tag}"


def prepare_case(
	gro_src_path: str,
	case_dir: str,
	md_params_dir: str,
	topol_template_path: str,
	fad_resname: str,
	fad_itp_name: Optional[str],
	fad_posre_itp_name: Optional[str],
	oxygen_resname: Optional[str],
	oxygen_itp_name: Optional[str],
	fad_molecule_count: int,
	oxygen_molecule_count: int,
):
	if os.path.isdir(case_dir):
		shutil.rmtree(case_dir)
	os.makedirs(case_dir, exist_ok=True)

	# 1) copy only files required by this case (reduce folder bloat)
	copy_selected_parameter_files(
		md_params_dir=md_params_dir,
		case_dir=case_dir,
		oxygen_itp_name=oxygen_itp_name,
		fad_itp_name=fad_itp_name,
		fad_posre_itp_name=fad_posre_itp_name,
	)

	# 2) copy case GRO as system.gro
	shutil.copy2(gro_src_path, os.path.join(case_dir, "system.gro"))

	# 3) generate per-case topol.top with selected oxygen include and molecule entry
	with open(topol_template_path, "r", encoding="utf-8") as f:
		template_lines = f.readlines()
	new_topol = build_topol_text(
		template_lines=template_lines,
		oxygen_resname=oxygen_resname,
		oxygen_itp_name=oxygen_itp_name,
		fad_resname=fad_resname,
		fad_itp_name=fad_itp_name,
		fad_posre_itp_name=fad_posre_itp_name,
		fad_molecule_count=fad_molecule_count,
		oxygen_molecule_count=oxygen_molecule_count,
	)
	with open(os.path.join(case_dir, "topol.top"), "w", encoding="utf-8", newline="\n") as f:
		f.write(new_topol)



def main():
	args = parse_args()

	script_dir = os.path.dirname(os.path.abspath(__file__))
	os.chdir(script_dir)
	print(f"Working directory: {script_dir}")

	base_output_dir = os.path.normpath(os.path.join(script_dir, args.output_dir))
	processed_dir = os.path.join(base_output_dir, args.input_processed_dir)
	input_original_dir = os.path.join(processed_dir, args.input_original_dir)
	input_o2m_dir = os.path.join(processed_dir, args.input_o2m_dir)
	input_no_o2_dir = os.path.join(processed_dir, args.input_no_o2_dir)
	md_params_dir = os.path.normpath(os.path.join(script_dir, args.md_params_dir))
	step3_out_dir = os.path.join(base_output_dir, args.step3_output_dir)

	if not os.path.isdir(md_params_dir):
		raise FileNotFoundError(f"MDParameters directory not found: {md_params_dir}")

	topol_template_path = os.path.join(md_params_dir, "topol.top")
	if not os.path.isfile(topol_template_path):
		raise FileNotFoundError(f"topol.top not found in MDParameters: {topol_template_path}")

	original_gros = list_gro_files(input_original_dir)
	o2m_gros = list_gro_files(input_o2m_dir)
	no_o2_gros = list_gro_files(input_no_o2_dir)
	if not original_gros and not o2m_gros and not no_o2_gros:
		raise FileNotFoundError("No GRO files found in O2_Original, O2M_NoVSite, or System_No_O2.")

	# Rebuild output root to avoid stale mixed layout from previous runs.
	if os.path.isdir(step3_out_dir):
		shutil.rmtree(step3_out_dir)
	os.makedirs(step3_out_dir, exist_ok=True)

	created = 0
	by_oxygen = {"O2": 0, "O2Q": 0, "O2M": 0, NO_OXYGEN_GROUP: 0}
	for source_tag, folder, gro_list in [
		("O2Original", input_original_dir, original_gros),
		("O2MNoVSite", input_o2m_dir, o2m_gros),
		("NoOxygen", input_no_o2_dir, no_o2_gros),
	]:
		for gro_name in gro_list:
			gro_src_path = os.path.join(folder, gro_name)
			fad_resname = detect_fad_resname(gro_src_path)
			fad_itp_name = choose_fad_itp_filename(md_params_dir, fad_resname)
			fad_posre_itp_name = choose_fad_posre_itp_filename(md_params_dir, fad_resname)
			fad_molecule_count = count_residue_molecules(gro_src_path, fad_resname)
			if fad_molecule_count < 1:
				raise ValueError(f"Cannot find FAD molecule count in GRO: {gro_src_path}")
			if source_tag == "NoOxygen":
				oxygen_resname = None
				oxygen_itp_name = None
				oxygen_molecule_count = 0
				group_name = NO_OXYGEN_GROUP
			else:
				oxygen_resname = detect_oxygen_resname(gro_src_path)
				oxygen_itp_name = choose_o2_itp_filename(md_params_dir, oxygen_resname)
				oxygen_molecule_count = count_residue_molecules(gro_src_path, oxygen_resname)
				if oxygen_molecule_count < 1:
					raise ValueError(f"Cannot find oxygen molecule count in GRO: {gro_src_path}")
				group_name = oxygen_resname
			oxygen_group_dir = os.path.join(step3_out_dir, group_name)
			os.makedirs(oxygen_group_dir, exist_ok=True)
			case_dir = os.path.join(oxygen_group_dir, make_case_folder_name(gro_name, source_tag))
			prepare_case(
				gro_src_path=gro_src_path,
				case_dir=case_dir,
				md_params_dir=md_params_dir,
				topol_template_path=topol_template_path,
				fad_resname=fad_resname,
				fad_itp_name=fad_itp_name,
				fad_posre_itp_name=fad_posre_itp_name,
				oxygen_resname=oxygen_resname,
				oxygen_itp_name=oxygen_itp_name,
				fad_molecule_count=fad_molecule_count,
				oxygen_molecule_count=oxygen_molecule_count,
			)
			created += 1
			by_oxygen[group_name] = by_oxygen.get(group_name, 0) + 1

	print(f"Prepared {created} MD-ready case folders in: {step3_out_dir}")
	for oxygen in ["O2", "O2Q", "O2M", NO_OXYGEN_GROUP]:
		if by_oxygen.get(oxygen, 0) > 0:
			print(f"  {oxygen}: {by_oxygen[oxygen]} cases")


if __name__ == "__main__":
	main()
