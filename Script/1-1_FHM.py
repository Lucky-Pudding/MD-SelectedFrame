#!/usr/bin/env python3
import os
import argparse
import re
from collections import defaultdict


DEFAULT_OUTPUT_DIR = "../Binding_Analysis_Results"
DEFAULT_PROCESSED_DIR = "1_Frame_O2_Processed"
DEFAULT_INPUT_O2_NO_VSITE_DIR = "O2_NoVSite"
DEFAULT_OUTPUT_O2M_DIR = "O2M_NoVSite"

FAD_BLOCKLIST = {"FDH", "FAM", "FAD"}
FHM_RENAME_FROM = "FHM"
FHM_RENAME_TO = "FDH"
O2_INPUT_RESNAMES = {"O2", "O2Q"}
O2_RENAME_TO = "O2M"

GRO_COORD_TAIL_RE = re.compile(
	r"(-?\d+\.\d{3}\s+-?\d+\.\d{3}\s+-?\d+\.\d{3}(?:\s+-?\d+\.\d{4}\s+-?\d+\.\d{4}\s+-?\d+\.\d{4})?)\s*$"
)


def parse_res_token(token):
	m = re.match(r"^(\d+)(\S+)$", token)
	if not m:
		raise ValueError(f"Cannot parse residue token: {token}")
	return int(m.group(1)), m.group(2)


def split_atom_token(token, expected_atomnr):
	best = None
	best_score = float("inf")
	n = len(token)
	for k in range(1, min(9, n)):
		atomname = token[: n - k]
		atomnr_text = token[n - k :]
		if not atomname or len(atomname) > 5:
			continue
		if not atomnr_text.isdigit():
			continue
		atomnr = int(atomnr_text)
		score = abs(atomnr - expected_atomnr)
		if score < best_score:
			best_score = score
			best = (atomname, atomnr)
	if best is None:
		raise ValueError(f"Cannot split atom token: {token}")
	return best


def parse_atom_record(line, expected_atomnr):
	m = GRO_COORD_TAIL_RE.search(line)
	if not m:
		raise ValueError(f"Cannot parse coordinate tail: {line}")

	head = line[: m.start()].strip()
	coord_tokens = m.group(1).split()
	if len(coord_tokens) not in (3, 6):
		raise ValueError(f"Unexpected coordinate token count in line: {line}")

	vals = [float(v) for v in coord_tokens]
	head_tokens = head.split()
	if len(head_tokens) < 2:
		raise ValueError(f"Cannot parse atom head tokens: {line}")

	resid, resname = parse_res_token(head_tokens[0])

	if len(head_tokens) >= 3 and head_tokens[2].isdigit():
		atomname = head_tokens[1]
		atomnr = int(head_tokens[2])
	else:
		atomname, atomnr = split_atom_token(head_tokens[1], expected_atomnr)

	return {
		"resid": resid,
		"resname": resname,
		"atomname": atomname,
		"atomnr": atomnr,
		"coords": vals,
	}


def format_atom_record(rec):
	resid = rec["resid"] % 100000
	resname = rec["resname"][:5]
	atomname = rec["atomname"][:5]
	atomnr = rec["atomnr"] % 100000
	vals = rec["coords"]
	if len(vals) == 3:
		x, y, z = vals
		return f"{resid:5d}{resname:<5}{atomname:>5}{atomnr:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
	x, y, z, vx, vy, vz = vals
	return f"{resid:5d}{resname:<5}{atomname:>5}{atomnr:5d}{x:8.3f}{y:8.3f}{z:8.3f}{vx:8.4f}{vy:8.4f}{vz:8.4f}"


def parse_args():
	parser = argparse.ArgumentParser(
		description="Convert O2_NoVSite GRO files to O2M_NoVSite only for FHM cases (FHM->FDH, O2->O2M)."
	)
	parser.add_argument(
		"--output-dir",
		default=DEFAULT_OUTPUT_DIR,
		help=f"Base output directory (default: {DEFAULT_OUTPUT_DIR})",
	)
	parser.add_argument(
		"--input-processed-dir",
		default=DEFAULT_PROCESSED_DIR,
		help=f"Processed folder name (default: {DEFAULT_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--input-o2-no-vsite-dir",
		default=DEFAULT_INPUT_O2_NO_VSITE_DIR,
		help=f"Input folder with O2 no-vsite GRO files (default: {DEFAULT_INPUT_O2_NO_VSITE_DIR})",
	)
	parser.add_argument(
		"--output-o2m-dir",
		default=DEFAULT_OUTPUT_O2M_DIR,
		help=f"Output folder for generated O2M GRO files (default: {DEFAULT_OUTPUT_O2M_DIR})",
	)
	parser.add_argument(
		"--overwrite",
		action="store_true",
		help="Overwrite existing output files.",
	)
	return parser.parse_args()


def list_gro_files(path):
	if not os.path.isdir(path):
		return []
	return sorted([f for f in os.listdir(path) if f.lower().endswith(".gro")])


def parse_atom_count(lines, gro_path):
	if len(lines) < 3:
		raise ValueError(f"Invalid GRO (too short): {gro_path}")
	try:
		return int(lines[1].strip())
	except ValueError as exc:
		raise ValueError(f"Invalid atom count line in GRO: {gro_path}") from exc


def detect_resnames(atom_lines):
	resnames = set()
	for i, line in enumerate(atom_lines, start=1):
		try:
			rec = parse_atom_record(line, i)
		except ValueError:
			continue
		resnames.add(rec["resname"])
	return resnames


def convert_fhm_o2_to_fdh_o2m(input_path, output_path):
	with open(input_path, "r", encoding="utf-8", errors="replace") as f:
		lines = [ln.rstrip("\r\n") for ln in f]

	n_atoms = parse_atom_count(lines, input_path)
	atom_lines = lines[2:2 + n_atoms]
	if len(atom_lines) != n_atoms:
		raise ValueError(f"Atom line count mismatch in GRO: {input_path}")

	resnames = detect_resnames(atom_lines)
	if FHM_RENAME_FROM not in resnames:
		return False, "skip_non_fhm"
	if len(resnames.intersection(FAD_BLOCKLIST)) > 0:
		return False, "skip_blocked_fad"
	if len(resnames.intersection(O2_INPUT_RESNAMES)) == 0:
		return False, "skip_non_o2"

	o2_residue_counter = defaultdict(int)
	converted = [lines[0], str(len(atom_lines))]
	resid_map = {}
	next_resid = 1

	for i, line in enumerate(atom_lines, start=1):
		rec = parse_atom_record(line, i)
		# Force sequential atom numbering to keep GRO indices consistent.
		rec["atomnr"] = i
		if rec["resid"] not in resid_map:
			resid_map[rec["resid"]] = next_resid
			next_resid += 1
		rec["resid"] = resid_map[rec["resid"]]

		if rec["resname"] == FHM_RENAME_FROM:
			rec["resname"] = FHM_RENAME_TO
		elif rec["resname"] in O2_INPUT_RESNAMES:
			rec["resname"] = O2_RENAME_TO
			resid_key = rec["resid"]
			o2_residue_counter[resid_key] += 1
			rec["atomname"] = f"O{o2_residue_counter[resid_key]}"

		converted.append(format_atom_record(rec))

	if len(lines) > 2 + n_atoms:
		# Keep only GRO box line to avoid trailing extra lines breaking atom-count consistency.
		converted.append(lines[2 + n_atoms])

	with open(output_path, "w", encoding="utf-8", newline="\n") as f:
		f.write("\n".join(converted) + "\n")

	return True, "converted"


def output_name_from_input(gro_name):
	if gro_name.endswith("_o2_no_vsite.gro"):
		return gro_name.replace("_o2_no_vsite.gro", "_o2m_no_vsite.gro")
	base, _ = os.path.splitext(gro_name)
	return f"{base}_o2m_no_vsite.gro"


def main():
	args = parse_args()

	script_dir = os.path.dirname(os.path.abspath(__file__))
	base_output_dir = os.path.normpath(os.path.join(script_dir, args.output_dir))
	processed_dir = os.path.join(base_output_dir, args.input_processed_dir)
	input_dir = os.path.join(processed_dir, args.input_o2_no_vsite_dir)
	output_dir = os.path.join(processed_dir, args.output_o2m_dir)

	gro_files = list_gro_files(input_dir)
	if not gro_files:
		print(f"No GRO files found in: {input_dir}")
		return

	os.makedirs(output_dir, exist_ok=True)

	converted_count = 0
	skipped_non_fhm = 0
	skipped_blocked = 0
	skipped_non_o2 = 0
	skipped_exists = 0
	errors = 0

	for gro_name in gro_files:
		in_path = os.path.join(input_dir, gro_name)
		out_path = os.path.join(output_dir, output_name_from_input(gro_name))

		if os.path.exists(out_path) and (not args.overwrite):
			skipped_exists += 1
			continue

		try:
			ok, reason = convert_fhm_o2_to_fdh_o2m(in_path, out_path)
		except Exception as exc:
			errors += 1
			print(f"[ERROR] {gro_name}: {exc}")
			continue

		if ok:
			converted_count += 1
		elif reason == "skip_non_fhm":
			skipped_non_fhm += 1
		elif reason == "skip_blocked_fad":
			skipped_blocked += 1
		elif reason == "skip_non_o2":
			skipped_non_o2 += 1

	print("=" * 70)
	print("Step 1-1 FHM conversion summary")
	print("=" * 70)
	print(f"Input dir: {input_dir}")
	print(f"Output dir: {output_dir}")
	print(f"Converted files: {converted_count}")
	print(f"Skipped (not FHM): {skipped_non_fhm}")
	print(f"Skipped (contains FDH/FAM/FAD): {skipped_blocked}")
	print(f"Skipped (no O2/O2Q): {skipped_non_o2}")
	print(f"Skipped (exists): {skipped_exists}")
	print(f"Errors: {errors}")


if __name__ == "__main__":
	main()
