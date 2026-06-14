#!/usr/bin/env python3
import os
import argparse
import re
import numpy as np
import MDAnalysis as mda
from tqdm import tqdm


# =========================
# User-editable defaults
# =========================
DEFAULT_DISTANCE_CUTOFF = 5.0
DEFAULT_MIN_DURATION_NS = 5.0
DEFAULT_MERGE_GAP_NS = 0.5
DEFAULT_FRAME_INTERVAL_PS = 2500.0

DEFAULT_OUTPUT_DIR = "../Binding_Analysis_Results"
DEFAULT_ALL_EVENTS_CSV = "1_binding_events_all.csv"
DEFAULT_LONG_EVENTS_CSV = "1_binding_events_over_5ns.csv"
DEFAULT_FULL_FRAME_DIR = "1_Frame_Full"
DEFAULT_O2_PROCESSED_DIR = "1_Frame_O2_Processed"
DEFAULT_SYSTEM_SINGLE_O2_DIR = "System_Single_O2"
DEFAULT_SYSTEM_NO_O2_DIR = "System_No_O2"
DEFAULT_O2_ORIGINAL_DIR = "O2_Original"
DEFAULT_O2_NO_VSITE_DIR = "O2_NoVSite"
DEFAULT_O2M_NO_VSITE_DIR = "O2M_NoVSite"
DEFAULT_WRITE_NO_VSITE_IF_SAME = False
DEFAULT_WRITE_SYSTEM_SINGLE_O2 = False
DEFAULT_STRIP_RESNAMES = ["SOL", "SOD", "CLA"]

FAD_CANDIDATE_RESNAMES = ["FAD", "FHM", "FDH", "FAM"]
O2_CANDIDATE_RESNAMES = ["O2", "O2Q"]
PREFERRED_TOPOLOGY = "../em.gro"
REAL_OXYGEN_ATOM_PREFIX = "O"

GRO_COORD_TAIL_RE = re.compile(
	r"(-?\d+\.\d{3}\s+-?\d+\.\d{3}\s+-?\d+\.\d{3}(?:\s+-?\d+\.\d{4}\s+-?\d+\.\d{4}\s+-?\d+\.\d{4})?)\s*$"
)


def parse_args():
	# Parse command-line arguments for O2-FAD binding event extraction
	parser = argparse.ArgumentParser(
		description="Find O2-FAD binding events longer than a threshold and output frame range plus O2 resid."
	)
	parser.add_argument("--top", default=None, help="Topology file (.gro). If omitted, auto-detect.")
	parser.add_argument("--traj", default=None, help="Trajectory file (.xtc). If omitted, auto-detect.")
	parser.add_argument("--fad-resname", default=None, help="FAD-like residue name. If omitted, auto-detect from FAD/FHM/FDH/FAM.")
	parser.add_argument("--o2-resnames", nargs="+", default=None, help="Oxygen residue names. If omitted, auto-detect from O2/O2Q.")
	parser.add_argument(
		"--distance-cutoff",
		type=float,
		default=DEFAULT_DISTANCE_CUTOFF,
		help=f"Binding distance cutoff in Angstrom (default: {DEFAULT_DISTANCE_CUTOFF})",
	)
	parser.add_argument(
		"--min-duration",
		type=float,
		default=DEFAULT_MIN_DURATION_NS,
		help=f"Minimum binding duration to report in ns (default: {DEFAULT_MIN_DURATION_NS})",
	)
	parser.add_argument(
		"--output",
		default=DEFAULT_LONG_EVENTS_CSV,
		help=f"Output CSV filename for long events (default: {DEFAULT_LONG_EVENTS_CSV})",
	)
	parser.add_argument(
		"--all-events-output",
		default=DEFAULT_ALL_EVENTS_CSV,
		help=f"Output CSV filename for all events (default: {DEFAULT_ALL_EVENTS_CSV})",
	)
	parser.add_argument(
		"--output-dir",
		default=DEFAULT_OUTPUT_DIR,
		help=f"Output folder for CSV (default: {DEFAULT_OUTPUT_DIR})",
	)
	parser.add_argument(
		"--merge-gap-ns",
		type=float,
		default=DEFAULT_MERGE_GAP_NS,
		help=f"Merge neighboring events of same O2 if unbound gap <= this value in ns (default: {DEFAULT_MERGE_GAP_NS})",
	)
	parser.add_argument(
		"--frame-interval-ps",
		type=float,
		default=DEFAULT_FRAME_INTERVAL_PS,
		help=f"Frame export interval in ps for long events (default: {DEFAULT_FRAME_INTERVAL_PS})",
	)
	parser.add_argument(
		"--target-frames",
		default="",
		help="Optional frame whitelist to export (1-based, e.g. '241' or '241,300-320' as in VMD). When set, only these frames are considered for export.",
	)
	parser.add_argument(
		"--full-frame-dir",
		default=DEFAULT_FULL_FRAME_DIR,
		help=f"Folder name for full-frame GRO export (default: {DEFAULT_FULL_FRAME_DIR})",
	)
	parser.add_argument(
		"--o2-processed-dir",
		default=DEFAULT_O2_PROCESSED_DIR,
		help=f"Folder name for O2-processed GRO export (default: {DEFAULT_O2_PROCESSED_DIR})",
	)
	parser.add_argument(
		"--system-single-o2-dir",
		default=DEFAULT_SYSTEM_SINGLE_O2_DIR,
		help=f"Subfolder for system GRO with only target O2 kept (default: {DEFAULT_SYSTEM_SINGLE_O2_DIR})",
	)
	parser.add_argument(
		"--system-no-o2-dir",
		default=DEFAULT_SYSTEM_NO_O2_DIR,
		help=f"Subfolder for system GRO with all O2 removed (default: {DEFAULT_SYSTEM_NO_O2_DIR})",
	)
	parser.add_argument(
		"--o2-original-dir",
		default=DEFAULT_O2_ORIGINAL_DIR,
		help=f"Subfolder for original oxygen GRO (default: {DEFAULT_O2_ORIGINAL_DIR})",
	)
	parser.add_argument(
		"--o2-no-vsite-dir",
		default=DEFAULT_O2_NO_VSITE_DIR,
		help=f"Subfolder for oxygen GRO without virtual site (default: {DEFAULT_O2_NO_VSITE_DIR})",
	)
	parser.add_argument(
		"--o2m-no-vsite-dir",
		default=DEFAULT_O2M_NO_VSITE_DIR,
		help=f"Subfolder for O2M oxygen GRO without virtual site (default: {DEFAULT_O2M_NO_VSITE_DIR})",
	)
	parser.add_argument(
		"--write-no-vsite-if-same",
		action="store_true",
		help="Write *_o2_no_vsite.gro even when original oxygen has no virtual-site atom.",
	)
	parser.add_argument(
		"--write-system-single-o2",
		action="store_true",
		help="Write System_Single_O2 outputs. Default off to avoid duplication with O2_Original.",
	)
	parser.add_argument(
		"--no-o2",
		"--write-system-no-o2",
		dest="write_system_no_o2",
		action="store_true",
		help="Write System_No_O2 outputs with every oxygen residue removed.",
	)
	parser.add_argument(
		"--skip-gro-export",
		action="store_true",
		help="Skip GRO export for long events (step 2/3).",
	)
	parser.add_argument(
		"--strip-resnames",
		nargs="+",
		default=DEFAULT_STRIP_RESNAMES,
		help=f"Residue names removed before oxygen processing/export (default: {' '.join(DEFAULT_STRIP_RESNAMES)})",
	)
	return parser.parse_args()


def parse_target_frames(text):
	# Parse target frame spec like "241,300-320" into a set of 0-based frame indices.
	# NOTE: user supplies frames 1-based (as in VMD); convert to 0-based internally.
	if not text:
		return set()
	frames = set()
	for raw_part in text.split(","):
		part = raw_part.strip()
		if not part:
			continue
		if "-" in part:
			items = part.split("-", 1)
			if len(items) != 2:
				raise ValueError(f"Invalid frame range token: {part}")
			start_s, end_s = items[0].strip(), items[1].strip()
			if not start_s.isdigit() or not end_s.isdigit():
				raise ValueError(f"Invalid frame range token: {part}")
			start = int(start_s)
			end = int(end_s)
			if end < start:
				raise ValueError(f"Invalid frame range (end<start): {part}")
			for v in range(start, end + 1):
				frames.add(v - 1)
		else:
			if not part.isdigit():
				raise ValueError(f"Invalid frame token: {part}")
			frames.add(int(part) - 1)

	# Remove negative indices (in case user specified 0 or similar) and return set
	return set(f for f in frames if f >= 0)


def merge_events_by_gap(events, merge_gap_ns):
	# Merge events for the same O2 if gap is less than merge_gap_ns
	if not events:
		return []

	sorted_events = sorted(events, key=lambda x: (x["resid"], x["start_frame"]))
	merged = [sorted_events[0].copy()]

	for ev in sorted_events[1:]:
		last = merged[-1]
		same_resid = ev["resid"] == last["resid"]
		gap_ns = ev["start_time_ns"] - last["end_time_ns"]
		if same_resid and gap_ns <= merge_gap_ns:
			last["end_frame"] = max(last["end_frame"], ev["end_frame"])
			last["end_time_ns"] = max(last["end_time_ns"], ev["end_time_ns"])
			last["duration_ns"] = max(0.0, last["end_time_ns"] - last["start_time_ns"])
		else:
			merged.append(ev.copy())

	return merged


def select_events_for_frames(events, target_frames):
	# Select events whose frame ranges include any target frame.
	if not target_frames:
		return []
	selected = []
	for ev in events:
		start = ev["start_frame"]
		end = ev["end_frame"]
		for frame in target_frames:
			if start <= frame <= end:
				selected.append(ev)
				break
	return selected




def write_events_csv(path, events):
	# Write event data to CSV file
	with open(path, "w", encoding="utf-8", newline="\n") as f:
		f.write("event_id,resid,start_frame,end_frame,start_time_ns,end_time_ns,duration_ns\n")
		for idx, ev in enumerate(events, start=1):
			# CSV uses 1-based frame numbers for user friendliness (VMD style)
			start1 = ev['start_frame'] + 1
			end1 = ev['end_frame'] + 1
			f.write(
				f"{idx},{ev['resid']},{start1},{end1},{ev['start_time_ns']:.6f},{ev['end_time_ns']:.6f},{ev['duration_ns']:.6f}\n"
			)


def atomgroup_from_indices(universe, indices):
	# Get atom group from indices in MDAnalysis universe
	if len(indices) == 0:
		return universe.atoms[[]]
	idx = np.array(sorted(set(int(i) for i in indices)), dtype=int)
	return universe.atoms[idx]


def get_real_o_atoms(o2_atoms):
	# Filter and keep only real O* atoms (exclude virtual-site atoms)
	mask = np.array([name.upper().startswith(REAL_OXYGEN_ATOM_PREFIX) for name in o2_atoms.names], dtype=bool)
	if np.any(mask):
		return o2_atoms[mask]
	return o2_atoms


def write_gro_with_o2m_override(path, system_atoms, target_o_indices):
	# Write a full-system GRO and override only target oxygen atoms to O2M/O1/O2 labels.
	if system_atoms.n_atoms == 0:
		return

	target_set = set(int(i) for i in target_o_indices)
	target_sorted = [int(i) for i in system_atoms.indices if int(i) in target_set]
	name_map = {}
	if len(target_sorted) >= 1:
		name_map[target_sorted[0]] = "O1"
	if len(target_sorted) >= 2:
		name_map[target_sorted[1]] = "O2"
	for k, idx in enumerate(target_sorted[2:], start=3):
		name_map[idx] = f"O{k}"

	# MDAnalysis stores coordinates in Angstrom; GRO requires nm.
	box = system_atoms.universe.dimensions[:3] / 10.0
	with open(path, "w", encoding="utf-8", newline="\n") as f:
		f.write("System with target oxygen renamed to O2M\n")
		f.write(f"{system_atoms.n_atoms:5d}\n")
		for serial, atom in enumerate(system_atoms, start=1):
			resid = int(atom.resid) % 100000
			resname = atom.resname
			name = atom.name
			if int(atom.index) in target_set:
				resname = "O2M"
				name = name_map.get(int(atom.index), name)
			x, y, z = atom.position / 10.0
			serial_5d = ((serial - 1) % 100000) + 1
			f.write(f"{resid:5d}{resname:<5}{name:<5}{serial_5d:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n")
		f.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def normalize_gro_fixed_width(path):
	# Enforce GRO fixed-width fields and renumber residues/atoms sequentially.
	with open(path, "r", encoding="utf-8", errors="replace") as f:
		lines = [ln.rstrip("\r\n") for ln in f]

	if len(lines) < 3:
		return

	try:
		n_atoms = int(lines[1].strip())
	except ValueError:
		return

	if len(lines) < 3 + n_atoms:
		return

	normalized = [lines[0], str(n_atoms)]
	resid_map = {}
	next_resid = 1

	for i in range(n_atoms):
		line = lines[2 + i]
		if len(line) < 20:
			return

		resnr_s = line[0:5].strip()
		resname = line[5:10].strip()[:5]
		atomname = line[10:15].strip()[:5]
		tail = line[15:]

		try:
			resnr = int(resnr_s) if resnr_s else 0
		except ValueError:
			return

		m = GRO_COORD_TAIL_RE.search(tail)
		if not m:
			return

		atomnr_s = tail[: m.start()].strip().replace(" ", "")
		if not atomnr_s.isdigit():
			return
		atomnr = int(atomnr_s)

		parts = m.group(1).split()
		if len(parts) not in (3, 6):
			return

		vals = [float(v) for v in parts]
		# Keep residue ordering contiguous after solvent/ion stripping.
		if resnr not in resid_map:
			resid_map[resnr] = next_resid
			next_resid += 1
		res5 = resid_map[resnr] % 100000
		# Force atom index to be contiguous and consistent with line order.
		atom5 = (i + 1) % 100000
		if atom5 == 0:
			atom5 = 100000

		if len(vals) == 3:
			x, y, z = vals
			normalized.append(f"{res5:5d}{resname:<5}{atomname:<5}{atom5:5d}{x:8.3f}{y:8.3f}{z:8.3f}")
		else:
			x, y, z, vx, vy, vz = vals
			normalized.append(
				f"{res5:5d}{resname:<5}{atomname:<5}{atom5:5d}{x:8.3f}{y:8.3f}{z:8.3f}{vx:8.4f}{vy:8.4f}{vz:8.4f}"
			)

	if len(lines) >= 3 + n_atoms:
		normalized.append(lines[2 + n_atoms])
	if len(lines) > 3 + n_atoms:
		normalized.extend(lines[3 + n_atoms :])

	with open(path, "w", encoding="utf-8", newline="\n") as f:
		f.write("\n".join(normalized) + "\n")


def export_gro_for_long_events(
	universe,
	long_events,
	o2_selection,
	output_dir,
	full_frame_dir,
	o2_processed_dir,
	frame_interval_ps,
	system_single_o2_dir,
	system_no_o2_dir,
	o2_original_dir,
	o2_no_vsite_dir,
	o2m_no_vsite_dir,
	write_no_vsite_if_same,
	write_system_single_o2,
	write_system_no_o2,
	strip_resnames,
	target_frames,
):
	full_dir = os.path.join(output_dir, full_frame_dir)
	processed_dir = os.path.join(output_dir, o2_processed_dir)
	system_dir = os.path.join(processed_dir, system_single_o2_dir)
	system_no_o2_output_dir = os.path.join(processed_dir, system_no_o2_dir)
	original_dir = os.path.join(processed_dir, o2_original_dir)
	no_vsite_dir = os.path.join(processed_dir, o2_no_vsite_dir)

	dt_ps = universe.trajectory.dt
	frame_step = max(1, int(round(frame_interval_ps / dt_ps)))

	os.makedirs(full_dir, exist_ok=True)
	os.makedirs(processed_dir, exist_ok=True)
	if write_system_single_o2:
		os.makedirs(system_dir, exist_ok=True)
	if write_system_no_o2:
		os.makedirs(system_no_o2_output_dir, exist_ok=True)
	os.makedirs(original_dir, exist_ok=True)
	os.makedirs(no_vsite_dir, exist_ok=True)

	# Remove solvent/ions before any oxygen-specific processing.
	if strip_resnames:
		strip_sel = " or ".join([f"resname {name}" for name in strip_resnames])
		base_atoms = universe.select_atoms(f"not ({strip_sel})")
	else:
		base_atoms = universe.atoms
	base_indices = set(int(i) for i in base_atoms.indices)

	o2_all = universe.select_atoms(o2_selection)
	all_o2_indices = set(int(i) for i in o2_all.indices if int(i) in base_indices)

	if not long_events:
		if target_frames and write_system_no_o2:
			non_o2_indices = base_indices - all_o2_indices
			for frame in sorted(target_frames):
				universe.trajectory[frame]
				full_path = os.path.join(full_dir, f"1_Frame{frame+1}.gro")
				full_frame_atoms = atomgroup_from_indices(universe, base_indices)
				with mda.Writer(full_path, n_atoms=full_frame_atoms.n_atoms) as w:
					w.write(full_frame_atoms)
				normalize_gro_fixed_width(full_path)

				base_tag = f"1_F{frame+1}"
				system_no_o2_atoms = atomgroup_from_indices(universe, non_o2_indices)
				system_no_o2_path = os.path.join(system_no_o2_output_dir, f"{base_tag}_system_no_o2.gro")
				with mda.Writer(system_no_o2_path, n_atoms=system_no_o2_atoms.n_atoms) as w:
					w.write(system_no_o2_atoms)
				normalize_gro_fixed_width(system_no_o2_path)

			print(f"\nSaved full-frame GRO files to: {full_dir}")
			print(f"Saved oxygen-free system GRO files to: {system_no_o2_output_dir}")
			print("Target frames are outside O2-binding events, so only oxygen-free exports were written.")
			return

		print("Skip GRO export: no long events.")
		return

	written_full_frames = set()
	original_written = 0

	for event_idx, ev in enumerate(long_events, start=1):
		target_resid = ev["resid"]
		start_frame = ev["start_frame"]
		end_frame = ev["end_frame"]

		if target_frames:
			frames_to_export = [f for f in sorted(target_frames) if start_frame <= f <= end_frame]
		else:
			frames_to_export = range(start_frame, end_frame + 1, frame_step)

		for frame in frames_to_export:
			universe.trajectory[frame]

			# Use 1-based frame number in filenames for user-facing outputs
			base_tag = f"1_E{event_idx:03d}_R{target_resid}_F{frame+1}"

			# Step 2: output complete frame GRO without oxygen processing.
			if frame not in written_full_frames:
				full_path = os.path.join(full_dir, f"1_Frame{frame+1}.gro")
				full_frame_atoms = atomgroup_from_indices(universe, base_indices)
				with mda.Writer(full_path, n_atoms=full_frame_atoms.n_atoms) as w:
					w.write(full_frame_atoms)
				normalize_gro_fixed_width(full_path)
				written_full_frames.add(frame)

			target_group = universe.select_atoms(f"({o2_selection}) and resid {target_resid}")
			if target_group.n_atoms == 0:
				continue

			target_indices = set(int(i) for i in target_group.indices if int(i) in base_indices)
			if not target_indices:
				continue
			non_o2_indices = base_indices - all_o2_indices
			bound_system = atomgroup_from_indices(universe, non_o2_indices | target_indices)

			# Step 3-A: optional output that duplicates O2_Original content in current logic.
			if write_system_single_o2:
				bound_system_path = os.path.join(system_dir, f"{base_tag}_system_single_o2.gro")
				with mda.Writer(bound_system_path, n_atoms=bound_system.n_atoms) as w:
					w.write(bound_system)
				normalize_gro_fixed_width(bound_system_path)

			# Step 3-A2: optional output with all oxygen residues removed.
			if write_system_no_o2:
				system_no_o2_atoms = atomgroup_from_indices(universe, non_o2_indices)
				system_no_o2_path = os.path.join(system_no_o2_output_dir, f"{base_tag}_system_no_o2.gro")
				with mda.Writer(system_no_o2_path, n_atoms=system_no_o2_atoms.n_atoms) as w:
					w.write(system_no_o2_atoms)
				normalize_gro_fixed_width(system_no_o2_path)

			# Step 3-B: always keep an original-oxygen export for downstream compatibility.
			pure_original_path = os.path.join(original_dir, f"{base_tag}_o2_original.gro")
			with mda.Writer(pure_original_path, n_atoms=bound_system.n_atoms) as w:
				w.write(bound_system)
			normalize_gro_fixed_width(pure_original_path)
			original_written += 1

			# Step 3-C: full system no-vsite oxygen.
			real_o_atoms = get_real_o_atoms(target_group)
			real_o_indices = set(int(i) for i in real_o_atoms.indices if int(i) in base_indices)
			bound_system_no_vsite = atomgroup_from_indices(universe, non_o2_indices | real_o_indices)

			# Always write no-vsite output so regular O2 also lands in O2_NoVSite.
			pure_no_vsite_path = os.path.join(no_vsite_dir, f"{base_tag}_o2_no_vsite.gro")
			with mda.Writer(pure_no_vsite_path, n_atoms=bound_system_no_vsite.n_atoms) as w:
				w.write(bound_system_no_vsite)
			normalize_gro_fixed_width(pure_no_vsite_path)

	print(f"\nSaved full-frame GRO files to: {full_dir}")
	if write_system_single_o2:
		print(f"Saved system single-O2 GRO files to: {system_dir}")
	if write_system_no_o2:
		print(f"Saved oxygen-free system GRO files to: {system_no_o2_output_dir}")
	print(f"Saved original O2 GRO files to: {original_dir}")
	print(f"Saved no-vsite O2 GRO files to: {no_vsite_dir}")
	print("Skip O2M conversion here. Use Script/1-1_FHM.py for FHM-specific O2->O2M conversion.")


def auto_detect_files(work_dir, top_arg, traj_arg):
	top_file = top_arg
	traj_file = traj_arg

	if top_file is None:
		gro_files = [f for f in os.listdir(work_dir) if f.lower().endswith(".gro")]
		if not gro_files:
			raise FileNotFoundError("No .gro topology file found in current directory.")
		# Prefer em.gro, otherwise prefer non-Frame*.gro, then alphabetical first.
		preferred_basename = os.path.basename(PREFERRED_TOPOLOGY)
		if preferred_basename in gro_files:
			top_file = preferred_basename
		else:
			non_frame = sorted([f for f in gro_files if not f.lower().startswith("frame")])
			top_file = non_frame[0] if non_frame else sorted(gro_files)[0]

	if traj_file is None:
		txt = sorted([f for f in os.listdir(work_dir) if f.lower().endswith(".xtc")])
		if not txt:
			raise FileNotFoundError("No .xtc trajectory file found in current directory.")
		traj_file = txt[0]

	return top_file, traj_file


def auto_detect_fad_resname(universe, fad_arg):
	if fad_arg:
		return fad_arg

	for name in FAD_CANDIDATE_RESNAMES:
		if len(universe.select_atoms(f"resname {name}")) > 0:
			return name

	raise ValueError(f"No FAD-like residue found. Tried: {', '.join(FAD_CANDIDATE_RESNAMES)}")


def auto_detect_o2_resnames(universe, o2_arg):
	if o2_arg:
		return o2_arg

	found = [name for name in O2_CANDIDATE_RESNAMES if len(universe.select_atoms(f"resname {name}")) > 0]
	if not found:
		raise ValueError(f"No oxygen residue found. Tried: {', '.join(O2_CANDIDATE_RESNAMES)}")
	return found


def main():
	args = parse_args()
	target_frames = parse_target_frames(args.target_frames)

	script_dir = os.path.dirname(os.path.abspath(__file__))
	parent_dir = os.path.dirname(script_dir)
	traj_dir = os.path.join(parent_dir, "Trajectory")  # Data files are in Trajectory folder
	os.chdir(traj_dir)
	print(f"Working directory: {traj_dir}")

	top_file, traj_file = auto_detect_files(traj_dir, args.top, args.traj)
	u = mda.Universe(top_file, traj_file)

	fad_resname = auto_detect_fad_resname(u, args.fad_resname)
	o2_resnames = auto_detect_o2_resnames(u, args.o2_resnames)

	o2_selection = " or ".join([f"resname {name}" for name in o2_resnames])
	o2_residues = u.select_atoms(o2_selection).residues
	fad_atoms = u.select_atoms(f"resname {fad_resname}")

	if len(o2_residues) == 0:
		raise ValueError(f"No oxygen residues found by selection: {o2_selection}")
	if len(fad_atoms) == 0:
		raise ValueError(f"No FAD atoms found for resname: {fad_resname}")

	dt_ps = u.trajectory.dt
	n_frames = len(u.trajectory)
	total_time_ns = n_frames * dt_ps / 1000.0

	print(f"Using topology: {top_file}")
	print(f"Using trajectory: {traj_file}")
	print(f"Detected oxygen resname(s): {', '.join(o2_resnames)}")
	print(f"Detected FAD resname: {fad_resname}")
	print(f"Strip resname(s) before export: {', '.join(args.strip_resnames) if args.strip_resnames else 'None'}")
	print(f"Found O2 residues: {len(o2_residues)}")
	print(f"Found {fad_resname} atoms: {len(fad_atoms)}")
	print(f"Frames: {n_frames}, dt: {dt_ps} ps, total: {total_time_ns:.3f} ns")
	if target_frames:
		print(f"Target frame whitelist size: {len(target_frames)}")

	n_o2 = len(o2_residues)
	binding_start_time = np.full(n_o2, -1.0)
	binding_start_frame = np.full(n_o2, -1, dtype=int)
	dt_ns = dt_ps / 1000.0

	raw_events = []

	for ts in tqdm(u.trajectory, desc="Scanning trajectory"):
		current_time_ns = ts.time / 1000.0

		min_distances = np.zeros(n_o2, dtype=float)
		for i, o2_res in enumerate(o2_residues):
			dist_matrix = mda.lib.distances.distance_array(o2_res.atoms.positions, fad_atoms.positions)
			min_distances[i] = np.min(dist_matrix)

		for i in range(n_o2):
			is_bound = min_distances[i] <= args.distance_cutoff
			if is_bound and binding_start_time[i] < 0:
				binding_start_time[i] = current_time_ns
				binding_start_frame[i] = ts.frame
			elif (not is_bound) and binding_start_time[i] >= 0:
				end_time_ns = max(binding_start_time[i], current_time_ns - dt_ns)
				end_frame = max(binding_start_frame[i], ts.frame - 1)
				duration = end_time_ns - binding_start_time[i]
				raw_events.append(
					{
						"resid": int(o2_residues[i].resid),
						"start_frame": int(binding_start_frame[i]),
						"end_frame": int(end_frame),
						"start_time_ns": float(binding_start_time[i]),
						"end_time_ns": float(end_time_ns),
						"duration_ns": float(max(0.0, duration)),
					}
				)
				binding_start_time[i] = -1.0
				binding_start_frame[i] = -1

	# Include events still bound at trajectory end.
	final_time_ns = u.trajectory.time / 1000.0
	final_frame = n_frames - 1
	for i in range(n_o2):
		if binding_start_time[i] >= 0:
			duration = final_time_ns - binding_start_time[i]
			raw_events.append(
				{
					"resid": int(o2_residues[i].resid),
					"start_frame": int(binding_start_frame[i]),
					"end_frame": int(final_frame),
					"start_time_ns": float(binding_start_time[i]),
					"end_time_ns": float(final_time_ns),
					"duration_ns": float(max(0.0, duration)),
				}
			)

	merged_events = merge_events_by_gap(raw_events, args.merge_gap_ns)
	all_events = sorted(merged_events, key=lambda x: x["duration_ns"], reverse=True)
	long_events = [ev for ev in all_events if ev["duration_ns"] >= args.min_duration]

	print("\nAll binding events after merge (gap <= {:.3f} ns): {}".format(args.merge_gap_ns, len(all_events)))
	print("Long events (duration >= {:.2f} ns): {}".format(args.min_duration, len(long_events)))

	print("\nLong binding events (duration >= {:.2f} ns):".format(args.min_duration))
	if not long_events:
		print("No events found.")
	else:
		print("No.\tResID\tStartFrame\tEndFrame\tDuration(ns)")
		for idx, ev in enumerate(long_events, start=1):
			start1 = ev['start_frame'] + 1
			end1 = ev['end_frame'] + 1
			print(
				f"{idx}\t{ev['resid']}\t{start1}\t{end1}\t{ev['duration_ns']:.3f}"
			)

	# Save both all-events and long-events CSV for downstream screening.
	output_dir = os.path.join(script_dir, args.output_dir)
	os.makedirs(output_dir, exist_ok=True)
	all_output_path = os.path.join(output_dir, args.all_events_output)
	long_output_path = os.path.join(output_dir, args.output)

	write_events_csv(all_output_path, all_events)
	write_events_csv(long_output_path, long_events)

	print(f"\nSaved all-events CSV to: {all_output_path}")
	print(f"Saved long-events CSV to: {long_output_path}")
	export_events = long_events
	if target_frames:
		export_events = select_events_for_frames(all_events, target_frames)
		if not export_events:
			if args.write_system_no_o2:
				print("Target frames not covered by any binding events; exporting oxygen-free frames only.")
			else:
				print("Target frames not covered by any binding events in all-events CSV; skipping GRO export.")
		else:
			print("Target-frame export enabled; using all-events ranges for O2 resid selection.")

	if not args.skip_gro_export:
		export_gro_for_long_events(
			universe=u,
			long_events=export_events,
			o2_selection=o2_selection,
			output_dir=output_dir,
			full_frame_dir=args.full_frame_dir,
			o2_processed_dir=args.o2_processed_dir,
			frame_interval_ps=args.frame_interval_ps,
			system_single_o2_dir=args.system_single_o2_dir,
			system_no_o2_dir=args.system_no_o2_dir,
			o2_original_dir=args.o2_original_dir,
			o2_no_vsite_dir=args.o2_no_vsite_dir,
			o2m_no_vsite_dir=args.o2m_no_vsite_dir,
			write_no_vsite_if_same=args.write_no_vsite_if_same or DEFAULT_WRITE_NO_VSITE_IF_SAME,
			write_system_single_o2=args.write_system_single_o2 or DEFAULT_WRITE_SYSTEM_SINGLE_O2,
			write_system_no_o2=args.write_system_no_o2,
			strip_resnames=args.strip_resnames,
			target_frames=target_frames,
		)


if __name__ == "__main__":
	main()
