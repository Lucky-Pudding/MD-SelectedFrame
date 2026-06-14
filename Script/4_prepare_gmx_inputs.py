#!/usr/bin/env python3
import argparse
import fnmatch
import os
import re
import shutil
import sys


SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_STEP3_ROOT = os.path.realpath(os.path.join(SCRIPT_DIR, "../Binding_Analysis_Results/3_MD_Ready_Inputs"))
DEFAULT_MDREF_DIR = os.path.realpath(os.path.join(SCRIPT_DIR, "../MDReference"))
DEFAULT_OUTPUT_ROOT = os.path.realpath(os.path.join(SCRIPT_DIR, "../Binding_Analysis_Results/4_GMX_Runs"))

COORD_RE = re.compile(
    r"(-?\\d+\\.\\d{3}\\s+-?\\d+\\.\\d{3}\\s+-?\\d+\\.\\d{3}(?:\\s+-?\\d+\\.\\d{4}\\s+-?\\d+\\.\\d{4}\\s+-?\\d+\\.\\d{4})?)\\s*$"
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Step 4 (prepare only): build per-case folders for EM/MD without running gmx."
    )
    parser.add_argument("--step3-root", default=DEFAULT_STEP3_ROOT, help="Step3 input root")
    parser.add_argument("--mdref-dir", default=DEFAULT_MDREF_DIR, help="MDReference directory")
    parser.add_argument("--output-root", default=DEFAULT_OUTPUT_ROOT, help="Step4 output root")
    parser.add_argument("--prod-ps", type=float, default=None, help="Override production length in ps by rewriting nsteps")
    parser.add_argument("--prod-ns", type=float, default=None, help="Override production length in ns by rewriting nsteps")
    parser.add_argument("--oxygen", choices=["O2", "O2Q", "O2M", "NO_O2"], default="", help="Only prepare one system group")
    parser.add_argument("--case-glob", default="*", help="Shell glob to select case directories")
    parser.add_argument("--overwrite", action="store_true", help="Rebuild existing per-case output folders")
    args = parser.parse_args()

    if args.prod_ps is not None and args.prod_ns is not None:
        parser.error("--prod-ps and --prod-ns are mutually exclusive")
    if args.prod_ps is not None and args.prod_ps <= 0:
        parser.error("--prod-ps must be > 0")
    if args.prod_ns is not None and args.prod_ns <= 0:
        parser.error("--prod-ns must be > 0")

    return args


def log(msg):
    print(f"[Step4-Prepare] {msg}")


def fail(msg):
    print(f"[Step4-Prepare][ERROR] {msg}", file=sys.stderr)
    raise RuntimeError(msg)


def extract_dt_from_mdp(mdp_file):
    with open(mdp_file, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            striped = line.strip()
            if not striped or striped.startswith(";"):
                continue
            if re.match(r"^dt\\s*=", striped, flags=re.IGNORECASE):
                val = striped.split("=", 1)[1]
                val = val.split(";", 1)[0].strip()
                return float(val)
    raise ValueError(f"Cannot parse dt from {mdp_file}")


def set_nsteps_in_mdp(mdp_file, new_nsteps):
    with open(mdp_file, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()

    out = []
    replaced = False
    for line in lines:
        stripped = line.lstrip()
        if stripped.startswith(";"):
            out.append(line)
            continue
        if (not replaced) and re.match(r"^nsteps\\s*=", stripped, flags=re.IGNORECASE):
            out.append(f"nsteps                  = {new_nsteps}      ; overridden by Step4 prepare script\\n")
            replaced = True
            continue
        out.append(line)

    if not replaced:
        if out and not out[-1].endswith("\n"):
            out[-1] = out[-1] + "\n"
        out.append(f"nsteps                  = {new_nsteps}      ; appended by Step4 prepare script\\n")

    with open(mdp_file, "w", encoding="utf-8", newline="\n") as f:
        f.writelines(out)


def normalize_gro_for_gmx(gro_file):
    with open(gro_file, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f]

    if len(lines) < 3:
        raise ValueError(f"GRO too short: {gro_file}")

    title = lines[0]
    try:
        natoms = int(lines[1].strip())
    except ValueError as exc:
        raise ValueError(f"Invalid GRO atom count line in {gro_file}: {lines[1]!r}") from exc

    # Recover from wrong header count by inferring atom-line count from file layout.
    if len(lines) == 2 + natoms + 1:
        atom_lines = lines[2 : 2 + natoms]
        box_line = lines[2 + natoms]
    else:
        if len(lines) < 4:
            raise ValueError(f"GRO truncated: {gro_file}")
        atom_lines = lines[2:-1]
        box_line = lines[-1]
        natoms = len(atom_lines)

    out = [title, str(natoms)]

    for i in range(natoms):
        ln_no = i + 3
        line = atom_lines[i]
        if len(line) < 20:
            raise ValueError(f"GRO short atom line at {ln_no}: {gro_file}")

        resnr_s = line[0:5].strip()
        resname = line[5:10].strip()[:5]
        atomname = line[10:15].strip()[:5]
        tail = line[15:]

        try:
            resnr = int(resnr_s) if resnr_s else 0
        except ValueError as exc:
            raise ValueError(f"GRO residue index parse error at line {ln_no}: {gro_file}") from exc

        m = COORD_RE.search(tail)
        if not m:
            raise ValueError(f"GRO coordinate-tail parse error at line {ln_no}: {gro_file}")

        atomnr_s = tail[: m.start()].strip().replace(" ", "")
        if not atomnr_s.isdigit():
            raise ValueError(f"GRO atom index parse error at line {ln_no}: {gro_file}")
        atomnr = int(atomnr_s)

        parts = m.group(1).split()
        if len(parts) not in (3, 6):
            raise ValueError(f"GRO coordinate token count error at line {ln_no}: {gro_file}")

        vals = [float(p) for p in parts]
        res5 = resnr % 100000
        atom5 = atomnr % 100000

        if len(vals) == 3:
            x, y, z = vals
            out.append(f"{res5:5d}{resname:<5}{atomname:>5}{atom5:5d}{x:8.3f}{y:8.3f}{z:8.3f}")
        else:
            x, y, z, vx, vy, vz = vals
            out.append(f"{res5:5d}{resname:<5}{atomname:>5}{atom5:5d}{x:8.3f}{y:8.3f}{z:8.3f}{vx:8.4f}{vy:8.4f}{vz:8.4f}")

    out.append(box_line)

    with open(gro_file, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out) + "\n")


def prepare_one_case(case_src, case_root, mdref_dir, prod_ps, overwrite):
    input_dir = os.path.join(case_root, "input")
    ref_dir = os.path.join(case_root, "reference")
    out_dir = os.path.join(case_root, "output")

    if os.path.isdir(case_root):
        if not overwrite:
            return "skipped"
        shutil.rmtree(case_root)

    os.makedirs(input_dir, exist_ok=True)
    os.makedirs(ref_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)

    for name in os.listdir(case_src):
        src_path = os.path.join(case_src, name)
        dst_path = os.path.join(input_dir, name)
        if os.path.isdir(src_path):
            shutil.copytree(src_path, dst_path)
        else:
            shutil.copy2(src_path, dst_path)

    # Copy all MD reference files so Step5 can run solvate/ions/EM/NVT/NPT/MD directly.
    for name in os.listdir(mdref_dir):
        src_path = os.path.join(mdref_dir, name)
        dst_path = os.path.join(ref_dir, name)
        if os.path.isdir(src_path):
            shutil.copytree(src_path, dst_path)
        else:
            shutil.copy2(src_path, dst_path)

    md_mdp = os.path.join(ref_dir, "md-charmm.mdp")

    system_gro = os.path.join(input_dir, "system.gro")
    if not os.path.isfile(system_gro):
        raise FileNotFoundError(f"Missing system.gro: {system_gro}")
    try:
        normalize_gro_for_gmx(system_gro)
    except Exception as exc:
        # Keep original GRO if normalization cannot parse uncommon line layout.
        log(f"  WARN: skip GRO normalization for {system_gro} ({exc})")

    if prod_ps is not None:
        dt_value = extract_dt_from_mdp(md_mdp)
        if dt_value <= 0:
            raise ValueError(f"Invalid dt in {md_mdp}: {dt_value}")
        nsteps_value = int(round(prod_ps / dt_value))
        if nsteps_value <= 0:
            raise ValueError(f"Computed non-positive nsteps={nsteps_value} for case: {case_root}")
        set_nsteps_in_mdp(md_mdp, nsteps_value)

    return "prepared"


def main():
    args = parse_args()

    step3_root = os.path.realpath(args.step3_root)
    mdref_dir = os.path.realpath(args.mdref_dir)
    output_root = os.path.realpath(args.output_root)

    if not os.path.isdir(step3_root):
        fail(f"Step3 root not found: {step3_root}")
    if not os.path.isdir(mdref_dir):
        fail(f"MDReference dir not found: {mdref_dir}")

    md_mdp = os.path.join(mdref_dir, "md-charmm.mdp")
    if not os.path.isfile(md_mdp):
        fail(f"Missing file: {md_mdp}")

    os.makedirs(output_root, exist_ok=True)

    prod_ps = args.prod_ps
    if args.prod_ns is not None:
        prod_ps = args.prod_ns * 1000.0

    log(f"Step3 input root: {step3_root}")
    log(f"MD reference dir: {mdref_dir}")
    log(f"Step4 output root: {output_root}")
    if prod_ps is None:
        log("Production length: keep nsteps from md-charmm.mdp")
    else:
        log(f"Production length override: {prod_ps:.6f} ps")

    total = 0
    success = 0
    failed = 0
    skipped = 0

    oxygen_dirs = sorted([d for d in os.listdir(step3_root) if os.path.isdir(os.path.join(step3_root, d))])
    for oxygen in oxygen_dirs:
        if args.oxygen and oxygen != args.oxygen:
            continue

        oxygen_path = os.path.join(step3_root, oxygen)
        case_names = sorted([d for d in os.listdir(oxygen_path) if os.path.isdir(os.path.join(oxygen_path, d))])

        for case_name in case_names:
            if not fnmatch.fnmatch(case_name, args.case_glob):
                continue

            total += 1
            case_src = os.path.join(oxygen_path, case_name)
            case_root = os.path.join(output_root, oxygen, case_name)
            log(f"Preparing case: {oxygen}/{case_name}")

            try:
                status = prepare_one_case(case_src, case_root, mdref_dir, prod_ps, args.overwrite)
            except Exception as exc:
                failed += 1
                log(f"  FAILED: {oxygen}/{case_name} ({exc})")
                continue

            if status == "skipped":
                skipped += 1
                log(f"  SKIPPED existing: {oxygen}/{case_name} (use --overwrite to rebuild)")
            else:
                success += 1
                log(f"  DONE: {oxygen}/{case_name}")

    log(f"Summary: total={total} success={success} failed={failed} skipped={skipped}")
    if failed > 0:
        sys.exit(2)


if __name__ == "__main__":
    main()
