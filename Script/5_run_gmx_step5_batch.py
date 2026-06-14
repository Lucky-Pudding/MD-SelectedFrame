#!/usr/bin/env python3
"""
Batch runner for Script/5_run_gmx_step5.sh.

Features:
1) Traverse step4 output layout: <root>/<oxygen>/<case>/{input,reference,output}
2) Run each case via step5 shell script
3) GPU strategy:
    - auto (default):
      - if GPU 0 and 1 are both available: O2M/NO_O2 -> GPU0, O2Q -> GPU1
      - if only one GPU is available: serial queue on that GPU
    - fixed: per-group GPU mapping with groups sharing one GPU queued serially
    - rotate: all selected cases share GPUs in round-robin order
"""

import argparse
import glob
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed


SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_STEP5_SH = os.path.join(SCRIPT_DIR, "5_run_gmx_step5.sh")
DEFAULT_ROOT = "../Binding_Analysis_Results/4_GMX_Runs"


def parse_args():
    # Parse command-line arguments for batch running step5 shell script on step4 case folders
    parser = argparse.ArgumentParser(
        description="Batch run step5 shell script on step4 case folders.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python 5_run_gmx_step5_batch.py
  python 5_run_gmx_step5_batch.py --oxygen O2M --gpu-o2m 0
  python 5_run_gmx_step5_batch.py --oxygen NO_O2 --gpu-no-o2 0
  python 5_run_gmx_step5_batch.py --mode rotate --gpu-list 0 1
  python 5_run_gmx_step5_batch.py --case-glob "*_F702" --dry-run
        """,
    )

    parser.add_argument(
        "--step5-root",
        default=DEFAULT_ROOT,
        help=f"Root directory containing O2M/O2Q/NO_O2 folders (default: {DEFAULT_ROOT})",
    )
    parser.add_argument(
        "--step5-sh",
        default=DEFAULT_STEP5_SH,
        help=f"Path to step5 shell script (default: {DEFAULT_STEP5_SH})",
    )
    parser.add_argument(
        "--oxygen",
        choices=["BOTH", "ALL", "O2M", "O2Q", "NO_O2"],
        default="BOTH",
        help="Select system group(s) to run (default: BOTH)",
    )
    parser.add_argument(
        "--case-glob",
        default="*",
        help="Shell glob to select case directories under each oxygen folder",
    )

    parser.add_argument(
        "--mode",
        choices=["auto", "fixed", "rotate"],
        default="auto",
        help="GPU scheduling mode: auto/fixed/rotate (default: auto)",
    )
    parser.add_argument("--gpu-o2m", default="0", help="GPU id for O2M in fixed mode")
    parser.add_argument("--gpu-o2q", default="1", help="GPU id for O2Q in fixed mode")
    parser.add_argument("--gpu-no-o2", default="0", help="GPU id for NO_O2 in fixed mode")
    parser.add_argument(
        "--gpu-list",
        nargs="+",
        default=["0", "1"],
        help="GPU id list for rotate mode (default: 0 1)",
    )

    parser.add_argument("--gmx-cmd", default="gmx", help="Gromacs command")
    parser.add_argument("--maxwarn", type=int, default=2, help="grompp -maxwarn")
    parser.add_argument("--threads", type=int, default=0, help="mdrun -nt, 0 disables")
    parser.add_argument("--ntomp", type=int, default=12, help="mdrun -ntomp")
    parser.add_argument("--ntmpi", type=int, default=1, help="mdrun -ntmpi")
    parser.add_argument("--nb", default="gpu", help="mdrun -nb mode")
    parser.add_argument("--forcefield-parent", default="", help="grompp include parent path")
    parser.add_argument("--pname", default="SOD", help="genion positive ion name")
    parser.add_argument("--nname", default="CLA", help="genion negative ion name")
    parser.add_argument("--no-neutral", action="store_true", help="Disable genion -neutral")
    parser.add_argument("--salt-conc", type=float, default=0.15, help="genion salt concentration")
    parser.add_argument("--water-gro", default="spc216.gro", help="Solvent coordinates file")

    parser.add_argument("--dry-run", action="store_true", help="Print commands only")
    parser.add_argument(
        "--stop-on-error",
        action="store_true",
        help="Stop current queue/worker when one case fails",
    )

    args = parser.parse_args()

    if args.maxwarn < 0:
        parser.error("--maxwarn must be >= 0")
    if args.threads < 0:
        parser.error("--threads must be >= 0")
    if args.ntomp < 0:
        parser.error("--ntomp must be >= 0")
    if args.ntmpi < 0:
        parser.error("--ntmpi must be >= 0")
    if args.salt_conc <= 0:
        parser.error("--salt-conc must be > 0")
    if not args.gpu_list:
        parser.error("--gpu-list must not be empty")

    args.neutral = not args.no_neutral
    return args


def detect_available_gpus():
    # Detect available GPUs using nvidia-smi or CUDA_VISIBLE_DEVICES
    try:
        proc = subprocess.run(
            ["nvidia-smi", "--query-gpu=index", "--format=csv,noheader"],
            check=True,
            capture_output=True,
            text=True,
        )
        gpu_ids = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
        if gpu_ids:
            return gpu_ids
    except (subprocess.CalledProcessError, FileNotFoundError):
        pass

    # Fallback to CUDA_VISIBLE_DEVICES when nvidia-smi is unavailable.
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES", "").strip()
    if cvd:
        parts = [p.strip() for p in cvd.split(",") if p.strip() and p.strip() != "-1"]
        if parts:
            return parts

    return []


def build_step5_cmd(step5_sh, case_dir, gpu_id, args):
    # Build command list for running step5 shell script with given parameters
    cmd = [
        "bash",
        step5_sh,
        "--case-root",
        case_dir,
        "--gpu-id",
        str(gpu_id),
        "--gmx-cmd",
        args.gmx_cmd,
        "--maxwarn",
        str(args.maxwarn),
        "--threads",
        str(args.threads),
        "--ntomp",
        str(args.ntomp),
        "--ntmpi",
        str(args.ntmpi),
        "--nb",
        args.nb,
        "--pname",
        args.pname,
        "--nname",
        args.nname,
        "--salt-conc",
        str(args.salt_conc),
        "--water-gro",
        args.water_gro,
    ]

    if args.forcefield_parent:
        cmd.extend(["--forcefield-parent", args.forcefield_parent])
    if args.neutral:
        cmd.append("--neutral")
    if args.dry_run:
        cmd.append("--dry-run")

    return cmd


def list_cases(step5_root, oxygen, case_glob):
    oxygen_root = os.path.join(step5_root, oxygen)
    if not os.path.isdir(oxygen_root):
        return []
    pattern = os.path.join(oxygen_root, case_glob)
    return sorted([p for p in glob.glob(pattern) if os.path.isdir(p)])


def run_case(step5_sh, case_dir, oxygen, gpu_id, args):
    cmd = build_step5_cmd(step5_sh, case_dir, gpu_id, args)
    print(f"[Step5Batch][{oxygen}] GPU {gpu_id} -> {case_dir}")
    try:
        subprocess.run(cmd, check=True)
        return True
    except subprocess.CalledProcessError as exc:
        print(f"[Step5Batch][{oxygen}] FAILED (exit {exc.returncode}): {case_dir}")
        return False


def run_fixed_mode(step5_sh, step5_root, selected, args):
    gpu_map = {"O2M": args.gpu_o2m, "O2Q": args.gpu_o2q, "NO_O2": args.gpu_no_o2}

    def run_gpu_queue(gpu_id, oxygen_list):
        ok = True
        for oxygen in oxygen_list:
            cases = list_cases(step5_root, oxygen, args.case_glob)
            if not cases:
                print(f"[Step5Batch][{oxygen}] skip: no matched case dirs")
                continue

            print(f"[Step5Batch][{oxygen}] GPU {gpu_id}, cases: {len(cases)}")
            for idx, case_dir in enumerate(cases, start=1):
                print(f"[Step5Batch][{oxygen}] ({idx}/{len(cases)})")
                case_ok = run_case(step5_sh, case_dir, oxygen, gpu_id, args)
                ok = ok and case_ok
                if (not case_ok) and args.stop_on_error:
                    return False
        return ok

    buckets = {}
    for oxygen in selected:
        buckets.setdefault(gpu_map[oxygen], []).append(oxygen)

    if len(buckets) == 1:
        gpu_id, oxygen_list = next(iter(buckets.items()))
        return run_gpu_queue(gpu_id, oxygen_list)

    all_ok = True
    with ThreadPoolExecutor(max_workers=len(buckets)) as pool:
        futures = {
            pool.submit(run_gpu_queue, gpu_id, oxygen_list): gpu_id
            for gpu_id, oxygen_list in buckets.items()
        }
        for future in as_completed(futures):
            gpu_id = futures[future]
            ok = future.result()
            all_ok = all_ok and ok
            print(f"[Step5Batch] gpu queue finished: GPU {gpu_id}, success={ok}")
    return all_ok


def run_serial_mode(step5_sh, step5_root, selected, gpu_id, args):
    all_ok = True
    for oxygen in selected:
        cases = list_cases(step5_root, oxygen, args.case_glob)
        if not cases:
            print(f"[Step5Batch][{oxygen}] skip: no matched case dirs")
            continue

        print(f"[Step5Batch][{oxygen}] serial on GPU {gpu_id}, cases: {len(cases)}")
        for idx, case_dir in enumerate(cases, start=1):
            print(f"[Step5Batch][{oxygen}] ({idx}/{len(cases)})")
            case_ok = run_case(step5_sh, case_dir, oxygen, gpu_id, args)
            all_ok = all_ok and case_ok
            if (not case_ok) and args.stop_on_error:
                return False

    return all_ok


def run_rotate_mode(step5_sh, step5_root, selected, args):
    tasks = []
    for oxygen in selected:
        for case_dir in list_cases(step5_root, oxygen, args.case_glob):
            tasks.append((oxygen, case_dir))

    if not tasks:
        print("[Step5Batch] skip: no matched case dirs")
        return True

    gpu_ids = list(args.gpu_list)
    buckets = {gpu_id: [] for gpu_id in gpu_ids}
    for idx, task in enumerate(tasks):
        gpu_id = gpu_ids[idx % len(gpu_ids)]
        buckets[gpu_id].append(task)

    def worker(gpu_id, items):
        ok = True
        for oxygen, case_dir in items:
            case_ok = run_case(step5_sh, case_dir, oxygen, gpu_id, args)
            ok = ok and case_ok
            if (not case_ok) and args.stop_on_error:
                break
        return ok

    all_ok = True
    max_workers = min(len(gpu_ids), len(tasks))
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = {
            pool.submit(worker, gpu_id, items): gpu_id
            for gpu_id, items in buckets.items()
            if items
        }
        for future in as_completed(futures):
            gpu_id = futures[future]
            ok = future.result()
            all_ok = all_ok and ok
            print(f"[Step5Batch] gpu worker finished: GPU {gpu_id}, success={ok}")

    return all_ok


def main():
    args = parse_args()
    os.chdir(SCRIPT_DIR)

    step5_root = os.path.realpath(os.path.join(SCRIPT_DIR, args.step5_root))
    step5_sh = os.path.realpath(os.path.join(SCRIPT_DIR, args.step5_sh))

    if not os.path.isdir(step5_root):
        print(f"[Step5Batch][ERROR] Missing step5 root: {step5_root}", file=sys.stderr)
        sys.exit(1)
    if not os.path.isfile(step5_sh):
        print(f"[Step5Batch][ERROR] Missing script: {step5_sh}", file=sys.stderr)
        sys.exit(1)

    if args.oxygen == "BOTH":
        selected = ["O2M", "O2Q"]
    elif args.oxygen == "ALL":
        selected = ["O2M", "O2Q", "NO_O2"]
    else:
        selected = [args.oxygen]

    selected = [ox for ox in selected if os.path.isdir(os.path.join(step5_root, ox))]
    if not selected:
        print(f"[Step5Batch] No selected oxygen folders found under: {step5_root}")
        sys.exit(0)

    print("=" * 70)
    print("STEP5 BATCH RUNNER")
    print("=" * 70)
    print(f"step5 root : {step5_root}")
    print(f"step5 shell: {step5_sh}")
    print(f"oxygen     : {selected}")
    print(f"mode       : {args.mode}")

    if args.mode == "auto":
        gpu_ids = detect_available_gpus()
        print(f"detected gpu ids: {gpu_ids}")

        if "0" in gpu_ids and "1" in gpu_ids:
            print("auto plan  : dual-GPU fixed mapping O2M/NO_O2->0, O2Q->1")
            args.gpu_o2m = "0"
            args.gpu_o2q = "1"
            args.gpu_no_o2 = "0"
            ok = run_fixed_mode(step5_sh, step5_root, selected, args)
        elif len(gpu_ids) >= 1:
            one_gpu = gpu_ids[0]
            print(f"auto plan  : single-GPU serial queue on GPU {one_gpu} (O2M -> O2Q -> NO_O2)")
            ordered = [ox for ox in ["O2M", "O2Q", "NO_O2"] if ox in selected]
            ok = run_serial_mode(step5_sh, step5_root, ordered, one_gpu, args)
        else:
            print("[Step5Batch][ERROR] No GPU detected for auto mode", file=sys.stderr)
            sys.exit(1)
    elif args.mode == "fixed":
        print(f"fixed map  : O2M->{args.gpu_o2m}, O2Q->{args.gpu_o2q}, NO_O2->{args.gpu_no_o2}")
        ok = run_fixed_mode(step5_sh, step5_root, selected, args)
    else:
        print(f"gpu list   : {args.gpu_list}")
        ok = run_rotate_mode(step5_sh, step5_root, selected, args)

    if ok:
        print("\n[Step5Batch] Completed successfully")
        sys.exit(0)

    print("\n[Step5Batch] Completed with failures", file=sys.stderr)
    sys.exit(1)


if __name__ == "__main__":
    main()
