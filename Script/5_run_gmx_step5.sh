
#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

CASE_ROOT="$(pwd)"
SYSTEM_GRO=""
TOPOL_TOP=""
REF_DIR=""
OUT_DIR=""
GMX_CMD="gmx"
MAXWARN=2
THREADS=0
NTOMP=12
NTMPI=1
NB_MODE="gpu"
FORCEFIELD_PARENT=""
PNAME="SOD"
NNAME="CLA"
NEUTRAL=true
SALT_CONC="0.15"
WATER_GRO="spc216.gro"
GPU_ID="0"
DRY_RUN=false
LOCK_O2_RESID="529"
LOCK_CA_CUTOFF_NM="0.7"
ENABLE_O2_LOCK=true

print_usage() {
	cat <<'EOF'
Usage:
	bash Script/5_run_gmx_step5.sh [options]

Description:
	Step 5 single-case MD runner.
	Execute six MD steps, then trajectory post-process:
  1) solvate
  2) add ions
  3) EM
  4) NVT
  5) NPT
  6) production MD
	7) trajectory PBC/center/fit (output in sibling Trajact directory)

	Mode A (case-root mode):
    <case-root>/input/system.gro
    <case-root>/input/topol.top
    <case-root>/reference/ions.mdp
    <case-root>/reference/emin-charmm.mdp
    <case-root>/reference/nvt-charmm.mdp
    <case-root>/reference/npt-charmm.mdp
    <case-root>/reference/md-charmm.mdp

	Mode B (standalone mode):
	pass --system-gro directly and optionally set --topol-top/--ref-dir/--out-dir.

  Runtime behavior:
	- Working directory is switched to directory of topol.top
	- All generated files are written under output directory

Options:
	--case-root PATH         Case root containing input/reference/output (mode A, default: current directory)
	--system-gro PATH        Input system GRO file (mode B)
	--topol-top PATH         Topology file path, default: same dir as system.gro/topol.top (mode B)
	--ref-dir PATH           MDP directory, default: Script/../MDReference (mode B)
	--out-dir PATH           Output directory, default: ./output under topol.top dir (mode B)
  --gmx-cmd CMD            Gromacs command or absolute path (default: gmx)
  --maxwarn INT            grompp -maxwarn value (default: 2)
	--threads INT            mdrun -nt value, 0 means disabled (default: 0)
	--ntomp INT              mdrun -ntomp value (default: 12)
	--ntmpi INT              mdrun -ntmpi value (default: 1)
	--nb MODE                mdrun -nb mode, e.g. gpu/cpu/auto (default: gpu)
  --forcefield-parent PATH Parent folder for grompp include path (-I PATH)
	--gpu-id ID              Export CUDA_VISIBLE_DEVICES=ID for this run
  --pname NAME             Positive ion name for genion (default: SOD)
  --nname NAME             Negative ion name for genion (default: CLA)
  --neutral                Use genion -neutral (default: on)
	--salt-conc FLOAT        Use genion -conc (M), default 0.15
	--water-gro FILE         Solvent coordinate file for solvate (default: spc216.gro)
	--lock-o2-resid INT      Residue id used for O2 lock group generation (default: 529)
	--lock-ca-cutoff FLOAT   Pocket CA cutoff in nm for O2 lock selection (default: 0.7)
	--no-o2-lock             Disable lock-group index generation before NVT
  --dry-run                Print commands only
  --help                   Show help
EOF
}

log() {
	echo "[Step5] $*"
}

fail() {
	echo "[Step5][ERROR] $*" >&2
	exit 1
}

enable_record_log() {
	local case_root="$1"
	local log_file="$case_root/record.log"
	mkdir -p "$case_root"
	# Record all stdout/stderr to log while keeping terminal output visible.
	exec > >(tee -a "$log_file") 2>&1
	log "Recording all output to: $log_file"
}

is_non_negative_int() {
	[[ "$1" =~ ^[0-9]+$ ]]
}

is_positive_number() {
	[[ "$1" =~ ^[0-9]*\.?[0-9]+$ ]] && awk -v x="$1" 'BEGIN{exit !(x>0)}'
}

run_cmd() {
	if $DRY_RUN; then
		printf 'DRY-RUN: '
		printf '%q ' "$@"
		echo
		return 0
	fi
	"$@"
}

run_mdrun() {
	local deffnm="$1"
	if $DRY_RUN; then
		if [[ -n "$GPU_ID" ]]; then
			echo "DRY-RUN: CUDA_VISIBLE_DEVICES=$GPU_ID $GMX_CMD mdrun -v -deffnm $deffnm -ntomp $NTOMP -ntmpi $NTMPI -nb $NB_MODE -pme gpu -pmefft gpu -bonded gpu -update gpu ${mdrun_args[*]}"
		else
			echo "DRY-RUN: $GMX_CMD mdrun -v -deffnm $deffnm -ntomp $NTOMP -ntmpi $NTMPI -nb $NB_MODE -pme gpu -pmefft gpu -bonded gpu -update gpu ${mdrun_args[*]}"
		fi
		return 0
	fi
	if [[ -n "$GPU_ID" ]]; then
		CUDA_VISIBLE_DEVICES="$GPU_ID" "$GMX_CMD" mdrun -v -deffnm "$deffnm" -ntomp "$NTOMP" -ntmpi "$NTMPI" -nb "$NB_MODE" -pme gpu -pmefft gpu -bonded gpu -update gpu "${mdrun_args[@]}"
	else
		"$GMX_CMD" mdrun -v -deffnm "$deffnm" -ntomp "$NTOMP" -ntmpi "$NTMPI" -nb "$NB_MODE" -pme gpu -pmefft gpu -bonded gpu -update gpu "${mdrun_args[@]}"
	fi
}

resolve_gmx_cmd() {
	local requested="$1"
	if [[ "$requested" == */* ]]; then
		[[ -x "$requested" ]] && { echo "$requested"; return 0; }
		return 1
	fi
	if command -v "$requested" >/dev/null 2>&1; then
		command -v "$requested"
		return 0
	fi
	for cand in "/luna/gromacs/bin/gmx" "/usr/local/bin/gmx" "/usr/bin/gmx"; do
		if [[ -x "$cand" ]]; then
			echo "$cand"
			return 0
		fi
	done
	return 1
}

while [[ $# -gt 0 ]]; do
	case "$1" in
		--case-root)
			CASE_ROOT="$2"
			shift 2
			;;
		--system-gro)
			SYSTEM_GRO="$2"
			shift 2
			;;
		--topol-top)
			TOPOL_TOP="$2"
			shift 2
			;;
		--ref-dir)
			REF_DIR="$2"
			shift 2
			;;
		--out-dir)
			OUT_DIR="$2"
			shift 2
			;;
		--gmx-cmd)
			GMX_CMD="$2"
			shift 2
			;;
		--maxwarn)
			MAXWARN="$2"
			shift 2
			;;
		--threads)
			THREADS="$2"
			shift 2
			;;
		--ntomp)
			NTOMP="$2"
			shift 2
			;;
		--ntmpi)
			NTMPI="$2"
			shift 2
			;;
		--nb)
			NB_MODE="$2"
			shift 2
			;;
		--forcefield-parent)
			FORCEFIELD_PARENT="$2"
			shift 2
			;;
		--gpu-id)
			GPU_ID="$2"
			shift 2
			;;
		--pname)
			PNAME="$2"
			shift 2
			;;
		--nname)
			NNAME="$2"
			shift 2
			;;
		--neutral)
			NEUTRAL=true
			shift
			;;
		--salt-conc)
			SALT_CONC="$2"
			shift 2
			;;
		--water-gro)
			WATER_GRO="$2"
			shift 2
			;;
		--dry-run)
			DRY_RUN=true
			shift
			;;
		--lock-o2-resid)
			LOCK_O2_RESID="$2"
			shift 2
			;;
		--lock-ca-cutoff)
			LOCK_CA_CUTOFF_NM="$2"
			shift 2
			;;
		--no-o2-lock)
			ENABLE_O2_LOCK=false
			shift
			;;
		--help)
			print_usage
			exit 0
			;;
		*)
			fail "Unknown argument: $1"
			;;
	esac
done

if ! is_non_negative_int "$MAXWARN"; then
	fail "--maxwarn must be a non-negative integer"
fi
if ! is_non_negative_int "$THREADS"; then
	fail "--threads must be a non-negative integer"
fi
if ! is_non_negative_int "$NTOMP"; then
	fail "--ntomp must be a non-negative integer"
fi
if ! is_non_negative_int "$NTMPI"; then
	fail "--ntmpi must be a non-negative integer"
fi
if [[ -n "$SALT_CONC" ]] && ! is_positive_number "$SALT_CONC"; then
	fail "--salt-conc must be a positive number"
fi
if ! is_non_negative_int "$LOCK_O2_RESID"; then
	fail "--lock-o2-resid must be a non-negative integer"
fi
if ! is_positive_number "$LOCK_CA_CUTOFF_NM"; then
	fail "--lock-ca-cutoff must be a positive number"
fi

export CUDA_VISIBLE_DEVICES="$GPU_ID"

if [[ -n "$SYSTEM_GRO" ]]; then
	# Mode B: standalone single-file mode.
	SYSTEM_GRO="$(realpath -m "$SYSTEM_GRO")"
	[[ -f "$SYSTEM_GRO" ]] || fail "Missing file: $SYSTEM_GRO"

	if [[ -z "$TOPOL_TOP" ]]; then
		TOPOL_TOP="$(dirname "$SYSTEM_GRO")/topol.top"
	fi
	TOPOL_TOP="$(realpath -m "$TOPOL_TOP")"

	if [[ -z "$REF_DIR" ]]; then
		REF_DIR="$SCRIPT_DIR/../MDReference"
	fi
	REF_DIR="$(realpath -m "$REF_DIR")"

	if [[ -z "$OUT_DIR" ]]; then
		OUT_DIR="$(dirname "$TOPOL_TOP")/output"
	fi
	OUT_DIR="$(realpath -m "$OUT_DIR")"
	INPUT_DIR="$(dirname "$TOPOL_TOP")"
	CASE_ROOT="$INPUT_DIR"
else
	# Mode A: case-root mode.
	CASE_ROOT="$(realpath -m "$CASE_ROOT")"
	INPUT_DIR="$CASE_ROOT/input"
	if [[ -z "$REF_DIR" ]]; then
		REF_DIR="$CASE_ROOT/reference"
	fi
	REF_DIR="$(realpath -m "$REF_DIR")"
	if [[ -z "$OUT_DIR" ]]; then
		OUT_DIR="$CASE_ROOT/output"
	fi
	OUT_DIR="$(realpath -m "$OUT_DIR")"
	SYSTEM_GRO="$INPUT_DIR/system.gro"
	if [[ -z "$TOPOL_TOP" ]]; then
		TOPOL_TOP="$INPUT_DIR/topol.top"
	fi
	TOPOL_TOP="$(realpath -m "$TOPOL_TOP")"
fi

enable_record_log "$CASE_ROOT"

[[ -d "$INPUT_DIR" ]] || fail "Missing input dir: $INPUT_DIR"
[[ -d "$REF_DIR" ]] || fail "Missing reference dir: $REF_DIR"
[[ -f "$SYSTEM_GRO" ]] || fail "Missing file: $SYSTEM_GRO"
[[ -f "$TOPOL_TOP" ]] || fail "Missing file: $TOPOL_TOP"
[[ -f "$REF_DIR/ions.mdp" ]] || fail "Missing file: $REF_DIR/ions.mdp"
[[ -f "$REF_DIR/emin-charmm.mdp" ]] || fail "Missing file: $REF_DIR/emin-charmm.mdp"
[[ -f "$REF_DIR/nvt-charmm.mdp" ]] || fail "Missing file: $REF_DIR/nvt-charmm.mdp"
[[ -f "$REF_DIR/npt-charmm.mdp" ]] || fail "Missing file: $REF_DIR/npt-charmm.mdp"
[[ -f "$REF_DIR/md-charmm.mdp" ]] || fail "Missing file: $REF_DIR/md-charmm.mdp"

if [[ -n "$FORCEFIELD_PARENT" ]]; then
	FORCEFIELD_PARENT="$(realpath -m "$FORCEFIELD_PARENT")"
	[[ -d "$FORCEFIELD_PARENT" ]] || fail "--forcefield-parent does not exist: $FORCEFIELD_PARENT"
fi

if ! $DRY_RUN; then
	GMX_RESOLVED="$(resolve_gmx_cmd "$GMX_CMD" || true)"
	[[ -n "$GMX_RESOLVED" ]] || fail "Cannot find gmx command: $GMX_CMD"
	GMX_CMD="$GMX_RESOLVED"
fi

mkdir -p "$OUT_DIR"

include_args=()
if [[ -n "$FORCEFIELD_PARENT" ]]; then
	include_args=("-I" "$FORCEFIELD_PARENT")
fi

mdrun_args=()
if [[ "$THREADS" -gt 0 ]]; then
	mdrun_args=("-nt" "$THREADS")
fi

genion_args=("-pname" "$PNAME" "-nname" "$NNAME")
if $NEUTRAL; then
	genion_args+=("-neutral")
fi
if [[ -n "$SALT_CONC" ]]; then
	genion_args+=("-conc" "$SALT_CONC")
fi

log "Case root: $CASE_ROOT"
log "Working dir: $INPUT_DIR"
log "system.gro: $SYSTEM_GRO"
log "topol.top: $TOPOL_TOP"
if [[ -n "${CUDA_VISIBLE_DEVICES:-}" ]]; then
	log "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES}"
fi
log "Output dir: $OUT_DIR"
log "gmx command: $GMX_CMD"
log "mdrun core: -v -ntomp $NTOMP -ntmpi $NTMPI -nb $NB_MODE -pme gpu -pmefft gpu -bonded gpu -update gpu"
log "genion conc: $SALT_CONC M"
log "O2 lock: $ENABLE_O2_LOCK (resid=$LOCK_O2_RESID, CA cutoff=${LOCK_CA_CUTOFF_NM} nm)"

OUT_PARENT_DIR="$(dirname "$OUT_DIR")"
TRAJACT_DIR="$OUT_PARENT_DIR/Trajact"
BASE_NDX="$OUT_DIR/base.ndx"
POCKET_CA_NDX="$OUT_DIR/pocket_CA.ndx"
O2_FIXED_NDX="$OUT_DIR/o2_fixed.ndx"
INDEX_NDX="$OUT_DIR/index.ndx"

pushd "$INPUT_DIR" >/dev/null

# 1) Add water
log "Step 1/6: solvate"
run_cmd "$GMX_CMD" solvate -cp "$SYSTEM_GRO" -cs "$WATER_GRO" -o "$OUT_DIR/solv.gro" -p "$TOPOL_TOP"

# 2) Add ions
log "Step 2/6: add ions"
run_cmd "$GMX_CMD" grompp -f "$REF_DIR/ions.mdp" -c "$OUT_DIR/solv.gro" -p "$TOPOL_TOP" -o "$OUT_DIR/ions.tpr" -po "$OUT_DIR/ions-out.mdp" -maxwarn "$MAXWARN" "${include_args[@]}"
if $DRY_RUN; then
	echo "DRY-RUN: printf 'SOL\\n' | $GMX_CMD genion -s $OUT_DIR/ions.tpr -o $OUT_DIR/solv_ions.gro -conc $SALT_CONC -p $TOPOL_TOP -pname $PNAME -nname $NNAME -neutral"
else
	printf 'SOL\n' | "$GMX_CMD" genion -s "$OUT_DIR/ions.tpr" -o "$OUT_DIR/solv_ions.gro" -p "$TOPOL_TOP" "${genion_args[@]}"
fi

# 3) Energy minimization
log "Step 3/6: EM"
run_cmd "$GMX_CMD" grompp -f "$REF_DIR/emin-charmm.mdp" -c "$OUT_DIR/solv_ions.gro" -p "$TOPOL_TOP" -o "$OUT_DIR/em.tpr" -po "$OUT_DIR/em-out.mdp" -maxwarn "$MAXWARN" "${include_args[@]}"
run_mdrun "$OUT_DIR/em"

# 4) Build index groups to lock oxygen near pocket CA
if $ENABLE_O2_LOCK; then
	log "Step 4/7: build lock index groups before NVT"
	run_cmd "$GMX_CMD" make_ndx -f "$OUT_DIR/em.gro" -o "$BASE_NDX" <<<'q'
	run_cmd "$GMX_CMD" select -f "$OUT_DIR/em.gro" -s "$OUT_DIR/em.gro" -on "$POCKET_CA_NDX" -select "name CA and within $LOCK_CA_CUTOFF_NM of resid $LOCK_O2_RESID"
	run_cmd "$GMX_CMD" select -f "$OUT_DIR/em.gro" -s "$OUT_DIR/em.gro" -on "$O2_FIXED_NDX" -select "resid $LOCK_O2_RESID"
	if $DRY_RUN; then
		echo "DRY-RUN: merge $BASE_NDX + $O2_FIXED_NDX + $POCKET_CA_NDX -> $INDEX_NDX"
	else
		{
			cat "$BASE_NDX"
			sed '0,/^\[.*\]/{s/^\[.*\]/[ O2_FIXED ]/}' "$O2_FIXED_NDX"
			sed '0,/^\[.*\]/{s/^\[.*\]/[ POCKET_CA ]/}' "$POCKET_CA_NDX"
		} >"$INDEX_NDX"
	fi
else
	log "Step 4/7: O2 lock disabled, skipping custom index generation"
fi

# 5) NVT equilibration
log "Step 5/7: NVT"
nvt_index_args=()
if $ENABLE_O2_LOCK; then
	nvt_index_args=(-n "$INDEX_NDX")
fi
run_cmd "$GMX_CMD" grompp -f "$REF_DIR/nvt-charmm.mdp" -c "$OUT_DIR/em.gro" -r "$OUT_DIR/em.gro" -p "$TOPOL_TOP" -o "$OUT_DIR/nvt.tpr" -po "$OUT_DIR/nvt-out.mdp" -maxwarn "$MAXWARN" "${include_args[@]}" "${nvt_index_args[@]}"
run_mdrun "$OUT_DIR/nvt"

# 6) NPT equilibration
log "Step 6/7: NPT"
npt_index_args=()
if $ENABLE_O2_LOCK; then
	npt_index_args=(-n "$INDEX_NDX")
fi
run_cmd "$GMX_CMD" grompp -f "$REF_DIR/npt-charmm.mdp" -c "$OUT_DIR/nvt.gro" -r "$OUT_DIR/nvt.gro" -t "$OUT_DIR/nvt.cpt" -p "$TOPOL_TOP" -o "$OUT_DIR/npt.tpr" -po "$OUT_DIR/npt-out.mdp" -maxwarn "$MAXWARN" "${include_args[@]}" "${npt_index_args[@]}"
run_mdrun "$OUT_DIR/npt"

# 7) Production MD
log "Step 7/7: production MD"
md_index_args=()
if $ENABLE_O2_LOCK; then
	md_index_args=(-n "$INDEX_NDX")
fi
run_cmd "$GMX_CMD" grompp -f "$REF_DIR/md-charmm.mdp" -c "$OUT_DIR/npt.gro" -t "$OUT_DIR/npt.cpt" -p "$TOPOL_TOP" -o "$OUT_DIR/md.tpr" -po "$OUT_DIR/md-out.mdp" -maxwarn "$MAXWARN" "${include_args[@]}" "${md_index_args[@]}"
run_mdrun "$OUT_DIR/md"

# 8) Trajectory post-process (PBC center/fit), write to sibling directory of output
log "Step 8/8: trajectory post-process -> $TRAJACT_DIR"
mkdir -p "$TRAJACT_DIR"

if $DRY_RUN; then
	echo "DRY-RUN: printf '0\\n' | $GMX_CMD trjconv -s $OUT_DIR/md.tpr -f $OUT_DIR/md.xtc -o $TRAJACT_DIR/md_nojump.xtc -pbc nojump -dt 50"
	echo "DRY-RUN: printf '1\\n0\\n' | $GMX_CMD trjconv -s $OUT_DIR/md.tpr -f $TRAJACT_DIR/md_nojump.xtc -o $TRAJACT_DIR/md_center50ps.xtc -pbc mol -center -dt 50"
	echo "DRY-RUN: printf '4\\n0\\n' | $GMX_CMD trjconv -s $OUT_DIR/md.tpr -f $TRAJACT_DIR/md_center50ps.xtc -o $TRAJACT_DIR/md_sysfit50ps.xtc -fit rot+trans -dt 50"
else
	if [[ ! -f "$OUT_DIR/md.tpr" ]]; then
		fail "Missing file for trajectory processing: $OUT_DIR/md.tpr"
	fi
	if [[ ! -f "$OUT_DIR/md.xtc" ]]; then
		fail "Missing file for trajectory processing: $OUT_DIR/md.xtc"
	fi

	printf '0\n' | "$GMX_CMD" trjconv -s "$OUT_DIR/md.tpr" -f "$OUT_DIR/md.xtc" -o "$TRAJACT_DIR/md_nojump.xtc" -pbc nojump -dt 50
	printf '1\n0\n' | "$GMX_CMD" trjconv -s "$OUT_DIR/md.tpr" -f "$TRAJACT_DIR/md_nojump.xtc" -o "$TRAJACT_DIR/md_center50ps.xtc" -pbc mol -center -dt 50
	printf '4\n0\n' | "$GMX_CMD" trjconv -s "$OUT_DIR/md.tpr" -f "$TRAJACT_DIR/md_center50ps.xtc" -o "$TRAJACT_DIR/md_sysfit50ps.xtc" -fit rot+trans -dt 50
fi

popd >/dev/null

log "DONE: MD + trajectory workflow completed."
log "Trajact outputs: $TRAJACT_DIR/md_nojump.xtc, $TRAJACT_DIR/md_center50ps.xtc, $TRAJACT_DIR/md_sysfit50ps.xtc"
