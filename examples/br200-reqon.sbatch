#!/bin/bash
#SBATCH --job-name=hd_reqon
#SBATCH --partition=general
#SBATCH --nodes=16
#SBATCH --ntasks-per-node=48
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=240G
#SBATCH --time=08:00:00
#SBATCH --output=reqon-%j.log
# From the checkout use INPUT RECIPE [RECIPE ...] [STRATEGY]. For standalone
# acquisitions outside the BR200 run layout also supply --scanner FILE.
set -eo pipefail
umask 077
fail() { echo "$*" >&2; exit 2; }
resolve_source() {
    if [[ $1 =~ ^[0-9]+$ ]]; then
        local rows id state name path extra found=0 selected
        rows=$(sacct -n -P -X -j "$1" -u "$(id -un)" \
            --format=JobIDRaw,State,JobName,WorkDir) ||
            fail 'Slurm accounting unavailable. Use the original absolute acquisition directory.'
        while IFS='|' read -r id state name path extra; do
            [[ $id == "$1" ]] || continue
            [[ $state == COMPLETED ]] || fail "Job $id is $state. Select a completed acquisition."
            [[ $path == /* && -z $extra ]] || fail "Invalid working directory for job $id."
            case $name in
                miphys_cached_acquisition) selected=$path ;;
                hd_inline|hm_inline|hd_inline_*|hm_inline_*|hm_reqon_*) selected=$path/runs/$id/acq ;;
                *) fail "Unrecognized acquisition job $id. Supply the original absolute acquisition directory." ;;
            esac
            found=$((found+1))
        done <<< "$rows"
        [[ $found == 1 ]] || fail 'Could not uniquely resolve this job. Use its original absolute acquisition directory.'
    else
        local selected=$1
    fi
    [[ $selected == /* && -f "$selected/complete" && -r "$selected/ab6-measurement.json" ]] ||
        fail 'Supply a completed Engine or WEBWORLD acquisition directory containing ab6-measurement.json.'
    printf '%s\n' "$selected"
}
if [[ $# == 2 && $1 == --resolve ]]; then
    resolve_source "$2"
    exit
fi
if [[ $1 == --check ]]; then
    shift
    check=1
    nodes=16
    per=48
    memory=240
    if [[ $1 == --layout ]]; then
        if [[ ! $2 =~ ^[1-9][0-9]*$ || ! $3 =~ ^[1-9][0-9]*$ || ! $4 =~ ^[1-9][0-9]*$ ]]; then
            echo 'Use --check --layout NODES RANKS_PER_NODE GIB_PER_NODE followed by the usual inputs.' >&2
            exit 2
        fi
        nodes=$2
        per=$3
        memory=$4
        shift 4
    fi
elif [[ -n ${SLURM_JOB_ID:-} ]]; then
    check=0
    cd "$SLURM_SUBMIT_DIR"
    nodes=${SLURM_JOB_NUM_NODES:?}
    per=${SLURM_NTASKS_PER_NODE:?}
    memory=$(( ${SLURM_MEM_PER_NODE:?} / 1024 ))
else
    fail 'Use bash examples/br200-reqon.sbatch --check INPUT RECIPE or sbatch -A ACCOUNT examples/br200-reqon.sbatch INPUT RECIPE'
fi
input=
scanner=
inputs=
settings=
prepared=
mu=
recipes=()
strategy=onfly
while (( $# )); do
    case $1 in
        --inputs|--acquisition-settings|--prepared|--support-background-cm-inv)
            [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "Missing value for $1"
            case $1 in
                --inputs) inputs=$2 ;;
                --acquisition-settings) settings=$2 ;;
                --prepared) prepared=$2 ;;
                --support-background-cm-inv) mu=$2 ;;
            esac
            shift ;;
        --scanner)
            [[ -z $scanner && -f $2 && -r $2 ]] || fail 'Supply one readable --scanner FILE.'
            scanner=$2
            shift ;;
        onfly|ultrafast|conventional|streaming)
            [[ $# == 1 ]] || fail 'Put the strategy last.'
            strategy=$1 ;;
        -*) fail "Unknown option $1" ;;
        *)
            if [[ -z $input ]]; then
                input=$1
            else
                [[ -f $1 && -r $1 ]] || fail "Cannot read recipe $1"
                recipes+=("$1")
            fi ;;
    esac
    shift
done
[[ -n $input && ${#recipes[@]} -gt 0 && -f reqon.py ]] ||
    fail 'From the Engine checkout, supply a job ID, absolute acquisition folder or listmode ZIP and one or more recipe files.'
importing=0
options=()
if [[ -f $input && ! $input =~ ^[0-9]+$ ]]; then
    importing=1
    [[ -d $inputs && -z $scanner ]] || fail 'For a listmode ZIP supply --inputs DIR containing scanner, source and scene.'
    scanner=$inputs/scanner.json
    acq=$(realpath -- "$input")
    options=(--scene "$inputs/scene.json" --source "$inputs/source.json"
             --acquisition-settings "${settings:-$inputs/acquisition.json}")
    if [[ -n $prepared ]]; then options+=(--prepared "$prepared"); fi
    if [[ -n $mu ]]; then options+=(--support-background-cm-inv "$mu"); fi
else
    [[ ! $inputs && ! $settings && ! $prepared && ! $mu ]] || fail 'Only a listmode ZIP takes acquisition inputs.'
    acq=$(resolve_source "$input")
    if [[ -z $scanner && -d "$acq/readout" ]]; then
        if [[ -r "$acq/../scanner-path.txt" ]]; then
            IFS= read -r scanner < "$acq/../scanner-path.txt"
        else
            scanner="$acq/../inputs/scanner.json"
        fi
        [[ -r $scanner ]] || fail 'Supply --scanner FILE for this standalone acquisition.'
    fi
fi
echo "Source acquisition $acq"
module load python
module load cray-mpich-ucx/8.1.32
unset PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
git diff --quiet HEAD -- || fail 'Tracked files changed. Use a clean Engine checkout.'
commit=$(git rev-parse HEAD)
echo "Engine commit $commit"
if (( ! check )) && [[ -n ${MIPHYS_SUBMITTED_COMMIT:-} && $MIPHYS_SUBMITTED_COMMIT != "$commit" ]]; then
    fail 'Engine checkout changed after submission. Use the original checkout.'
fi
out="$PWD/runs/reqon-${SLURM_JOB_ID:-check}"
if ((importing)); then
    if [[ -z $prepared ]]; then
        source examples/br200-node.sh
        miphys_find_node
    fi
    work="$PWD/runs/${SLURM_JOB_ID:-check}"
    out="$work/acq"
    if (( ! check )); then
        mkdir -p runs
        mkdir "$work"
        realpath -- "$scanner" > "$work/scanner-path.txt"
    fi
fi
args=("${options[@]}" --input "$acq" --output "$out" --strategy "$strategy"
      --nodes "$nodes" --ranks-per-node "$per" --memory-gib "$memory")
if [[ -n $scanner ]]; then args+=(--scanner "$scanner"); fi
for recipe in "${recipes[@]}"; do args+=(--settings "$recipe"); done
if ((check)); then
    python3 build.py --verify
    python3 reqon.py --check "${args[@]}"
    exit
fi
echo "Saving ${#recipes[@]} reconstruction(s) under $out"
MPI_CC=cc CXX=g++ python3 build.py
srun --mpi=cray_shasta -N"$nodes" -n"$((nodes*per))" -c1 --ntasks-per-node="$per" \
    --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 \
    python3 -u reqon.py --mpi "${args[@]}"
if ((importing)); then
    python3 examples/br200_results.py combined "$commit" "$out" "${recipes[@]}"
else
    python3 examples/br200_results.py reqon "$commit" "$out" "$acq" "${recipes[@]}"
fi
