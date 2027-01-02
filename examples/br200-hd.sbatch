#!/bin/bash
#SBATCH --job-name=hd_inline
#SBATCH --partition=general
#SBATCH --nodes=16
#SBATCH --ntasks-per-node=48
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=240G
#SBATCH --time=08:00:00
#SBATCH --output=hd-%j.log
# Supply an experiment ZIP or a directory of scanner, source and scene files.
# For HM append --listmode FILE or --geant4-project DIR with an explicit
# --build-geant4 or --geant4-executable FILE. Only build projects you trust.
set -eo pipefail
umask 077
if [[ $1 == --check ]]; then
    check=1
    shift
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
    echo 'Use bash examples/br200-hd.sbatch --check FILE.zip or sbatch -A ACCOUNT examples/br200-hd.sbatch FILE.zip' >&2
    exit 2
fi
fail() { echo "$*" >&2; exit 2; }
[[ -f acquisition.py && ( -f $1 || -d $1 ) ]] || fail 'From the Engine checkout supply an experiment ZIP or input directory.'
bundle=$1
shift
options=()
recipes=()
project=
build=0
settings=
exe=
raw=
prepared=
while (( $# )); do
    case "$1" in
        --build-geant4)
            build=1
            shift
            continue ;;
        --support-background-cm-inv|--listmode|--prepared|--geant4-project|--geant4-executable|--acquisition-settings|--recon)
            [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "Missing value for $1" ;;
        *) fail "Unknown acquisition option $1" ;;
    esac
    case "$1" in
        --acquisition-settings) settings=$2 ;;
        --recon) recipes+=("$2") ;;
        *)
            case "$1" in
                --geant4-project) project=$2 ;;
                --geant4-executable) exe=$2 ;;
                --listmode) raw=$2 ;;
                --prepared) prepared=$2 ;;
            esac
            options+=("$1" "$2") ;;
    esac
    shift 2
done
if ((build)); then
    [[ -d $project && ! $exe && ! $raw ]] || fail 'Use --build-geant4 only with one trusted --geant4-project DIR.'
elif [[ -n $project && -z $exe ]]; then
    fail 'Supply --geant4-executable FILE or explicitly request --build-geant4 for a trusted project.'
fi
module load python
module load cray-mpich-ucx/8.1.32
unset PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
git diff --quiet HEAD -- || { echo 'Tracked files changed. Use a clean checkout.' >&2; exit 1; }
commit=$(git rev-parse HEAD)
echo "Engine commit $commit"
if (( ! check )) && [[ -n ${MIPHYS_SUBMITTED_COMMIT:-} && $MIPHYS_SUBMITTED_COMMIT != "$commit" ]]; then
    fail 'Engine checkout changed after submission. Use the original checkout.'
fi
python3 -V
if ((check)); then
    work=$(mktemp -d)
    trap 'rm -rf -- "$work"' EXIT
    python3 build.py --verify
else
    mkdir -p runs
    work=$PWD/runs/$SLURM_JOB_ID
    mkdir "$work"
    echo "Saving results under $work"
fi
if [[ -d $bundle ]]; then
    f=$(realpath -- "$bundle")
else
    f=$work/inputs
    python3 -m miphys.bundle "$bundle" "$f"
fi
if (( ! ${#recipes[@]} )); then
    shopt -s nullglob
    recipes=("$f"/recon-[0-9][0-9].json)
fi
if [[ -n $project || ( -n $raw && -z $prepared ) ]]; then
    source examples/br200-node.sh
    miphys_find_node
fi
args=(--nodes "$nodes" --ranks-per-node "$per" --memory-gib "$memory" --strategy onfly
      --scanner "$f/scanner.json" --scene "$f/scene.json" --source "$f/source.json"
      --settings "${settings:-$f/acquisition.json}" --output "$work/acq" "${options[@]}")
for recipe in "${recipes[@]}"; do args+=(--recon "$recipe"); done
if ((check || build)); then
    python3 acquisition.py --check "${args[@]}"
fi
if ((build)); then
    source examples/br200-geant4.sh
    if ((check)); then
        miphys_check_geant4 "$project"
    else
        miphys_build_geant4 "$project" "$work/geant4-build"
        args+=(--geant4-executable "$MIPHYS_G4_EXECUTABLE")
    fi
fi
if ((check)); then exit 0; fi
printf '%s\n' "$f/scanner.json" > "$work/scanner-path.txt"
MPI_CC=cc CXX=g++ python3 build.py
srun --mpi=cray_shasta -N"$nodes" -n"$((nodes*per))" -c1 --ntasks-per-node="$per" \
    --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 \
    python3 -u acquisition.py --mpi "${args[@]}"
python3 examples/br200_results.py combined "$commit" "$work/acq" "${recipes[@]}"
