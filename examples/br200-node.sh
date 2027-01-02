# Resolve the external Node runtime for raw singles. Prepared coincidence
# imports and sealed replays have no Node dependency.
miphys_find_node() {
    if [[ -n ${MIPHYS_NODE:-} ]]; then return 0; fi
    if command -v node >/dev/null && node --version | grep -Eq '^v(1[89]|[2-9][0-9]|[1-9][0-9]{2,})\.'; then
        return 0
    fi
    # A previous WEBWORLD submission can leave its pinned Linux runtime in
    # this account's own scratch. Only use the known executable after hashing.
    local file sum
    for file in "/N/scratch/$(id -un)/MIPHYS/g4_run_runtime"/*/node-runtime; do
        [[ -f $file && -x $file && -O $file && ! -L $file ]] || continue
        sum=$(sha256sum -- "$file") || continue
        if [[ ${sum%% *} == b0179cdadfc31c5a3812bee66ccf6f06fc52d70df376ae6674368a637d8e3bd7 ]]; then
            export MIPHYS_NODE="$file"
            echo "Using verified Node runtime $file"
            return 0
        fi
    done
    echo 'Load Node.js 18+ or export MIPHYS_NODE=/absolute/path/to/node for singles sorting.' >&2
    return 1
}
