# shellcheck shell=bash
# Initialize bioenv runtime environment for both entrypoint.sh and login shells (/etc/profile.d/bioenv.sh).
# Safe to source multiple times; does not mutate caller shell options.

if [[ -z ${BIOENV_ENV_INITIALIZED:-} ]]; then
    _bioenv_quota=0
    _bioenv_period=0
    if [[ -r /sys/fs/cgroup/cpu.max ]]; then
        read -r _bioenv_quota _bioenv_period < /sys/fs/cgroup/cpu.max
    elif [[ -r /sys/fs/cgroup/cpu/cpu.cfs_quota_us && -r /sys/fs/cgroup/cpu/cpu.cfs_period_us ]]; then
        read -r _bioenv_quota < /sys/fs/cgroup/cpu/cpu.cfs_quota_us
        read -r _bioenv_period < /sys/fs/cgroup/cpu/cpu.cfs_period_us
    fi
    if [[ $_bioenv_quota =~ ^[1-9][0-9]*$ && $_bioenv_period =~ ^[1-9][0-9]*$ ]]; then
        _bioenv_threads=$(( (_bioenv_quota + _bioenv_period - 1) / _bioenv_period ))
    else
        _bioenv_threads=$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || printf '1\n')
    fi
    if [[ ! $_bioenv_threads =~ ^[1-9][0-9]*$ ]]; then
        _bioenv_threads=1
    fi

    for _bioenv_var in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS BLIS_NUM_THREADS; do
        if ! declare -p "$_bioenv_var" >/dev/null 2>&1; then
            export "$_bioenv_var=$_bioenv_threads"
        fi
    done

    export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp/.cache}"
    export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-$XDG_CACHE_HOME/numba}"
    export MPLCONFIGDIR="${MPLCONFIGDIR:-$XDG_CACHE_HOME/matplotlib}"
    export FONTCONFIG_CACHE="${FONTCONFIG_CACHE:-$XDG_CACHE_HOME/fontconfig}"
    export PIXI_CACHE_DIR="${PIXI_CACHE_DIR:-$XDG_CACHE_HOME/pixi}"
    export UV_CACHE_DIR="${UV_CACHE_DIR:-$XDG_CACHE_HOME/uv}"
    export NPM_CONFIG_CACHE="${NPM_CONFIG_CACHE:-$XDG_CACHE_HOME/npm}"
    mkdir -p "$XDG_CACHE_HOME" "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR" "$FONTCONFIG_CACHE" "$PIXI_CACHE_DIR" "$UV_CACHE_DIR" "$NPM_CONFIG_CACHE" 2>/dev/null || true

    if [[ ! -d ${HOME:-} || ! -w ${HOME:-} ]]; then
        export HOME=/tmp/home
        mkdir -p "$HOME" 2>/dev/null || true
    fi
    export NPM_CONFIG_PREFIX="${NPM_CONFIG_PREFIX:-$HOME/.npm-global}"
    export PNPM_HOME="${PNPM_HOME:-$HOME/.local/share/pnpm}"

    _bioenv_root=${BIOENV_ROOT:-/opt/bioenv}
    if [[ ${BIOENV_BENCHMARK_MODE:-0} == 1 ]]; then
        export R_LIBS_USER="$_bioenv_root/benchmark-r-library"
        export PYTHONNOUSERSITE=1
        unset PYTHONUSERBASE
        printf 'bioenv: task-local libraries disabled (benchmark mode)\n' >&2
    else
        _bioenv_task_lib=${BIOENV_TASK_LIB_DIR:-/tmp/.bioenv}
        if [[ -z ${BIOENV_TASK_LIB_DIR:-} && $PWD != / && -w $PWD ]]; then
            _bioenv_task_lib="$PWD/.bioenv"
        fi
        if ! mkdir -p "$_bioenv_task_lib/R" "$_bioenv_task_lib/python" 2>/dev/null ||
           [[ ! -w $_bioenv_task_lib/R || ! -w $_bioenv_task_lib/python ]]; then
            _bioenv_task_lib=/tmp/.bioenv
            mkdir -p "$_bioenv_task_lib/R" "$_bioenv_task_lib/python" 2>/dev/null || true
        fi
        # Let R expand %p and %v to keep the main and legacy R libraries separate.
        export R_LIBS_USER="$_bioenv_task_lib/R/%p/%v"
        for _bioenv_r_bin in "$_bioenv_root"/.pixi/envs/{bio,r-legacy,slim}/bin/Rscript; do
            if [[ -x $_bioenv_r_bin ]]; then
                _bioenv_r_lib=$("$_bioenv_r_bin" --vanilla -e 'cat(Sys.getenv("R_LIBS_USER"))' 2>/dev/null || true)
                if [[ -n $_bioenv_r_lib ]]; then
                    mkdir -p "$_bioenv_r_lib" 2>/dev/null || true
                fi
            fi
        done
        export PYTHONUSERBASE="$_bioenv_task_lib/python"
    fi

    if [[ -r $_bioenv_root/activate/bio.sh ]]; then
        # shellcheck disable=SC1091
        source "$_bioenv_root/activate/bio.sh"
    elif [[ -r $_bioenv_root/activate/slim.sh ]]; then
        # shellcheck disable=SC1091
        source "$_bioenv_root/activate/slim.sh"
    fi

    export BIOENV_ENV_INITIALIZED=1
    unset _bioenv_quota _bioenv_period _bioenv_threads _bioenv_var _bioenv_root _bioenv_task_lib _bioenv_r_bin _bioenv_r_lib
fi
