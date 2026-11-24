#!/usr/bin/env bash
# StructMAn installer.
#
# Sets up a conda environment with StructMAn and its tools (MMseqs2, foldseek with LoLalign, smssp,
# optionally MODELLER), writes the config, creates the database (a local SQLite file, or one on a
# MySQL server) and downloads the search data from the StructMAn data release on Zenodo. Structures
# are downloaded at runtime, so no local PDB or AlphaFold DB is needed.
#
# Needs: Linux (x86_64 or aarch64), bash, curl or wget, tar, gzip. conda is used if found, else
# Miniforge is installed. Run ./install.sh -h for the options.

set -Eeuo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PYTHON_VERSION=3.12
MMSEQS_VERSION=15.6f452
# smssp links this boost version dynamically (build_smssp/build.sh).
BOOST_VERSION=1.84
MINIFORGE_URL=https://github.com/conda-forge/miniforge/releases/latest/download
# LoLalign is only in foldseek's master builds; the releases stop at 10-941cd33.
FOLDSEEK_URL=https://mmseqs.com/foldseek

env_name=structman
storage_folder=""
local_db_folder=""
modeller_key=${KEY_MODELLER:-}
db_server=""
db_user=""
db_password=""
config_template=""
data_release_url=${STRUCTMAN_DATA_RELEASE_URL:-}
miniforge_prefix="$HOME/miniforge3"
fetch_data=true
fetch_foldseek=false
fetch_afdb=false
build_index=false
assume_yes=false
verbose=false

usage() {
    cat <<EOF
Usage: $0 [options]

  -e NAME|PATH   conda environment name, or a path for a prefix environment (default: structman)
  -s DIR         storage folder: search DBs, structure cache, tmp folder and the local database
                 (default: <environment>/share/structman)
  -f DIR         folder of the local SQLite database (default: the storage folder)
  -m KEY         MODELLER licence key: installs MODELLER for homology models (optional)
  -c HOST        MySQL server instead of a local SQLite database, with
  -d USER        the database account and
  -p PASSWORD    its password
  -F             also download the foldseek DB of the PDB, for the hit expansion (~1.7 GB, 2.5 GB on disk)
  -A             also download the AlphaFold DB search database, homologous AlphaFold models (~250 MB)
  -I             also build the MMseqs2 indexes: faster searches, 1.75 GB more disk for the PDB
  -N             no data download (the search data is then installed at the first run)
  -u URL|DIR     data release to download from (default: the Zenodo record of the package)
  -t FILE        config template (default: the one next to this script)
  -b DIR         where to install Miniforge if no conda is found (default: ~/miniforge3)
  -y             do not ask before installing Miniforge
  -v             show the output of every step
  -h             this help
EOF
}

while getopts "e:s:f:m:c:d:p:t:u:b:FAINyvh" flag; do
    case "$flag" in
        e) env_name=$OPTARG;;
        s) storage_folder=$OPTARG;;
        f) local_db_folder=$OPTARG;;
        m) modeller_key=$OPTARG;;
        c) db_server=$OPTARG;;
        d) db_user=$OPTARG;;
        p) db_password=$OPTARG;;
        t) config_template=$OPTARG;;
        u) data_release_url=$OPTARG;;
        b) miniforge_prefix=$OPTARG;;
        F) fetch_foldseek=true;;
        A) fetch_afdb=true;;
        I) build_index=true;;
        N) fetch_data=false;;
        y) assume_yes=true;;
        v) verbose=true;;
        h) usage; exit 0;;
        *) usage >&2; exit 2;;
    esac
done

# --- output ----------------------------------------------------------------------------------

log_file=${STRUCTMAN_INSTALL_LOG:-$PWD/structman_install_$(date +%Y%m%d_%H%M%S).log}
if ! touch "$log_file" 2>/dev/null; then
    log_file=$(mktemp -t structman_install.XXXXXX.log)
fi
work_dir=$(mktemp -d -t structman_install.XXXXXX)
trap 'rm -rf "$work_dir"' EXIT

step() {
    echo "==> $*"
    echo "==> $*" >>"$log_file"
}

note() {
    echo "    $*"
    echo "    $*" >>"$log_file"
}

# Run a command with its output in the log (and on the screen with -v).
run() {
    echo "+ $*" >>"$log_file"
    if $verbose; then
        "$@" 2>&1 | tee -a "$log_file"
        return "${PIPESTATUS[0]}"
    fi
    "$@" >>"$log_file" 2>&1
}

die() {
    echo "ERROR: $*" >&2
    echo "ERROR: $*" >>"$log_file"
    if ! $verbose; then
        echo "--- last lines of $log_file ---" >&2
        tail -n 30 "$log_file" >&2
    fi
    echo "The full log is $log_file" >&2
    exit 1
}

trap 'die "unexpected failure in line $LINENO: $BASH_COMMAND"' ERR

download() {
    if command -v curl >/dev/null; then
        run curl -fsSL --retry 3 -o "$2" "$1"
    else
        run wget -q -O "$2" "$1"
    fi
}

# --- checks ----------------------------------------------------------------------------------

step "Checking the system (log: $log_file)"
[ "$(uname -s)" = Linux ] || die "StructMAn installs on Linux only (this is $(uname -s))"
arch=$(uname -m)
case "$arch" in
    x86_64|aarch64) ;;
    *) die "unsupported CPU architecture $arch (x86_64 and aarch64 are supported)";;
esac
command -v curl >/dev/null || command -v wget >/dev/null || die "neither curl nor wget is installed"
for tool in tar gzip; do
    command -v "$tool" >/dev/null || die "$tool is not installed"
done
if [ -n "$db_user$db_server" ] && [ -z "$db_user" ]; then
    die "a MySQL server needs the database account (-d USER -p PASSWORD)"
fi

# --- conda -----------------------------------------------------------------------------------

find_conda() {
    if [ -n "${CONDA_EXE:-}" ] && [ -x "$CONDA_EXE" ]; then
        echo "$CONDA_EXE"
        return
    fi
    if command -v conda >/dev/null && [ -x "$(command -v conda)" ]; then
        command -v conda
        return
    fi
    local prefix
    for prefix in "$miniforge_prefix" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3" /opt/conda; do
        if [ -x "$prefix/bin/conda" ]; then
            echo "$prefix/bin/conda"
            return
        fi
    done
}

step "Looking for conda"
conda_bin=$(find_conda)
if [ -z "$conda_bin" ]; then
    if ! $assume_yes && [ -t 0 ]; then
        read -r -p "    No conda found. Install Miniforge into $miniforge_prefix? [Y/n] " answer
        case "$answer" in
            [nN]*) die "conda is needed; install Miniforge or Miniconda, or rerun with -b DIR";;
        esac
    fi
    [ -e "$miniforge_prefix" ] && die "$miniforge_prefix exists but holds no conda; choose another folder with -b"
    step "Installing Miniforge into $miniforge_prefix"
    download "$MINIFORGE_URL/Miniforge3-Linux-$arch.sh" "$work_dir/miniforge.sh"
    run bash "$work_dir/miniforge.sh" -b -p "$miniforge_prefix" || die "the Miniforge installation failed"
    conda_bin="$miniforge_prefix/bin/conda"
fi
export CONDA_EXE=$conda_bin
note "conda: $conda_bin ($("$conda_bin" --version 2>/dev/null))"

# Only conda-forge and bioconda: no defaults channel and so no terms of service to accept.
CHANNELS=(--override-channels -c conda-forge -c bioconda --strict-channel-priority)

if [[ "$env_name" == */* ]]; then
    env_path=$(realpath -m "$env_name")
    env_arg=(-p "$env_path")
else
    env_arg=(-n "$env_name")
    env_path=$("$conda_bin" env list | awk -v name="$env_name" '$1 == name {print $NF}')
fi

conda_packages=(
    "python=$PYTHON_VERSION" pip "mmseqs2=$MMSEQS_VERSION" "libboost=$BOOST_VERSION"
    openbabel pymol-open-source pycairo sqlite gawk
)

if [ -n "$env_path" ] && [ -x "$env_path/bin/python" ]; then
    step "Updating the conda environment $env_path"
    run "$conda_bin" install -y "${env_arg[@]}" "${CHANNELS[@]}" "${conda_packages[@]}" \
        || die "conda could not install the packages into $env_path"
else
    step "Creating the conda environment $env_name (this takes a few minutes)"
    run "$conda_bin" create -y "${env_arg[@]}" "${CHANNELS[@]}" "${conda_packages[@]}" \
        || die "conda could not create the environment $env_name"
    if [ -z "${env_path:-}" ] || [ ! -x "$env_path/bin/python" ]; then
        env_path=$("$conda_bin" env list | awk -v name="$env_name" '$1 == name {print $NF}')
    fi
fi
[ -x "$env_path/bin/python" ] || die "no python in the environment $env_path"
note "environment: $env_path"

# wkhtmltopdf (PDF gene reports) is not built for every platform.
run "$conda_bin" install -y "${env_arg[@]}" "${CHANNELS[@]}" wkhtmltopdf || note "wkhtmltopdf not available, no PDF reports"

# Everything below runs the environment's programs without activating it.
export PATH="$env_path/bin:$PATH"
PY="$env_path/bin/python"

# --- StructMAn -------------------------------------------------------------------------------

step "Installing StructMAn"
run "$PY" -m pip install --upgrade "$SCRIPT_DIR" || die "pip could not install StructMAn"
# -I: from the source folder, a plain -c would import the source copy instead of the installed one.
package_dir=$("$PY" -I -c 'import os, structman; print(os.path.dirname(structman.__file__))')
note "$("$PY" -I -c 'from structman import _version; print("StructMAn", _version.__version__)')"

# --- tools -----------------------------------------------------------------------------------

if [ -x "$env_path/bin/smssp" ]; then
    note "smssp is installed"
else
    step "Building smssp (DSSP for StructMAn)"
    run bash "$SCRIPT_DIR/build_smssp/build.sh" "$env_path/bin/smssp" || die "the smssp build failed"
fi
run "$env_path/bin/smssp" --version || die "smssp does not run"

if [ -n "$config_template" ]; then
    template=$config_template
elif [ -f "$SCRIPT_DIR/public_config_template.txt" ]; then
    template="$SCRIPT_DIR/public_config_template.txt"
else
    template="$SCRIPT_DIR/config_template.txt"
fi
[ -f "$template" ] || die "config template $template not found"
template_foldseek=$(sed -n 's/^foldseek_path *= *//p' "$template" | tail -n 1)

foldseek_bin=""
if [[ "$template_foldseek" == /* ]] && [ -x "$template_foldseek" ]; then
    foldseek_bin=$template_foldseek
    note "foldseek of the config template: $foldseek_bin"
else
    step "Installing foldseek (nightly build, for LoLalign)"
    case "$arch" in
        aarch64) build=arm64;;
        *) if grep -q avx2 /proc/cpuinfo; then build=avx2; else build=sse2; fi;;
    esac
    if download "$FOLDSEEK_URL/foldseek-linux-$build.tar.gz" "$work_dir/foldseek.tar.gz" \
            && run tar -xzf "$work_dir/foldseek.tar.gz" -C "$work_dir"; then
        rm -rf "$env_path/opt/foldseek"
        mkdir -p "$env_path/opt"
        mv "$work_dir/foldseek" "$env_path/opt/foldseek"
        foldseek_bin="$env_path/opt/foldseek/bin/foldseek"
    fi
    if [ -n "$foldseek_bin" ] && "$foldseek_bin" lolalign -h 2>&1 | grep -qi lolalign; then
        note "foldseek $("$foldseek_bin" version 2>/dev/null)"
    else
        note "WARNING: no foldseek with LoLalign; StructMAn uses the sequence alignment (alignment_method=nw)"
        foldseek_bin=""
    fi
fi

if [ -n "$modeller_key" ]; then
    step "Installing MODELLER"
    # The salilab package writes the key given in KEY_MODELLER into its config.
    if KEY_MODELLER=$modeller_key run "$conda_bin" install -y "${env_arg[@]}" --override-channels -c salilab -c conda-forge modeller; then
        "$env_path/bin/structman" set_m_key "$modeller_key" >>"$log_file" 2>&1 || true
        "$PY" -c 'import modeller' >>"$log_file" 2>&1 || note "WARNING: MODELLER does not import, check the licence key"
    else
        note "WARNING: MODELLER could not be installed, there will be no homology models"
    fi
fi

# --- config ----------------------------------------------------------------------------------

[ -n "$storage_folder" ] || storage_folder="$env_path/share/structman"
storage_folder=$(realpath -m "$storage_folder")
[ -n "$local_db_folder" ] || local_db_folder=$storage_folder
local_db_folder=$(realpath -m "$local_db_folder")
mkdir -p "$storage_folder/tmp" "$storage_folder/blast_db" "$storage_folder/structure_cache" "$local_db_folder"

config_path="$package_dir/structman_config.txt"
step "Writing the config $config_path"
if [ -f "$config_path" ]; then
    note "keeping the existing config, filling its empty keys"
else
    cp "$template" "$config_path"
fi

# set_config FILE always|empty KEY VALUE ...: 'empty' fills a key only when it has no value (or the
# bare default program name), so a template's own settings stay; comments are kept.
set_config() {
    "$PY" - "$@" <<'PYTHON'
import re, sys
path, mode, pairs = sys.argv[1], sys.argv[2], sys.argv[3:]
defaults = {'mmseqs2_path': 'mmseqs', 'foldseek_path': 'foldseek'}
with open(path) as f:
    lines = f.read().splitlines()
for key, value in zip(pairs[0::2], pairs[1::2]):
    pattern = re.compile(rf'^\s*{re.escape(key)}\s*=(.*)$')
    found = False
    for i, line in enumerate(lines):
        match = pattern.match(line)
        if match is None:
            continue
        found = True
        current = match.group(1).strip()
        if mode == 'always' or current in ('', defaults.get(key)):
            lines[i] = f'{key}={value}'
    if not found:
        lines.append(f'{key}={value}')
with open(path, 'w') as f:
    f.write('\n'.join(lines) + '\n')
PYTHON
}

set_config "$config_path" empty \
    mmseqs_tmp_folder "$storage_folder/tmp" \
    mmseqs2_db_path "$storage_folder/blast_db/pdb_assemblies_mmseqs2_search_db" \
    structure_cache_path "$storage_folder/structure_cache" \
    mmseqs2_path "$env_path/bin/mmseqs" \
    dssp_path "$env_path/bin/smssp"
if [ -n "$foldseek_bin" ]; then
    set_config "$config_path" empty foldseek_path "$foldseek_bin"
else
    set_config "$config_path" always alignment_method nw
fi
[ -z "$data_release_url" ] || set_config "$config_path" always data_release_url "$data_release_url"

if [ -n "$db_user" ]; then
    set_config "$config_path" always db_user_name "$db_user" db_password "$db_password"
    set_config "$config_path" empty db_name "${db_user}_main_db"
    [ -z "$db_server" ] || set_config "$config_path" always db_address "$db_server"
    db_address=$(sed -n 's/^db_address *= *//p' "$config_path" | tail -n 1)
    [ -n "$db_address" ] && [ "$db_address" != "-" ] || die "a MySQL database needs the server (-c HOST)"
else
    set_config "$config_path" always db_address - local_db_path "$local_db_folder/local_structman_database.db"
fi

# --- database and data -----------------------------------------------------------------------

structman=("$env_path/bin/structman")
if [ -n "$db_user" ]; then
    step "Creating the database on $db_address"
    run "${structman[@]}" database create -c "$config_path" || die "the database could not be created"
elif [ -f "$local_db_folder/local_structman_database.db" ]; then
    note "keeping the local database $local_db_folder/local_structman_database.db"
else
    step "Creating the local database $local_db_folder/local_structman_database.db"
    run "${structman[@]}" database create -c "$config_path" || die "the local database could not be created"
fi

if $fetch_data; then
    parts=(fetch_data)
    $fetch_foldseek && parts+=(pdb_foldseek)
    $fetch_afdb && parts+=(afdb)
    $build_index && parts+=(index)
    step "Downloading the search data (${parts[*]})"
    run "${structman[@]}" update "${parts[@]}" -c "$config_path" || die "the search data could not be installed"
fi

trap - ERR
echo
echo "StructMAn is installed."
echo "    environment:  $env_path"
echo "    config:       $config_path"
echo "    data:         $storage_folder"
echo "Activate the environment before using it:"
if [ "${env_arg[0]}" = -p ]; then
    echo "    conda activate $env_path"
else
    echo "    conda activate $env_name"
fi
echo "and try it with: structman -i P04637 --mode fast"
