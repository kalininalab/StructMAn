#!/bin/bash
# Builds smssp, the DSSP of xssp 3.0.7 with StructMAn's patch, in a throwaway conda environment.
#
#   build.sh [output path]      default: ./smssp
#
# The binary links boost dynamically and finds it through the rpath $ORIGIN/../lib, so it is meant
# for <env>/bin/smssp of an environment that has libboost of BOOST_VERSION (install.sh sees to that).
# conda is taken from CONDA_EXE, else from PATH.

BOOST_VERSION=1.84
XSSP_VERSION=3.0.7

# Stop script on errors
set -eo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
BIN_PATH=$(realpath -m "${1:-$(pwd)/smssp}")
CONDA=${CONDA_EXE:-conda}

if [ -e "$BIN_PATH" ]
then
    echo "$BIN_PATH already exists. Build aborted." >&2
    exit 1
fi

download() {
    if command -v curl >/dev/null; then
        curl -fsSL --retry 3 -o "$2" "$1"
    else
        wget -q -O "$2" "$1"
    fi
}

WORK_DIR=$(mktemp -d -t smssp-build.XXXXXX)
CONDA_ENV_DIR="$WORK_DIR"/env
trap 'rm -rf "$WORK_DIR"' EXIT

# The linker also searches LD_LIBRARY_PATH for the libraries that boost needs. A system folder in it (e.g. /usr/lib64,
# set for CUDA) makes it take the system librt instead of the one of the conda sysroot, which fails when the system
# glibc is newer (Fedora 45: undefined reference to __pointer_chk_guard@GLIBC_PRIVATE).
unset LD_LIBRARY_PATH

# Enable conda for this script
eval "$("$CONDA" shell.bash hook)"

conda create -p "$CONDA_ENV_DIR" -y -q --override-channels -c conda-forge \
    libboost-devel=="$BOOST_VERSION" meson ninja patch cxx-compiler pkg-config
conda activate "$CONDA_ENV_DIR"

BUILD_DIR="$WORK_DIR"/build
mkdir "$BUILD_DIR"
cd "$BUILD_DIR"

download https://github.com/cmbi/hssp/releases/download/"$XSSP_VERSION"/xssp-"$XSSP_VERSION".tar.gz xssp-"$XSSP_VERSION".tar.gz
tar xzf xssp-"$XSSP_VERSION".tar.gz

SOURCE_DIR="$BUILD_DIR"/xssp-"$XSSP_VERSION"

if [ ! -d "$SOURCE_DIR" ]
then
    echo "Could not create source directory!" >&2
    exit 1
fi

cp "$SCRIPT_DIR"/meson.build "$SOURCE_DIR"/meson.build

# Patch for StructMAn specific output (side chain accessibility).
patch -d "$SOURCE_DIR" -p 1 < "$SCRIPT_DIR"/smssp.patch

cd "$SOURCE_DIR"

export BOOST_ROOT="$CONDA_ENV_DIR"

meson setup build_dir --buildtype=release --prefix "$CONDA_ENV_DIR"
meson compile -C build_dir
meson install -C build_dir

conda deactivate
mkdir -p "$(dirname "$BIN_PATH")"
cp "$CONDA_ENV_DIR"/bin/smssp "$BIN_PATH"

echo "smssp has been built and copied to \"$BIN_PATH\""
