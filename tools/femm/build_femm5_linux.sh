#!/usr/bin/env bash
# ======================================================================
#  build_femm5_linux.sh - build FEMM 5.0 from its sources on Linux, for pyleecan
#
#  FEMM 5.0 (https://github.com/dcm3c/femm-qt) has no Linux package yet. This
#  script downloads a release, builds it with the script of FEMM (linux_build.sh)
#  and copies the programs to a folder where pyleecan finds them:
#  ~/.local/opt/femm-qt, as the installer of FEMM does (no FEMM_DIR needed).
#
#  Usage:  bash tools/femm/build_femm5_linux.sh [options]
#
#    --deps           install the build tools first (apt, with sudo)
#    --gui            also install Qt 6 with --deps, to build the window of FEMM
#                     (femm_gui); without Qt only femm_headless is built, which is
#                     all pyleecan needs
#    --version TAG    release of FEMM (default: below)
#    --prefix DIR     folder of the programs (default: ~/.local/opt/femm-qt)
#    --source DIR     folder of the sources (default: ~/.cache/pyleecan/femm-qt-TAG),
#                     kept: a second run only builds what changed
#    --clean          build from scratch
#
#  Then: PYLEECAN_FEMM=5.0 uv run pytest -m femm
# ======================================================================
set -euo pipefail

VERSION="v5.0.20261112"  # Release tried with pyleecan (Windows, 2026-12-01)
REPOSITORY="https://github.com/dcm3c/femm-qt.git"
PREFIX="$HOME/.local/opt/femm-qt"
SOURCE=""
DEPS=0
GUI=0
CLEAN=""

usage() {
    sed -n '2,24p' "$0" | sed 's/^#  \{0,1\}//'
}

while [ $# -gt 0 ]; do
    case "$1" in
        --deps) DEPS=1 ;;
        --gui) GUI=1 ;;
        --clean) CLEAN="clean" ;;
        --version) VERSION="$2"; shift ;;
        --prefix) PREFIX="$2"; shift ;;
        --source) SOURCE="$2"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
    shift
done
SOURCE="${SOURCE:-$HOME/.cache/pyleecan/femm-qt-$VERSION}"

if [ "$(uname -s)" != "Linux" ]; then
    echo "This script is for Linux. macOS: macos_build.sh of FEMM; Windows: installer of FEMM." >&2
    exit 1
fi
if [ "$(id -u)" = "0" ]; then
    # FEMM is installed for one user (its own choice, packaging/unix_install.sh)
    echo "Run it as the user of pyleecan, not as root (sudo is asked for --deps only)." >&2
    exit 1
fi

# ---- Build tools -------------------------------------------------------
if [ "$DEPS" = "1" ]; then
    if ! command -v apt-get >/dev/null; then
        echo "--deps needs apt-get. Install git, g++, cmake and ninja yourself." >&2
        exit 1
    fi
    packages="git build-essential cmake ninja-build"
    if [ "$GUI" = "1" ]; then
        packages="$packages qt6-base-dev qt6-svg-dev libgl1-mesa-dev"
    fi
    sudo apt-get update
    # shellcheck disable=SC2086
    sudo apt-get install -y $packages
fi
missing=""
for tool in git cmake ninja g++; do
    command -v "$tool" >/dev/null || missing="$missing $tool"
done
if [ -n "$missing" ]; then
    echo "Missing:$missing. Install them (or run again with --deps)." >&2
    exit 1
fi

# ---- Sources -----------------------------------------------------------
if [ ! -d "$SOURCE/.git" ]; then
    echo "Downloading FEMM $VERSION into $SOURCE"
    mkdir -p "$(dirname "$SOURCE")"
    git clone --depth 1 --branch "$VERSION" "$REPOSITORY" "$SOURCE"
fi

# ---- Build -------------------------------------------------------------
# linux_build.sh of FEMM: cmake + ninja into build/, then the material
# libraries, the manual and the Lua client copied into build/bin. Without Qt
# 6, cmake builds femm_headless only ("building headless only").
bash "$SOURCE/linux_build.sh" $CLEAN

BIN="$SOURCE/build/bin"
for needed in femm_headless fkn belasolv hsolv csolv; do
    if [ ! -e "$BIN/$needed" ]; then
        echo "$BIN/$needed is missing: the build is incomplete." >&2
        exit 1
    fi
done

# ---- Install -----------------------------------------------------------
# All of bin/: FEMM finds its solvers, materials and scripts next to the
# program (exeDir() of FEMM), so the folder is copied as it is.
echo "Copying the programs into $PREFIX"
rm -rf "$PREFIX"
mkdir -p "$PREFIX"
cp -R "$BIN/." "$PREFIX/"

# ---- Check -------------------------------------------------------------
"$PREFIX/femm_headless" --version || {
    echo "femm_headless does not start." >&2
    exit 1
}

echo
echo "FEMM $VERSION is in $PREFIX: pyleecan finds it there."
if [ "$PREFIX" != "$HOME/.local/opt/femm-qt" ]; then
    echo "Other folder: set FEMM_DIR before running pyleecan:"
    echo "  export FEMM_DIR=\"$PREFIX\""
fi
