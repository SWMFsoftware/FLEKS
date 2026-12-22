#!/usr/bin/env bash
# Build and install AMReX on demand during 'make'.
# The desired dimension and backend are read from the AMREX/InstallDir symlink
# target (InstallDir2D, InstallDir3D, InstallDir*D_omp, InstallDir*D_cuda),
# and compiler/debug/CUDA settings are passed from Makefile.conf.

set -euo pipefail

AMREX_DIR="${AMREX_DIR:-util/AMREX}"
FORTRAN_COMPILER="${FORTRAN_COMPILER:-}"
C_COMPILER="${C_COMPILER:-}"
LINK_F90="${LINK_F90:-}"
OPENMPFLAG="${OPENMPFLAG:-}"
AMREX_DEBUG="${AMREX_DEBUG:-no}"
CUDA_ARCH="${CUDA_ARCH:-}"
MAKE_CMD="${MAKE_CMD:-make}"

if [ ! -d "$AMREX_DIR" ]; then
    echo "Error: AMReX directory '$AMREX_DIR' does not exist. Run './Config.pl -install' first." >&2
    exit 1
fi

# Determine target InstallDir<N>D[_omp|_cuda] from InstallDir symlink.
if [ -L "$AMREX_DIR/InstallDir" ]; then
    TARGET_DIR="$(readlink "$AMREX_DIR/InstallDir")"
    TARGET_DIR="${TARGET_DIR#./}"
    TARGET_DIR="${TARGET_DIR%/}"
elif [ -d "$AMREX_DIR/InstallDir" ] && \
     [ -f "$AMREX_DIR/InstallDir/lib/libamrex.a" ] && \
     [ -f "$AMREX_DIR/InstallDir/include/AMReX_Config.H" ]; then
    # Real directory already containing a complete install (e.g. from cache).
    exit 0
else
    if [ "$C_COMPILER" = "nvcc" ]; then
        TARGET_DIR="InstallDir3D_cuda"
    elif [ -n "$OPENMPFLAG" ]; then
        TARGET_DIR="InstallDir3D_omp"
    else
        TARGET_DIR="InstallDir3D"
    fi
    (cd "$AMREX_DIR" && rm -f InstallDir && ln -s "$TARGET_DIR" InstallDir)
fi

case "$TARGET_DIR" in
    InstallDir2D*) DIM=2 ;;
    InstallDir3D*) DIM=3 ;;
    *)
        echo "Error: unrecognized AMReX InstallDir target '$TARGET_DIR'." >&2
        exit 1
        ;;
esac

case "$TARGET_DIR" in
    *_cuda) BACKEND="cuda" ;;
    *_omp)  BACKEND="omp"  ;;
    *)      BACKEND="cpu"  ;;
esac

# Check if the requested AMReX installation is already complete and matches.
LIB_FILE="$AMREX_DIR/$TARGET_DIR/lib/libamrex.a"
CFG_FILE="$AMREX_DIR/$TARGET_DIR/include/AMReX_Config.H"
NEED_BUILD=0

if [ ! -f "$LIB_FILE" ] || [ ! -f "$CFG_FILE" ]; then
    NEED_BUILD=1
elif ! grep -qE '^#define[[:space:]]+BL_NO_FORT[[:space:]]+1' "$CFG_FILE"; then
    NEED_BUILD=1
elif [ "$BACKEND" = "omp" ]; then
    if ! grep -qE '^#define[[:space:]]+AMREX_USE_OMP[[:space:]]+1' "$CFG_FILE"; then
        NEED_BUILD=1
    fi
elif [ "$BACKEND" = "cuda" ]; then
    if ! grep -qE '^#define[[:space:]]+AMREX_USE_CUDA[[:space:]]+1' "$CFG_FILE"; then
        NEED_BUILD=1
    elif [ -n "$CUDA_ARCH" ]; then
        REQ_ARCH="$(echo "$CUDA_ARCH" | tr ',' ' ' | xargs)"
        PC_FILE="$AMREX_DIR/$TARGET_DIR/lib/pkgconfig/amrex.pc"
        LIB_ARCH=""
        if [ -f "$PC_FILE" ]; then
            LIB_ARCH="$(grep -oE 'arch=compute_[0-9]+' "$PC_FILE" | sed 's/arch=compute_//' | tr '\n' ' ' | xargs || true)"
        fi
        if [ -z "$LIB_ARCH" ] || [ "$LIB_ARCH" != "$REQ_ARCH" ]; then
            NEED_BUILD=1
        fi
    fi
fi

if [ "$NEED_BUILD" -eq 0 ]; then
    exit 0
fi

# Choose AMReX COMP matching share/Scripts/Config.pl conventions.
AMREX_COMP="gnu"
MPICXX_SHOW="$(mpicxx -show 2>/dev/null || true)"

case "$FORTRAN_COMPILER" in
    ifx|mpiifx)
        AMREX_COMP="intel-llvm"
        ;;
    ifort|mpiifort)
        AMREX_COMP="intel-classic"
        ;;
    nagfor)
        AMREX_COMP="nag"
        ;;
    pgf90|nvfortran)
        AMREX_COMP="pgi"
        ;;
    gfortran|"")
        if echo "$MPICXX_SHOW" | grep -q "clang"; then
            AMREX_COMP="llvm"
        else
            AMREX_COMP="gnu"
        fi
        ;;
esac

if echo "$LINK_F90" | grep -qE 'mpiifort|mpif90'; then
    if $LINK_F90 -show 2>/dev/null | grep -q "ifx"; then
        AMREX_COMP="intel-llvm"
    fi
fi

if [ "$C_COMPILER" = "clang" ]; then
    AMREX_COMP="llvm"
fi

CONF_EXTRA=()
MAKE_EXTRA=()

if [ "$BACKEND" = "cuda" ]; then
    ARCH_RAW="$CUDA_ARCH"
    if [ -z "$ARCH_RAW" ]; then
        ARCH_RAW="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -dc '0-9' || true)"
    fi
    if [ -z "$ARCH_RAW" ]; then
        ARCH_RAW="80"
    fi
    ARCH_LIST="$(echo "$ARCH_RAW" | tr ',' ' ' | xargs)"

    if echo "$MPICXX_SHOW" | grep -qE 'nvc\+\+|pgc\+\+'; then
        AMREX_COMP="pgi"
        export NVCC_HOST_COMP="pgi"
    fi

    CONF_EXTRA+=(--with-omp no --with-cuda yes --cuda-arch "$ARCH_LIST")
    MAKE_EXTRA+=(USE_CUDA_FAST_MATH=FALSE NVCC_CCBIN=mpicxx)
    echo "--- Building CUDA AMReX (${DIM}D, sm_${ARCH_RAW}) in $AMREX_DIR/$TARGET_DIR ---"
elif [ "$BACKEND" = "omp" ]; then
    CONF_EXTRA+=(--with-omp yes --with-cuda no)
    echo "--- Building OpenMP AMReX (${DIM}D) in $AMREX_DIR/$TARGET_DIR ---"
else
    CONF_EXTRA+=(--with-omp no --with-cuda no)
    echo "--- Building CPU AMReX (${DIM}D) in $AMREX_DIR/$TARGET_DIR ---"
fi

cd "$AMREX_DIR"
rm -rf "$TARGET_DIR"
./configure \
    --prefix "$TARGET_DIR" \
    --comp "$AMREX_COMP" \
    --with-fortran no \
    --enable-fortran-api no \
    --debug "$AMREX_DEBUG" \
    --enable-tiny-profile yes \
    --dim "$DIM" \
    --allow-different-compiler yes \
    "${CONF_EXTRA[@]}"

$MAKE_CMD clean
if [ "${#MAKE_EXTRA[@]}" -gt 0 ]; then
    $MAKE_CMD "${MAKE_EXTRA[@]}"
    $MAKE_CMD install "${MAKE_EXTRA[@]}"
else
    $MAKE_CMD
    $MAKE_CMD install
fi

rm -f InstallDir
ln -s "$TARGET_DIR" InstallDir
