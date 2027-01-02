# shellcheck shell=bash disable=SC2034
# Build steps shared by the GROMACS installers.

GPU="CUDA"
SIMD=""
DOUBLE="OFF"
EXTRA_HELP="
GROMACS options:
  --gpu BACKEND      CUDA (default), OpenCL, SYCL, HIP, or OFF
  --simd LEVEL       GMX_SIMD, for example AVX2_256; default: this CPU.
                     Choose the lowest level among the nodes that will run it
  --double           double precision; needs --gpu OFF"

gromacs_option() {
    case "$1" in
        --gpu)
            GPU="${2:?--gpu needs a value}"
            [[ "$GPU" =~ ^(CUDA|OpenCL|SYCL|HIP|OFF)$ ]] ||
                fail "--gpu must be CUDA, OpenCL, SYCL, HIP, or OFF"
            ;;
        --simd) SIMD="${2:?--simd needs a value}" ;;
        --double)
            DOUBLE="ON"
            SHIFT=1
            ;;
        *) return 1 ;;
    esac
}

parse_option() {
    gromacs_option "$@"
}

gromacs_fetch() {
    [[ "$DOUBLE" == OFF || "$GPU" == OFF ]] || fail "--double needs --gpu OFF"
    [[ "$GPU" != CUDA ]] || need nvcc
    need cmake make
    fetch "https://ftp.gromacs.org/gromacs/gromacs-${VERSION}.tar.gz"
}

# Arguments: name of the installed binary, then CMake options.
gromacs_build() {
    local binary="$1" report simd_option=()
    shift
    [[ -z "$SIMD" ]] || simd_option=("-DGMX_SIMD=$SIMD")
    step "Configure" cmake -S "$SOURCE" -B "$WORK/build" \
        -DCMAKE_BUILD_TYPE=Release \
        -DGMX_OPENMP=ON \
        -DGMX_GPU="$GPU" \
        -DGMX_DOUBLE="$DOUBLE" \
        -DGMX_FFT_LIBRARY=fftw3 \
        "${simd_option[@]}" "$@" "${EXTRA[@]}" \
        -DCMAKE_INSTALL_PREFIX="$PREFIX"
    step "Compile" cmake --build "$WORK/build" --parallel "$JOBS"
    # The tests start more ranks than a job with one task has slots
    # (Open MPI 5 and 4).
    export PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
    export OMPI_MCA_rmaps_base_oversubscribe=1
    check_step "make check" cmake --build "$WORK/build" --parallel "$JOBS" --target check
    step "Install" cmake --install "$WORK/build"

    binary="$PREFIX/bin/$binary"
    report="$("$binary" --version 2> /dev/null)"
    expect "$report" "GROMACS version" "$VERSION"
    expect "$report" "GPU support" "$([[ "$GPU" == OFF ]] && echo disabled || echo "$GPU")"
    [[ -z "$SIMD" ]] || expect "$report" "SIMD instructions" "$SIMD"
    expect "$report" "Precision" "$([[ "$DOUBLE" == ON ]] && echo double || echo mixed)"
    verify_build "$binary" "$report"
    finish "binary: $binary" \
        "$(grep -E '^(GPU support|SIMD instructions|MPI library|Precision|FFT library)' <<< "$report")"
}

# An installer checks its own features here, from the binary and its report.
verify_build() {
    return 0
}

# A suffix such as -plumed_2.10.0 may follow the requested value.
expect() {
    local found
    found="$(sed -n "s/^$2:[[:space:]]*//p" <<< "$1" | head -n 1)"
    [[ "$found" == "$3" || "$found" == "$3-"* ]] || fail "Built $2 is '$found', requested '$3'"
}
