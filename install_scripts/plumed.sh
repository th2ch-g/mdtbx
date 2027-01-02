#!/usr/bin/env bash
NAME="PLUMED"
VERSION="2.10.0"
SHA256="a47791bb0178599743be55416679820bdf0afe7be565644ae98fc23749dee945" # pragma: allowlist secret
SUMMARY="PLUMED library and command, with MPI."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
begin
need make mpicc mpic++
fetch "https://github.com/plumed/plumed2/releases/download/v${VERSION}/plumed-src-${VERSION}.tgz"
cd "$SOURCE" || exit
step "Configure" ./configure --prefix="$PREFIX" CC=mpicc CXX=mpic++ "${EXTRA[@]}"
step "Compile" make -j "$JOBS"
step "Install" make install
# The modulefile sets this for later use.
export LD_LIBRARY_PATH="$PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
# This archive has no regression tests; compare with a distance known exactly.
printf '2\n0 0 0\nX 0 0 0\nX 3 4 0\n' > "$WORK/two.xyz"
printf 'd: DISTANCE ATOMS=1,2\nPRINT ARG=d FILE=%s FMT=%%.6f\n' "$WORK/COLVAR" > "$WORK/two.dat"
step "Measure a known distance" "$PREFIX/bin/plumed" --no-mpi driver \
    --plumed "$WORK/two.dat" --ixyz "$WORK/two.xyz" --length-units A
distance="$(awk '!/^#/ {print $2}' "$WORK/COLVAR")"
[[ "$distance" == 0.500000 ]] || fail "PLUMED measured $distance nm instead of 0.5"
CHECKS+=("known distance: passed")
reports "$VERSION" "$PREFIX/bin/plumed" --no-mpi info --long-version
"$PREFIX/bin/plumed" --no-mpi config has mpi > /dev/null || fail "Built without MPI"
finish "binary: $PREFIX/bin/plumed" "modulefile: $PREFIX/lib/plumed/modulefile"
