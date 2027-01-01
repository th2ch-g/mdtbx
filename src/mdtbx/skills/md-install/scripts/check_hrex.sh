#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
gmx="$(command -v "${1:?Usage: check_hrex.sh GMX_MPI [MPI_LAUNCHER ...]}")"
shift
[[ "$gmx" == /* ]] || gmx="$PWD/$gmx"
if (($# == 0)); then set -- mpirun -np 2; fi
tmp="$(mktemp -d "$PWD/.mdtbx-hrex.XXXXXXXX")"
trap 'rm -rf -- "$tmp"' EXIT
original="$PWD"
cd "$tmp"
cat > test.top << 'TOP'
[ defaults ]
1 2 yes 1 1
[ atomtypes ]
AR 39.948 0 A 0.34 0.997
[ moleculetype ]
AR 1
[ atoms ]
1 AR 1 AR AR 1 0 39.948
[ system ]
HREX control
[ molecules ]
AR 8
TOP
awk 'BEGIN {
    print "HREX control\n8"
    for (i=0; i<8; i++)
        printf "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n",i+1,"AR","AR",i+1,1+.42*(i%2),1+.42*(int(i/2)%2),1+.42*int(i/4)
    print "3 3 3"
}' > test.gro
cat > test.mdp << 'MDP'
integrator = md
nsteps = 120
dt = 0.001
nstlist = 10
nstcalcenergy = 10
nstenergy = 10
tcoupl = v-rescale
tc-grps = System
ref-t = 300
tau-t = 1
gen-vel = yes
gen-temp = 300
gen-seed = 42
MDP
for dir in a b; do
    mkdir "$dir"
    if [[ "$dir" == a ]]; then seed=42; else seed=73; fi
    sed "s/gen-seed = 42/gen-seed = $seed/" test.mdp > "$dir/test.mdp"
    "$gmx" grompp -f "$dir/test.mdp" -p test.top -c test.gro -o "$dir/test.tpr" -po "$dir/mdout.mdp"
    printf 'p: POSITION ATOM=1 NOPBC\nPRINT ARG=p.x STRIDE=10 FILE=position.dat\n' > "$dir/plumed.dat"
done
cd "$original"
"$@" "$gmx" mdrun -multidir "$tmp/a" "$tmp/b" -deffnm test -ntomp 1 -nb cpu -replex 10 -hrex -plumed plumed.dat -dlb no
awk '
    /^Repl +number of exchanges:/ {getline; getline; accepted=$2}
    END {if (accepted != 6) exit 1}
' "$tmp/a/test.log" || {
    echo "HREX failed: equal Hamiltonians must accept all six exchanges" >&2
    exit 1
}
echo "HREX control passed (6/6)"
