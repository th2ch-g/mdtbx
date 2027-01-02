#!/usr/bin/env bash
#SBATCH --job-name=md
#SBATCH --partition=CHANGE_ME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%j.out

set -euo pipefail

# Copy this file into run/, then edit this block for the target cluster.
GROMACS_BIN="${GROMACS_BIN:-/path/to/installer/gmx}"
MINIMIZATION_GROMACS_BIN="${MINIMIZATION_GROMACS_BIN:-$GROMACS_BIN}"
# Slurm runs a copy of this file in its spool directory, so the inputs are
# looked for where sbatch was called instead.
SCRIPT_FILE="$(realpath "${BASH_SOURCE[0]}")"
SCRIPT_DIR="$(dirname "$SCRIPT_FILE")"
if [[ "${SCRIPT_FILE##*/}" == slurm_script && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    SCRIPT_DIR="$SLURM_SUBMIT_DIR"
fi
SYSTEM_DIR="${SYSTEM_DIR:-$SCRIPT_DIR}"
MAXWARN="${MAXWARN:-0}"
PRODUCTION_PREFIX="${PRODUCTION_PREFIX:-prd}"
PRODUCTION_SEGMENTS="${PRODUCTION_SEGMENTS:-10}"
STOP_AFTER="${STOP_AFTER:-}"
MDRUN_LAUNCHER=(srun)
MDRUN_OPTIONS=(-ntomp "${SLURM_CPUS_PER_TASK:-1}")
if [[ -n "${MDRUN_NTMPI:-}" ]]; then
    [[ "$MDRUN_NTMPI" =~ ^[1-9][0-9]*$ ]] || {
        echo "Invalid MDRUN_NTMPI" >&2
        exit 2
    }
    cpus="${SLURM_CPUS_PER_TASK:-1}"
    if ((cpus % MDRUN_NTMPI != 0)); then
        echo "MDRUN_NTMPI must divide SLURM_CPUS_PER_TASK" >&2
        exit 2
    fi
    MDRUN_OPTIONS=(-ntomp "$((cpus / MDRUN_NTMPI))" -ntmpi "$MDRUN_NTMPI")
fi
MINIMIZATION_OPTIONS=(-ntomp "${SLURM_CPUS_PER_TASK:-1}" -nb cpu -pme cpu -bonded cpu -update cpu)

CHECK_ONLY=false
case "${1:-}" in
    "") ;;
    --check) CHECK_ONLY=true ;;
    *)
        echo "Usage: $0 [--check]" >&2
        exit 2
        ;;
esac

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

banner() {
    local line
    printf -v line '%*s' 78 ''
    printf '\n%s\n  %s  %s\n%s\n' "${line// /━}" "$(date '+%F %T')" "$1" "${line// /━}"
}

stage_summary() {
    awk -v stage="$1" -v seconds="$2" '
        /^Performance:/ {speed=$2}
        /Maximum force[[:space:]]*=/ {force=$4}
        END {
            printf "  ✔ %s  %d min %02d s", stage, seconds / 60, seconds % 60
            if (speed) printf "  %s ns/day", speed
            if (force) printf "  Fmax %s kJ/mol/nm", force
            print ""
        }' "$1.log"
}

require_file() {
    [[ -f "$1" ]] || fail "File not found: $1"
}

for binary in "$GROMACS_BIN" "$MINIMIZATION_GROMACS_BIN"; do
    [[ "$binary" != /path/to/* ]] || fail "Edit GROMACS_BIN"
    [[ -x "$binary" ]] || fail "GROMACS binary is not executable: $binary"
    binary_realpath="$(realpath "$binary")" || fail "Cannot resolve GROMACS binary"
    case "${binary}:${binary_realpath}" in
        *"/.pixi/envs/"*) fail "Use installer GROMACS, not pixi GROMACS" ;;
    esac
done
[[ "$PRODUCTION_SEGMENTS" =~ ^[1-9][0-9]*$ ]] ||
    fail "PRODUCTION_SEGMENTS must be a positive integer"
[[ -z "$STOP_AFTER" || "$STOP_AFTER" =~ ^(mini|eq[1-6])$ ]] ||
    fail "STOP_AFTER must be mini or eq1 through eq6"
[[ -d "$SYSTEM_DIR" ]] || fail "System directory not found: $SYSTEM_DIR"

for file in gmx.gro gmx.top index.ndx mini.mdp \
    eq1.mdp eq2.mdp eq3.mdp eq4.mdp eq5.mdp eq6.mdp prd.mdp; do
    require_file "${SYSTEM_DIR}/${file}"
done

if $CHECK_ONLY; then
    echo "System directory: $(realpath "$SYSTEM_DIR")"
    echo "Configuration is valid. Planned stages:"
    echo "  mini eq1 eq2 eq3 eq4 eq5 eq6"
    echo "  ${PRODUCTION_PREFIX}1..${PRODUCTION_PREFIX}${PRODUCTION_SEGMENTS}"
    [[ -z "$STOP_AFTER" ]] || echo "This job will stop after $STOP_AFTER"
    awk -F '[=;]' -v segments="$PRODUCTION_SEGMENTS" '
        {key=$1; gsub(/[[:space:]]/, "", key)}
        key == "nsteps" {steps=$2}
        key == "dt" {dt=$2}
        END {printf "Production: %d x %g ns = %g ns\n", segments, steps * dt / 1000,
            segments * steps * dt / 1000}' "${SYSTEM_DIR}/prd.mdp"
    echo "GROMACS (not started by this check): $GROMACS_BIN"
    echo "CPU minimization: $MINIMIZATION_GROMACS_BIN"
    echo "grompp warning limit: $MAXWARN"
    ! grep -q '^#SBATCH .*CHANGE_ME' "$SCRIPT_FILE" ||
        echo "WARNING: an #SBATCH line still contains CHANGE_ME"
    echo "This script does not submit itself. Use sbatch only after reviewing it."
    exit 0
fi

[[ -n "${SLURM_JOB_ID:-}" ]] || fail "Run this script inside a Slurm allocation"
cd "$SYSTEM_DIR"
mkdir .mdtbx.lock || fail "Cannot lock $SYSTEM_DIR; check for another running job"
trap 'rmdir .mdtbx.lock' EXIT
export LC_ALL=C

validate_stage() {
    local stage="$1"
    [[ -s "${stage}.gro" && -s "${stage}.log" ]] || fail "Missing outputs: $stage"
    [[ -s "${stage}.edr" ]] || fail "Missing energy file: ${stage}.edr"
    awk '
        $1 == "epsilon-rf" {next}
        /^[[:space:]]*GROMACS reminds you:/ {next}
        /LINCS WARNING|constraint failure|can not be settled|cannot be settled|force on at least one atom is not finite/ {invalid=1}
        tolower($0) ~ /(^|[[:space:]])[+-]?(nan|inf|infinity)([[:space:]]|$)/ {invalid=1}
        END {exit invalid}
    ' "${stage}.mdrun.log" "${stage}.log" || fail "Numerical warning in $stage"
    if [[ "$stage" == mini ]]; then
        awk '
            function finite(value) {
                return value ~ /^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$/
            }
            FNR == NR {if ($1 == "emtol") limit=$3; next}
            /Potential Energy[[:space:]]*=/ {energy=$4; have_energy=1}
            /Maximum force[[:space:]]*=/ {force=$4; have_force=1}
            /Finished mdrun/ {finished=1}
            /force on at least one atom is not finite/ {invalid=1}
            END {
                if (!finished || invalid || !have_force || !have_energy ||
                    !finite(force) || !finite(energy) || limit <= 0 ||
                    force < 0 || force > limit) exit 1
            }
        ' "${stage}.processed.mdp" "${stage}.log" ||
            fail "Minimization did not reach its finite-force criterion; inspect mini.log"
    else
        [[ -s "${stage}.cpt" ]] || fail "Missing checkpoint: $stage"
        local suffix
        for suffix in $(awk '
            $1 == "init-step" {first=$3}
            $1 == "nsteps" {steps=$3}
            $1 ~ /^nst(xout(-compressed)?|vout|fout)$/ && $3 > 0 {interval[$1]=$3}
            END {
                for (key in interval) {
                    n=interval[key]
                    if ((n - first % n) % n <= steps)
                        print (key == "nstxout-compressed" ? "xtc" : "trr")
                }
            }' "${stage}.processed.mdp"); do
            [[ -s "${stage}.${suffix}" ]] || fail "Missing trajectory: ${stage}.${suffix}"
        done
        awk '
            FNR == NR {
                if ($1 == "nsteps") {steps=$3; have_steps=1}
                if ($1 == "init-step") initial=$3
                next
            }
            /^[[:space:]]*Step[[:space:]]+Time[[:space:]]*$/ {
                getline; last=$1; have_last=1
            }
            /Finished mdrun/ {finished=1}
            END {if (!finished || !have_steps || !have_last || last != steps+initial) exit 1}
        ' "${stage}.processed.mdp" "${stage}.log" || fail "Incomplete or unstable stage: $stage"
    fi
}

hash_topology() {
    local path include target
    path="$(realpath -e -- "$1")" || fail "Cannot resolve topology: $1"
    [[ -z "${seen[$path]+yes}" ]] || return 0
    seen["$path"]=1
    sha256sum -- "$path" | awk '{print $1}' || fail "Cannot hash $path"
    local directives
    directives="$(awk '/^[[:space:]]*#[[:space:]]*include([[:space:]<"]|$)/ {print}' "$path")" ||
        fail "Cannot read includes: $path"
    [[ -n "$directives" ]] || return 0
    while IFS= read -r include; do
        [[ "$include" =~ $include_pattern ]] || fail "Unsupported include in $path: $include"
        target="${BASH_REMATCH[1]}"
        if [[ "$target" != /* && -f "${path%/*}/$target" ]]; then
            target="${path%/*}/$target"
        fi
        [[ -f "$target" ]] || fail "Cannot resolve include $target in $path"
        hash_topology "$target" || return 1
    done <<< "$directives"
}

stage_fingerprint() {
    local file
    local -A seen=()
    local include_pattern='^[[:space:]]*#[[:space:]]*include[[:space:]]*["<]([^">]+)[">]'
    {
        hash_topology gmx.top || exit 1
        for file in "$@" index.ndx ./*.itp; do
            [[ -f "$file" ]] || continue
            sha256sum -- "$file" | awk '{print $1}' || exit 1
        done
        printf 'maxwarn=%s\n' "$MAXWARN"
        sed -E '
            /^#SBATCH[[:space:]]/d
            /^PRODUCTION_SEGMENTS="\$\{PRODUCTION_SEGMENTS:-[0-9]+\}"$/d
            /^STOP_AFTER="\$\{STOP_AFTER:-(mini|eq[1-6])?\}"$/d
        ' "$SCRIPT_FILE"
    } | sha256sum | awk '{print $1}'
}

record_outputs() {
    local stage="$1" suffix
    local outputs=("${stage}.gro" "${stage}.log" "${stage}.mdrun.log" "${stage}.edr")
    validate_stage "$stage"
    for suffix in cpt xtc trr; do
        if [[ -f "${stage}.${suffix}" ]]; then
            outputs+=("${stage}.${suffix}")
        fi
    done
    sha256sum "${outputs[@]}" > "${stage}.outputs.sha256.tmp"
    mv "${stage}.outputs.sha256.tmp" "${stage}.outputs.sha256"
}

run_stage() {
    local stage="$1"
    local mdp="$2"
    local previous_structure="$3"
    local previous_checkpoint="${4:-}"
    local restraint_reference="${5:-gmx.gro}"
    local engine="$GROMACS_BIN"
    local options=("${MDRUN_OPTIONS[@]}")
    if [[ "$stage" == mini ]]; then
        engine="$MINIMIZATION_GROMACS_BIN"
        options=("${MINIMIZATION_OPTIONS[@]}")
    fi
    if [[ "$stage" =~ ^eq[1-6]$ ]]; then
        restraint_reference="$previous_structure"
    fi

    for file in "$mdp" "$previous_structure" "$restraint_reference"; do
        require_file "$file"
    done
    if [[ -n "$previous_checkpoint" ]]; then
        require_file "$previous_checkpoint"
    fi
    local signature
    signature="$(stage_fingerprint "$mdp" "$previous_structure" \
        "$previous_checkpoint" "$restraint_reference" "$engine")"
    if [[ -f "${stage}.inputs.sha256" ]]; then
        [[ "$(cat "${stage}.inputs.sha256")" == "$signature" ]] ||
            fail "Inputs changed for $stage; use a separate run directory"
    else
        for suffix in tpr cpt gro log xtc trr edr; do
            [[ ! -e "${stage}.${suffix}" ]] || fail "Unrecorded output: ${stage}.${suffix}"
        done
        printf '%s\n' "$signature" > "${stage}.inputs.sha256"
    fi
    if [[ -f "${stage}.outputs.sha256" ]]; then
        sha256sum --status -c "${stage}.prepared.sha256" || fail "Changed TPR inputs: $stage"
        sha256sum --status -c "${stage}.outputs.sha256" || fail "Changed completed outputs: $stage"
        validate_stage "$stage"
        echo "  ✔ $stage  already complete, checksums verified"
        return
    fi

    if [[ -f "${stage}.prepared.sha256" ]]; then
        sha256sum --status -c "${stage}.prepared.sha256" || fail "Changed prepared inputs: $stage"
    else
        [[ ! -e "${stage}.tpr" ]] || fail "Incomplete grompp: $stage"
        local grompp_command=(
            "$engine" grompp
            -f "$mdp"
            -c "$previous_structure"
            -r "$restraint_reference"
            -p gmx.top
            -n index.ndx
            -o "${stage}.tpr"
            -po "${stage}.processed.mdp"
            -maxwarn "$MAXWARN"
        )
        if [[ -n "$previous_checkpoint" ]]; then
            grompp_command+=(-t "$previous_checkpoint")
        fi
        "${grompp_command[@]}" > "${stage}.grompp.log" 2>&1
        sha256sum "${stage}.tpr" "${stage}.processed.mdp" "${stage}.grompp.log" \
            > "${stage}.prepared.sha256"
    fi

    local started=$SECONDS
    banner "$stage"
    if [[ "$stage" == mini && -e mini.gro ]]; then
        record_outputs mini
        return
    fi
    if [[ "$stage" == mini && -e mini.log && ! -e mini.cpt ]]; then
        echo "Interrupted minimization without a checkpoint; restarting from the verified TPR"
    fi
    local mdrun_command=(
        "${MDRUN_LAUNCHER[@]}"
        "$engine" mdrun
        -deffnm "$stage"
        "${options[@]}"
    )
    if [[ -f "${stage}.cpt" ]]; then
        mdrun_command+=(-cpi "${stage}.cpt" -append)
    fi
    "${mdrun_command[@]}" 2>&1 | tee -a "${stage}.mdrun.log"
    record_outputs "$stage"
    stage_summary "$stage" $((SECONDS - started))
}

build_production_reference() {
    local stage="$1"
    local coordinates="$2"
    local reference="${stage}.reference.gro"
    local metadata
    local mode fx fy fz
    local x0 y0 z0 extra0 x y z extra sx sy sz
    if [[ -s "$reference" ]]; then
        printf '%s\n' "$reference"
        return
    fi
    metadata="$("$GROMACS_BIN" dump -s "${PRODUCTION_PREFIX}1.tpr" 2> /dev/null | awk '
        /refcoord-scaling[[:space:]]*=/ {scaling=tolower($3)}
        /#posres_xA[[:space:]]*=/ {count+=$3}
        /posres-com\[/ && !found {
            line=$0; sub(/^.*\{[[:space:]]*/, "", line); gsub(/[},]/, " ", line)
            com=line; found=1
        }
        END {
            if (count > 0 && scaling == "com") {
                if (!found) exit 1
                print "com", com
            } else print "fixed"
        }
    ')" || fail "Cannot inspect the production restraint reference"
    read -r mode fx fy fz <<< "$metadata"
    if [[ "$mode" == fixed ]]; then
        printf '%s\n' eq6.gro
        return
    fi
    read -r x0 y0 z0 extra0 < <(tail -n 1 eq6.gro)
    read -r x y z extra < <(tail -n 1 "$coordinates")
    [[ -z "$extra0" && -z "$extra" ]] ||
        fail "COM reference continuation requires orthorhombic boxes"
    read -r sx sy sz < <(
        awk -v fx="$fx" -v fy="$fy" -v fz="$fz" \
            -v x0="$x0" -v y0="$y0" -v z0="$z0" -v x="$x" -v y="$y" -v z="$z" \
            'BEGIN {printf "%.9f %.9f %.9f\n", fx*(x-x0), fy*(y-y0), fz*(z-z0)}'
    )
    "$GROMACS_BIN" editconf -f eq6.gro -translate "$sx" "$sy" "$sz" \
        -box "$x" "$y" "$z" -noc -o "$reference" > "${stage}.reference.log" 2>&1
    [[ -s "$reference" ]] || fail "Missing production restraint reference: $reference"
    printf '%s\n' "$reference"
}

banner "job ${SLURM_JOB_ID}  $(hostname)  ${SYSTEM_DIR}"
"$GROMACS_BIN" --version 2> /dev/null | awk '/GROMACS version|GPU support|SIMD/ {print "  " $0}'
# Continue the clock: grompp starts every segment at zero, and trjcat would then
# overwrite one segment with the next.
segment_mdp() {
    local segment="$1"
    awk -v before="$((segment - 1))" '
        {line=$0; sub(/;.*/, "", line); split(line, field, "=")
         key=tolower(field[1]); gsub(/[ \t]/, "", key); gsub(/_/, "-", key)}
        key == "init-step" {first=field[2]+0; next}
        key == "nsteps" {steps=field[2]+0}
        {print}
        END {if (steps <= 0) exit 1; printf "init-step = %.0f\n", first + before * steps}
    ' prd.mdp > "$2" || fail "prd.mdp needs a positive nsteps"
}

stop_if_requested() {
    if [[ "$STOP_AFTER" == "$1" ]]; then
        banner "Stopped after $1 for review"
        exit 0
    fi
}

run_stage mini mini.mdp gmx.gro
stop_if_requested mini
run_stage eq1 eq1.mdp mini.gro
stop_if_requested eq1
previous_stage=eq1
for eq_stage in eq2 eq3 eq4 eq5 eq6; do
    run_stage \
        "$eq_stage" \
        "${eq_stage}.mdp" \
        "${previous_stage}.gro" \
        "${previous_stage}.cpt"
    stop_if_requested "$eq_stage"
    previous_stage="$eq_stage"
done

for segment in $(seq 1 "$PRODUCTION_SEGMENTS"); do
    stage="${PRODUCTION_PREFIX}${segment}"
    restraint_reference=eq6.gro
    production_mdp=prd.mdp
    if ((segment > 1)); then
        production_mdp="${stage}.mdp"
        segment_mdp "$segment" "$production_mdp"
        restraint_reference="$(build_production_reference "$stage" "${previous_stage}.gro")"
    fi
    run_stage \
        "$stage" \
        "$production_mdp" \
        "${previous_stage}.gro" \
        "${previous_stage}.cpt" \
        "$restraint_reference"
    previous_stage="$stage"
done
banner "all stages finished in $((SECONDS / 60)) min"
