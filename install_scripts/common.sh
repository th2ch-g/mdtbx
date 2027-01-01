# shellcheck shell=bash
# Shared by the installers in this directory; source it, do not run it.
#
# An installer sets NAME, VERSION, SHA256, and SUMMARY, then calls
#   parse_arguments "$@"   options below; the rest after -- lands in EXTRA
#   begin                  checks, modules, and a temporary WORK directory
#   fetch / fetch_commit   verified sources in $SOURCE
#   step TITLE COMMAND...  run one command with its own log
#   finish KEY=VALUE...    record the build in $PREFIX/mdtbx-install.txt

set -euo pipefail

PREFIX=""
JOBS=""
WORK_ROOT="${TMPDIR:-/tmp}"
ARCHIVE=""
MODULES=()
CHECK=true
EXTRA=()
EXTRA_HELP=""
DEFAULT_VERSION="${VERSION:-}"
WORK=""
SOURCE=""
LOCK=""
EMPTY_PREFIX=false
STEP=0
CHECKS=()
STARTED=$SECONDS

if [[ -t 1 && -z "${NO_COLOR:-}" ]]; then
    BOLD=$'\e[1m' DIM=$'\e[2m' RED=$'\e[31m' GREEN=$'\e[32m' CYAN=$'\e[36m' RESET=$'\e[0m'
else
    BOLD="" DIM="" RED="" GREEN="" CYAN="" RESET=""
fi

rule() {
    local line
    printf -v line '%*s' 78 ''
    printf '%s%s%s\n' "$CYAN" "${line// /━}" "$RESET"
}

title() {
    printf '\n'
    rule
    printf '  %s%s%s\n' "$BOLD" "$1" "$RESET"
    rule
}

row() {
    printf '  %s%-14s%s %s\n' "$DIM" "$1" "$RESET" "$2"
}

fail() {
    printf '%s  ✖ %s%s\n' "$RED" "$*" "$RESET" >&2
    exit 1
}

elapsed() {
    printf '%d min %02d s' "$(($1 / 60))" "$(($1 % 60))"
}

usage() {
    cat << EOF
$SUMMARY

Usage: $(basename "$0") --prefix DIR [options] [-- extra build options]

  --prefix DIR       install directory; it must be empty or not exist
  --version VERSION  default: ${DEFAULT_VERSION:-none}
  --sha256 HASH      required with a version other than the default
  --archive FILE     use a downloaded source archive (still verified)
  --jobs N           parallel jobs; default: CPUs available to this process
  --module NAME      environment module to load; repeat in load order
  --work-dir DIR     parent of the temporary build directory; default: \$TMPDIR
  --skip-check       do not run the test suite of the package (recorded)
  --help
EOF
    [[ -z "$EXTRA_HELP" ]] || printf '%s\n' "$EXTRA_HELP"
}

# An installer handles its own options here: consume "$1" "$2" and set SHIFT.
parse_option() {
    return 1
}

parse_arguments() {
    local version_given=false hash_given=false SHIFT
    # SHA256 is empty for sources identified by their commit.
    local from_commit=true
    [[ -z "${SHA256:-}" ]] || from_commit=false
    while (($#)); do
        case "$1" in
            --help | -h)
                usage
                exit 0
                ;;
            --skip-check)
                CHECK=false
                shift
                continue
                ;;
            --)
                shift
                EXTRA=("$@")
                break
                ;;
        esac
        SHIFT=2
        if ! parse_option "$@"; then
            (($# >= 2)) || fail "Unknown option or missing value: $1"
            case "$1" in
                --prefix) PREFIX="$2" ;;
                --version)
                    [[ "$2" == "$DEFAULT_VERSION" ]] || version_given=true
                    VERSION="$2"
                    ;;
                --sha256)
                    SHA256="$2"
                    hash_given=true
                    ;;
                --archive) ARCHIVE="$(realpath "$2")" ;;
                --jobs) JOBS="$2" ;;
                --module) MODULES+=("$2") ;;
                --work-dir) WORK_ROOT="$(directory "$2")" ;;
                *) fail "Unknown option: $1 (see --help)" ;;
            esac
        fi
        shift "$SHIFT"
    done
    [[ -n "$PREFIX" ]] || fail "--prefix is required (see --help)"
    case "${EXTRA[*]:-}" in
        *CMAKE_INSTALL_* | *--install-prefix* | *--prefix* | *--exec-prefix*)
            fail "Set the install directory with --prefix, not after --"
            ;;
    esac
    if $from_commit && { $hash_given || [[ -n "$ARCHIVE" ]]; }; then
        fail "$NAME is built from a commit; --archive and --sha256 do not apply"
    fi
    if $version_given && ! $hash_given && ! $from_commit; then
        fail "--sha256 is required for version $VERSION"
    fi
    JOBS="${JOBS:-$(nproc 2> /dev/null || sysctl -n hw.ncpu)}"
    [[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || fail "--jobs must be a positive integer"
}

need() {
    local tool missing=()
    for tool in "$@"; do
        command -v "$tool" > /dev/null || missing+=("$tool")
    done
    ((${#missing[@]} == 0)) || fail "Not found on PATH: ${missing[*]} (load it with --module?)"
}

cleanup() {
    local status=$?
    trap - EXIT
    if ((status == 0)); then
        [[ -z "$WORK" ]] || rm -rf -- "$WORK"
    else
        if [[ -n "$LOCK" ]]; then
            # Another installer may have finished inside this prefix meanwhile.
            local nested
            nested="$(find "${PREFIX:?}" -mindepth 2 -name mdtbx-install.txt -print -quit)"
            if [[ -n "$nested" ]]; then
                row "prefix" "kept: it now holds $(dirname "$nested")" >&2
            elif $EMPTY_PREFIX; then
                find "${PREFIX:?}" -mindepth 1 -delete
                row "prefix" "incomplete install removed" >&2
            else
                rm -rf -- "${PREFIX:?}"
                row "prefix" "incomplete install removed" >&2
            fi
        fi
        [[ -z "$WORK" ]] || row "build kept" "$WORK (delete it after reading the logs)" >&2
    fi
    [[ -z "$LOCK" ]] || rmdir "$LOCK"
    exit "$status"
}

# Make $PREFIX absolute and claim it, so that only an empty directory that no
# other installer uses is ever written to or cleaned.
claim_prefix() {
    local lock contents
    if [[ ! -d "$PREFIX" ]]; then
        [[ ! -e "$PREFIX" && ! -L "$PREFIX" ]] || fail "Not a directory: $PREFIX"
        mkdir -p "$PREFIX"
    else
        EMPTY_PREFIX=true
    fi
    PREFIX="$(cd -P "$PREFIX" && pwd -P)" || fail "Cannot enter $PREFIX"
    contents="$(ls -A "$PREFIX")" || fail "Cannot read $PREFIX"
    [[ -z "$contents" ]] || fail "Refusing to install over existing files: $PREFIX"
    lock="$PREFIX.mdtbx-lock"
    mkdir "$lock" 2> /dev/null ||
        fail "Another installer uses $PREFIX (if none does, remove $lock)"
    # Another installer may have finished between the two checks.
    if [[ -n "$(ls -A "$PREFIX")" ]]; then
        rmdir "$lock"
        fail "Refusing to install over existing files: $PREFIX"
    fi
    LOCK="$lock"
}

begin() {
    local module
    if ((${#MODULES[@]})); then
        type module > /dev/null 2>&1 ||
            fail "The module command is not defined; source its init file first"
        set +u # module functions read unset variables
        for module in "${MODULES[@]}"; do
            module load "$module" || fail "Could not load module: $module"
        done
        set -u
    fi
    trap cleanup EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM
    claim_prefix
    WORK="$(mktemp -d "$WORK_ROOT/mdtbx-install.XXXXXX")"
    mkdir "$WORK/logs"
    SOURCE="$WORK/source"
    cd "$WORK" # some configure steps leave files in the current directory
    title "$NAME ${VERSION:-}"
    row "prefix" "$PREFIX"
    row "build" "$WORK"
    row "host" "$(hostname)  $JOBS jobs"
    row "modules" "${MODULES[*]:-none}"
    ((${#EXTRA[@]} == 0)) || row "extra" "${EXTRA[*]}"
    printf '\n'
}

no_extra_options() {
    ((${#EXTRA[@]} == 0)) || fail "$NAME is not compiled; options after -- do not apply"
}

directory() {
    [[ -d "$1" ]] || fail "Not a directory: '$1'"
    (cd "$1" && pwd -P)
}

step() {
    local name="$1" log start=$SECONDS
    shift
    STEP=$((STEP + 1))
    log="$WORK/logs/$(printf '%02d' "$STEP")-${name//[^A-Za-z0-9]/-}.log"
    printf '  %s●%s %s\n' "$CYAN" "$RESET" "$name"
    printf '$ %s\n' "$*" > "$log"
    if ! "$@" >> "$log" 2>&1; then
        tail -n 40 "$log" >&2
        fail "$name failed after $(elapsed $((SECONDS - start))); log: $log"
    fi
    printf '  %s✔%s %s  %s%s%s\n' \
        "$GREEN" "$RESET" "$name" "$DIM" "$(elapsed $((SECONDS - start)))" "$RESET"
}

# Run a test suite unless --skip-check was given.
check_step() {
    if $CHECK; then
        step "$@"
        CHECKS+=("$1: passed")
    else
        CHECKS+=("$1: skipped")
        printf '  %s○ %s skipped%s\n' "$DIM" "$1" "$RESET"
    fi
}

# Fail unless the output of a command contains a text. The output is read to the
# end: grep -q in a pipe would stop the command and fail under pipefail.
reports() {
    local text="$1" output
    shift
    output="$("$@" 2>&1)" || fail "$1 does not start: $output"
    [[ "$output" == *"$text"* ]] || fail "$1 does not report '$text': $output"
}

sha256_of() {
    if command -v sha256sum > /dev/null; then
        sha256sum "$1"
    else
        shasum -a 256 "$1"
    fi | cut -d ' ' -f 1
}

download() {
    local url="$1" output="$2" found
    if [[ -n "$ARCHIVE" ]]; then
        cp "$ARCHIVE" "$output"
    else
        need curl
        step "Download" curl -fsSL --retry 3 -o "$output" "$url"
    fi
    found="$(sha256_of "$output")"
    [[ "$found" == "$SHA256" ]] ||
        fail "Checksum mismatch for $url: expected $SHA256, found $found"
    row "sha256" "$found"
}

# Unpack an archive whose files sit in a single top directory.
fetch() {
    download "$1" "$WORK/archive"
    mkdir "$SOURCE"
    step "Unpack" tar -xf "$WORK/archive" -C "$SOURCE" --strip-components=1
    rm "$WORK/archive"
}

# Check out exactly one commit, with its submodules.
fetch_commit() {
    need git
    [[ "$VERSION" =~ ^[0-9a-f]{40}$ ]] || fail "--version must be a full commit hash"
    git init -q "$SOURCE"
    step "Fetch commit" git -C "$SOURCE" fetch --depth 1 "$1" "$VERSION"
    step "Check out" git -C "$SOURCE" checkout -q --detach FETCH_HEAD
    [[ "$(git -C "$SOURCE" rev-parse HEAD)" == "$VERSION" ]] || fail "Wrong commit"
    if [[ -f "$SOURCE/.gitmodules" ]]; then
        step "Submodules" git -C "$SOURCE" submodule update --init --recursive --depth 1
    fi
}

# The record must never abort the install: every lookup may fail on some host.
cpu_name() {
    if [[ -r /proc/cpuinfo ]]; then
        awk -F ': ' '/model name/ {print $2; exit}' /proc/cpuinfo
    else
        sysctl -n machdep.cpu.brand_string 2> /dev/null
    fi || true
}

tool_version() {
    local output
    output="$("$1" --version 2>&1)" || true
    printf '%s' "$output" | grep -m 1 -iE '[0-9]+\.[0-9]+' || printf 'unknown'
}

finish() {
    local record="$PREFIX/mdtbx-install.txt" item tool
    {
        printf 'name: %s\nversion: %s\nsource: %s\n' "$NAME" "$VERSION" "${SHA256:-$VERSION}"
        printf 'date: %s\nhost: %s\ncpu: %s\n' "$(date '+%F %T %z')" "$(hostname)" "$(cpu_name)"
        printf 'modules: %s\nextra: %s\n' "${MODULES[*]:-none}" "${EXTRA[*]:-none}"
        for tool in gcc cmake mpirun nvcc; do
            command -v "$tool" > /dev/null || continue
            printf '%s: %s\n' "$tool" "$(tool_version "$tool")"
        done
        for item in "${CHECKS[@]:-}" "$@"; do
            [[ -z "$item" ]] || printf '%s\n' "$item"
        done
    } > "$record"
    mkdir -p "$PREFIX/mdtbx-install-logs"
    cp "$WORK/logs/"* "$PREFIX/mdtbx-install-logs/"
    title "✔ $NAME ${VERSION:-} installed in $(elapsed $((SECONDS - STARTED)))"
    sed 's/^/  /' "$record"
}
