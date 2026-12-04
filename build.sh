#!/usr/bin/env bash
# build.sh -- build the OTH radar canceller: the WebAssembly modules and the
# command-line tool, into dist/. Optionally publish them as release files.
#
#   ./build.sh               everything this machine can build
#   ./build.sh --wasm        only the WebAssembly modules
#   ./build.sh --native      only the command-line tool, for this machine
#   ./build.sh --cross       also othr_cli_linux_arm64, on an x86-64 Linux host
#                            (needs g++-aarch64-linux-gnu)
#   ./build.sh --test        run the tests afterwards (node test.js)
#   ./build.sh --publish     upload dist/ to the rolling "latest" release;
#                            asks first, --yes answers in advance
#
# What lands in dist/:
#
#   othr-simd.wasm           the module, with WebAssembly SIMD
#   othr-scalar.wasm         the same without, for engines that lack it
#   othr-wasm.js             both as base64 in a JS module, for a page that would
#                            rather bundle them than serve them (UberSDR does)
#   othr_cli_<os>_<arch>     the command-line tool; othr_cli is a copy of this
#                            machine's, for test.js and for typing
#
# The WebAssembly build needs clang++ and wasm-ld (LLVM 18 or later; apt-get
# install clang lld) and node. No emscripten, no libc, no C++ runtime: the
# module is freestanding (shim.cpp) and imports nothing. Its output is
# deterministic: the same sources and toolchain give the same bytes.
#
# The tool needs any C++17 compiler. On Linux it is linked statically, so one
# file runs on any distribution.
#
# Publishing needs the GitHub CLI, logged in (gh auth login). It uploads every
# release file found in dist/, replacing those already on the release, so the
# files from another machine (macOS's tool, say) can be added by running
# --native --publish there. OTHR_REPO and OTHR_TAG override the destination.

set -euo pipefail

cd "$(dirname "$0")"

WASM=0 NATIVE=0 CROSS=0 TEST=0 PUBLISH=0 YES=0
for arg in "$@"; do
    case "$arg" in
        --wasm) WASM=1 ;;
        --native) NATIVE=1 ;;
        --cross) CROSS=1 ;;
        --test) TEST=1 ;;
        --publish) PUBLISH=1 ;;
        --yes) YES=1 ;;
        -h|--help) sed -n '2,36p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $arg" >&2; exit 2 ;;
    esac
done
# No target named: build what can be built here.
ALL=0
if [[ $WASM -eq 0 && $NATIVE -eq 0 && $CROSS -eq 0 ]]; then ALL=1; WASM=1; NATIVE=1; fi

REPO=${OTHR_REPO:-madpsy/ubersdr_othr}
TAG=${OTHR_TAG:-latest}

find_tool() {
    for t in "$@"; do
        if command -v "$t" >/dev/null 2>&1; then command -v "$t"; return 0; fi
        if [[ -x "$t" ]]; then echo "$t"; return 0; fi
    done
    return 1
}

OUT=.build
DIST=dist
mkdir -p "$OUT" "$DIST"

# ── WebAssembly ───────────────────────────────────────────────────────────────

build_wasm() {
    local cxx ld
    cxx=$(find_tool clang++-21 clang++-20 clang++-19 clang++-18 clang++ \
          /opt/homebrew/opt/llvm/bin/clang++ /usr/local/opt/llvm/bin/clang++) || return 1
    ld=$(find_tool wasm-ld wasm-ld-21 wasm-ld-20 wasm-ld-19 wasm-ld-18 \
         /usr/lib/llvm-21/bin/wasm-ld /usr/lib/llvm-20/bin/wasm-ld /usr/lib/llvm-19/bin/wasm-ld \
         /usr/lib/llvm-18/bin/wasm-ld /opt/homebrew/opt/lld/bin/wasm-ld /usr/local/opt/lld/bin/wasm-ld) || return 1
    command -v node >/dev/null || return 1
    # Apple's clang++ is found first on a Mac and has no WebAssembly target.
    "$cxx" --target=wasm32 -x c++ -c /dev/null -o /dev/null 2>/dev/null || return 1

    local srcs=(othr.cpp shim.cpp)
    local exports=(othr_abi othr_create othr_create_ex othr_create_iq othr_create_iq_ex othr_in othr_in_q
                   othr_out othr_out_q othr_process othr_reset othr_set othr_get othr_radar)

    # -ffp-contract=off: the two builds, and the native one, must round alike
    # (they agree bit for bit; test.js checks). The -fno-builtin-mem* flags stop
    # the compiler turning shim.cpp's loops into calls to themselves.
    local flags=(--target=wasm32 -std=c++17 -O3 -g0 -ffreestanding -nostdlib -fno-exceptions -fno-rtti
                 -fno-builtin-memset -fno-builtin-memcpy -fno-builtin-memmove -ffp-contract=off -fno-math-errno
                 -fvisibility=hidden -Wall -Wextra -Werror)

    # The scalar module is for engines without SIMD, which are also the oldest,
    # so it is built for the MVP feature set. The SIMD one assumes what every
    # engine with SIMD also has.
    one() {
        local name=$1; shift
        local objs=() ex=()
        for src in "${srcs[@]}"; do
            local obj="$OUT/${name}-${src%.cpp}.o"
            "$cxx" "${flags[@]}" "$@" -c "$src" -o "$obj"
            objs+=("$obj")
        done
        for e in "${exports[@]}"; do ex+=("--export=$e"); done
        # --stack-first puts the stack below the data, so an overflow traps on
        # address zero rather than silently overwriting static data.
        "$ld" --no-entry --strip-all --stack-first -z stack-size=262144 \
            --initial-memory=8388608 "${ex[@]}" -o "$OUT/othr-${name}.raw.wasm" "${objs[@]}"
    }
    one simd -mcpu=generic -msimd128
    one scalar -mcpu=mvp

    # embed.js strips the custom sections (the linker's "producers" names the
    # compiler version) and writes the three files.
    node embed.js "$OUT/othr-simd.raw.wasm" "$OUT/othr-scalar.raw.wasm" "$DIST"
}

if [[ $WASM -eq 1 ]]; then
    if build_wasm; then
        :
    elif [[ $ALL -eq 1 ]]; then
        echo "skipped the WebAssembly build: it needs clang++ with a wasm32 target, wasm-ld and node" >&2
    else
        echo "the WebAssembly build needs clang++ with a wasm32 target, wasm-ld (apt-get install clang lld) and node" >&2
        exit 1
    fi
fi

# ── The command-line tool ─────────────────────────────────────────────────────

build_cli() {
    local cxx=$1 name=$2; shift 2
    "$cxx" -std=c++17 -O2 -Wall -Wextra -fno-exceptions -fno-rtti -ffp-contract=off "$@" \
        othr.cpp shim.cpp cli.cpp -o "$DIST/$name"
    echo "built $DIST/$name"
}

case "$(uname -s)" in
    Linux) OS=linux; STATIC=-static ;;
    Darwin) OS=macos; STATIC= ;;
    *) OS=$(uname -s | tr '[:upper:]' '[:lower:]'); STATIC= ;;
esac
case "$(uname -m)" in
    x86_64|amd64) ARCH=amd64 ;;
    aarch64|arm64) ARCH=arm64 ;;
    *) ARCH=$(uname -m) ;;
esac

if [[ $NATIVE -eq 1 ]]; then
    CXX=${CXX:-$(find_tool c++ g++ clang++)} || { echo "no C++ compiler found" >&2; exit 1; }
    # shellcheck disable=SC2086
    build_cli "$CXX" "othr_cli_${OS}_${ARCH}" $STATIC
    cp "$DIST/othr_cli_${OS}_${ARCH}" "$DIST/othr_cli"
fi

if [[ $CROSS -eq 1 ]]; then
    if [[ $OS != linux || $ARCH != amd64 ]]; then
        echo "--cross builds the arm64 Linux tool on an x86-64 Linux host; this is $OS $ARCH" >&2
        exit 1
    fi
    XCXX=$(find_tool aarch64-linux-gnu-g++) || { echo "aarch64-linux-gnu-g++ not found (apt-get install g++-aarch64-linux-gnu)" >&2; exit 1; }
    build_cli "$XCXX" othr_cli_linux_arm64 -static
fi

# ── Tests ─────────────────────────────────────────────────────────────────────

if [[ $TEST -eq 1 ]]; then
    [[ -f $DIST/othr-simd.wasm ]] || { echo "--test needs the WebAssembly modules in $DIST/" >&2; exit 1; }
    node test.js
fi

# ── Publish ───────────────────────────────────────────────────────────────────

if [[ $PUBLISH -eq 1 ]]; then
    command -v gh >/dev/null || { echo "--publish needs the GitHub CLI (gh)" >&2; exit 1; }
    files=()
    for f in "$DIST"/othr-simd.wasm "$DIST"/othr-scalar.wasm "$DIST"/othr-wasm.js "$DIST"/othr_cli_*; do
        [[ -f $f ]] && files+=("$f")
    done
    [[ ${#files[@]} -gt 0 ]] || { echo "nothing in $DIST/ to publish" >&2; exit 1; }
    echo "To $REPO, release \"$TAG\":"
    for f in "${files[@]}"; do printf '  %-28s %8s bytes\n' "$(basename "$f")" "$(wc -c < "$f" | tr -d ' ')"; done
    if [[ $YES -ne 1 ]]; then
        read -r -p "Upload, replacing any of these already there? [y/N] " answer
        [[ $answer == y || $answer == Y ]] || { echo "not published"; exit 0; }
    fi
    if ! gh release view "$TAG" --repo "$REPO" >/dev/null 2>&1; then
        gh release create "$TAG" --repo "$REPO" --title "$TAG" \
            --notes "Rolling build of the current sources: the WebAssembly modules and the command-line tool. See the README."
    fi
    gh release upload "$TAG" --repo "$REPO" --clobber "${files[@]}"
    echo "published to https://github.com/$REPO/releases/tag/$TAG"
fi
