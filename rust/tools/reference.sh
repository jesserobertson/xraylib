#!/bin/sh
# Builds the C library from this repository and prints reference values from it.
#
#   rust/tools/reference.sh 500 > rust/tests/reference.txt     the committed sample
#   rust/tools/reference.sh 1 > /tmp/all.txt                    every value (200 MB)
#   XRAYLIB_REFERENCE=/tmp/all.txt cargo test --release --test reference
#
# Needs a C compiler, and no other build tools.
set -eu
tools=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$tools/../.." && pwd)
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT

cat > "$build/config.h" <<END
#define PACKAGE_TARNAME "xraylib"
#define PACKAGE_VERSION "reference"
#define VERSION "reference"
#define HAVE_STRDUP 1
#define HAVE_STRNDUP 1
#define XRL_EXTERN extern
END
flags="-w -DHAVE_CONFIG_H -D_GNU_SOURCE -I$build -I$root/include -I$root/src"
cc=${CC:-cc}

# prdata turns data/ into a C file, which then takes the place of the loaders.
loaders="xrayfiles xrayglob pr_data xrf_cross_sections_aux-private"
common="atomicweight auger_trans coskron cross_sections crystal_diffraction fi fii fluor_yield
    radrate scattering splint xraylib-aux xraylib-error xrayvars"
sources=
for name in $common $loaders; do sources="$sources $root/src/$name.c"; done
$cc -O1 $flags $sources -o "$build/prdata" -lm
"$build/prdata" "$root" "$build/tables.c"

sources=
for path in "$root"/src/*.c; do
    name=$(basename "$path" .c)
    case " $loaders " in *" $name "*) ;; *) sources="$sources $path" ;; esac
done
$cc -O2 $flags $sources -x c -O0 "$build/tables.c" "$tools/reference.c" -o "$build/reference" -lm
"$build/reference" "${1:-500}"
