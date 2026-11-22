#!/usr/bin/env bash
# Build the Java wQFM-GDL used to validate the C++ GDL mode, from a COPY of its sources.
#
#   build/gdl-java        released algorithm + GdlDump hooks (-Dgdl.dump=FILE, -Dgdl.trace=FILE)
#   build/gdl-java-fixed  same, with the speciation-tripartition key fixed (tools/gdl/instrument_gdl.py --fix-key)
#
# Run with: java -cp build/gdl-java/classes src.Main <disco-rooted-cleaned trees> <consensus> <out>
# usage: tools/gdl/build_java_gdl.sh [wQFM-GDL dir, default ../../wQFM-GDL]
set -euo pipefail

HERE="$(cd "$(dirname "$0")/../.." && pwd)"
G="$(cd "${1:-$HERE/../../wQFM-GDL}" && pwd)"
B="$HERE/build"
[ -d "$G/src" ] || { echo "no src/ in $G" >&2; exit 1; }

build() {
    local dir=$1; shift
    rm -rf "$dir"
    mkdir -p "$dir"
    cp -R "$G/src" "$dir/src"
    find "$dir" -name '._*' -delete
    cp "$HERE/tools/gdl/GdlDump.java" "$dir/src/"
    python3 -I "$HERE/tools/gdl/instrument_gdl.py" "$dir" "$@"
    # ._* AppleDouble files reappear on exFAT whenever a file is written, so filter them here too
    (cd "$dir" && find src -name '*.java' ! -name '._*' > sources.txt \
        && mkdir -p classes && javac -nowarn -sourcepath "" -d classes @sources.txt)
}

build "$B/gdl-java"
build "$B/gdl-java-fixed" --fix-key
echo "built gdl-java and gdl-java-fixed under $B from $G/src"
