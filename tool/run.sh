#!/bin/sh
# usage: run.sh <genome.fna> <out.gff3> <threads>
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$here/bin/frameweaver" ]; then
    sh "$here/build.sh" >&2
fi
exec "$here/bin/frameweaver" "$@"
