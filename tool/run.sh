#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo "usage: assemble/run.sh <manifest.tsv> <out.fa> <threads>" >&2
  exit 2
fi
DIR="$(cd "$(dirname "$0")" && pwd)"
exec "$DIR/assembler" "$1" "$2" "$3"
