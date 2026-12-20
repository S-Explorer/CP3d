#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 && $# -ne 3 ]]; then
    echo "Usage: $0 CASE_DIRECTORY [MPI_ROWS MPI_COLS]" >&2
    exit 2
fi
repo=$(cd "$(dirname "$0")/../.." && pwd)
case_dir=$(cd "$1" && pwd)
exe=${MTSA_EXE:-$repo/channelMTSA}
if [[ ! -x $exe ]]; then
    echo "MTSA executable not found: $exe" >&2
    exit 1
fi
exe=$(realpath "$exe")
if ! type module >/dev/null 2>&1 && [[ -r /usr/share/Modules/init/bash ]]; then
    source /usr/share/Modules/init/bash
fi
if type module >/dev/null 2>&1; then
    module load mpi/openmpi-x86_64
fi
cd "$case_dir"
read -r kind rows cols < <(python3 -c 'import json; c=json.load(open("case.json")); print(c["kind"], c["rows"], c["cols"])')
if [[ $# -eq 3 ]]; then
    rows=$2
    cols=$3
fi
if [[ $kind == PW ]]; then
    name=ParticleWallCollision
else
    name=TwoParticleCollision
fi
mpirun -np "$((rows * cols))" "$exe" "$name.cfd" "$name.acm" "$rows" "$cols" 2>&1 | tee run.log
