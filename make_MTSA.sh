#!/usr/bin/env bash
set -e
cd "$(dirname "$0")"
if ! type module >/dev/null 2>&1 && [[ -r /usr/share/Modules/init/bash ]]; then
    source /usr/share/Modules/init/bash
fi
if type module >/dev/null 2>&1; then
    module load mpi/openmpi-x86_64
fi
bash ./mymake.sh -exe-channelMTSA -cmp-gcc_MPI -CompileThirdParty-0 -deleteCompileFile-1
test -x channelMTSA
