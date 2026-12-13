#!/usr/bin/env bash
# Bootstrap in a local environment. Default to the small end-to-end check.
set -euo pipefail
cd "$(dirname "$0")"
mode=smoke
if [ "$#" -gt 0 ]; then mode="$1"; shift; fi
case "$mode" in
 setup|test|smoke|full|status|calibrate) ;;
 *) echo "Usage: bash start.sh [setup|test|smoke|full|status|calibrate] [--workers N]" >&2; exit 2 ;;
esac
export PIP_DISABLE_PIP_VERSION_CHECK=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
if ! command -v python3 >/dev/null; then echo "Install Python 3.10 or newer with venv and pip." >&2; exit 1; fi
python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3,10) else "Please install Python 3.10 or newer.")'
if [ ! -x .venv/bin/python3 ]; then
    python3 -m venv .venv || { echo "Install Python venv support and retry." >&2; exit 1; }
fi
source .venv/bin/activate
stamp=$(python3 -c 'import hashlib,sys,pathlib; print(hashlib.sha256(sys.version.encode()+b"".join(pathlib.Path(p).read_bytes() for p in sys.argv[1:])).hexdigest())' requirements.txt)
if [ ! -f ".venv/.ready-$stamp" ]; then
    python3 -m pip install -r requirements.txt
    python3 -m pip check
    touch ".venv/.ready-$stamp"
fi
if [ "$mode" = status ]; then exec bash run.sh status "$@"; fi
: "${CXX:=c++}"
export CXX
for tool in make "$CXX"; do
    command -v "$tool" >/dev/null || { echo "Missing $tool. Install make and a C++17 compiler." >&2; exit 1; }
done
make build
if [ "$mode" = setup ]; then exit 0; fi
if [ "$mode" = test ]; then exec make test; fi
bash run.sh test
case "$mode" in
 smoke)
    bash run.sh all --smoke "$@"
    if [ "$#" = 0 ]; then python3 verify_results.py results/smoke; fi ;;
 full)
    if [ "$#" = 0 ]; then
        n=$(python3 -c 'import os;print(min(48,int(os.getenv("SLURM_CPUS_PER_TASK",48)),len(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else os.cpu_count() or 1))')
        set -- --workers "$n"
    fi
    bash run.sh all "$@" ;;
 calibrate)
    bash run.sh benchmark "$@"
    bash run.sh calibrate "$@"
    bash run.sh plots "$@" ;;
esac
