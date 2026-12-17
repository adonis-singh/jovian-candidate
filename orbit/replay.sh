#!/usr/bin/env bash
# Run from the repository root with DE440s already in cache.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mkdir -p cache
g++ -std=c++17 -O3 -Wall orbit/read.cpp -o cache/read
g++ -std=c++17 -O3 -march=native -ffast-math -fPIC -shared orbit/gravity.cpp -o cache/gravity.so
gzip -dc orbit/pool.mpc.gz | cache/read
uv run --locked python orbit/moons.py
uv run --locked python orbit/search.py 60646 60648 61059 61062
uv run --locked python orbit/link.py
uv run --locked python orbit/control.py
