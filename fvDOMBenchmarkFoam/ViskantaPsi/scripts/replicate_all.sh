#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

make all
mkdir -p results

./build/replicate_viskanta_crosbie_1967 \
    | tee results/viskanta_crosbie_1967_replication.csv

./build/replicate_table_13_2 \
    | tee results/table_13_2_replication.csv

./build/test_self_convergence \
    | tee results/self_convergence.txt
