#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
g++ -O3 -march=native -std=c++17 -pthread "$DIR/src/main.cpp" -o "$DIR/haploveloce"
