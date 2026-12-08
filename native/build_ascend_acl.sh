#!/usr/bin/env bash
# Build native zero-Python CANN ACL NPU library for SegPE.
# Usage: bash native/build_ascend_acl.sh
# Then run: SEGPE_ASCEND_LIB=./target/release/libsegpe_ascend.so ./target/release/segpe --device npu ...
set -euo pipefail

ASCEND_HOME="${ASCEND_TOOLKIT_HOME:-/usr/local/Ascend/ascend-toolkit/latest}"
OUT="${1:-target/release/libsegpe_ascend.so}"
mkdir -p "$(dirname "$OUT")"

g++ -O3 -fopenmp -fPIC -shared -std=c++17 \
    native/ascend_npu_kernel.cpp \
    -I"${ASCEND_HOME}/include" \
    -L"${ASCEND_HOME}/lib64" \
    -lascendcl -lnnopbase -lopapi \
    -Wl,-rpath,"${ASCEND_HOME}/lib64" \
    -o "$OUT"

echo "Built $OUT (native CANN ACL NPU kernel)"
