#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
export MALLOC_ARENA_MAX=2
WORKERS="${JULIA_WORKERS:-16}"
HEAP_HINT="${JULIA_HEAP_HINT:-512M}"
JULIA="${JULIA:-$(command -v julia || echo "$HOME/.juliaup/bin/julia")}"
mkdir -p "$ROOT/logs"

echo "=== Running unit tests ($JULIA, JULIA_WORKERS=$WORKERS, --heap-size-hint=$HEAP_HINT) ==="
{
  "$JULIA" -t 1 --heap-size-hint="$HEAP_HINT" "$ROOT/test/test_moment_caps.jl"
  "$JULIA" -t 1 --heap-size-hint="$HEAP_HINT" "$ROOT/test/test_kernel_moments.jl"
  "$JULIA" -t 1 --heap-size-hint="$HEAP_HINT" "$ROOT/test/test_tables.jl"
  "$JULIA" -t 1 --heap-size-hint="$HEAP_HINT" "$ROOT/test/test_kernel_tables.jl"
  JULIA_WORKERS="$WORKERS" "$JULIA" -t 1 --heap-size-hint="$HEAP_HINT" "$ROOT/test/test_heat.jl"
} | tee "$ROOT/logs/unit_tests.log"

echo "=== Running full Cases 1..8 exact interval verification ==="
JULIA_WORKERS="$WORKERS" "$JULIA" -t 1 --heap-size-hint="$HEAP_HINT" "$ROOT/src/verify_all.jl" | tee "$ROOT/logs/verify_all.log"
