#!/bin/bash
# Double-click me (the first time: right-click > Open).
cd "$(dirname "$0")"
export PATH="$HOME/.juliaup/bin:$PATH"
if ! command -v julia >/dev/null 2>&1; then
  echo "Julia is not installed yet: installing it (needs internet, a few minutes)..."
  curl -fsSL https://install.julialang.org | sh -s -- --yes
  export PATH="$HOME/.juliaup/bin:$PATH"
fi
SYSIMG=build/playground.dylib
if [ -f "$SYSIMG" ]; then
  julia --project=. -t auto --sysimage "$SYSIMG" run.jl
else
  julia --project=. -t auto run.jl
fi
echo; read -p "Press Enter to close this window."
