#!/bin/sh
set -eu
: "${LEAN:=lean}"
mkdir -p build/proofs
"$LEAN" --version
"$LEAN" -o build/proofs/Projection.olean proofs/Projection.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Heat.olean proofs/Heat.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Ranking.olean proofs/Ranking.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Cone.olean proofs/Cone.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Lattice.olean proofs/Lattice.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Spectral.olean proofs/Spectral.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Inverse.olean proofs/Inverse.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Spin.olean proofs/Spin.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Ratio.olean proofs/Ratio.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Spectroscopy.olean proofs/Spectroscopy.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Pair.olean proofs/Pair.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Periodic.olean proofs/Periodic.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Scale.olean proofs/Scale.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Twins.olean proofs/Twins.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Excitation.olean proofs/Excitation.lean
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Measurement.olean proofs/Measurement.lean
sh proofs/decisions.sh
LEAN_PATH=build/proofs "$LEAN" -o build/proofs/Robust.olean proofs/Robust.lean
LEAN="$LEAN" "${PYTHON:-python3}" -B tools/robust_proof.py
