#!/bin/sh
set -eu
: "${LEAN:=lean}"
: "${PYTHON:=python3}"
"$PYTHON" -B tools/decisions.py
"$LEAN" -o build/proofs/Decision.olean proofs/Decision.lean
export LEAN_PATH=build/proofs
"$LEAN" -s 65536 build/proofs/CoolingBounds.lean
"$LEAN" -s 65536 build/proofs/AntennaBounds.lean
"$PYTHON" -B tools/proof_control.py
