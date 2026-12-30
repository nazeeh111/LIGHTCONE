LIGHTCONE / 0.1.0
These are the exact five binary64 design responses of the recorded CPU run.
Extract this directory next to the engine or use its full path. No Python
pickle or executable code is included. To replay and certify from the source
tree, build with make and enter

PYTHONPATH=. python3 tools/replay.py --archive greens --output build/replay.json
python3 tools/verify_projection.py --archive greens --output build/check.json
python3 tools/certify_family.py --archive greens --output build/rank.json

Array order is documented in papers/01-surface.md. Volume lifting is omitted.
Use ./lc compile --archive greens to rebuild missing lifting factors locally.
The first compiler will compare against the existing response before saving.
