"""Replay portable thermal, continuum or quantum evidence with the Python standard library."""

import argparse
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

if __package__:
    from . import (
        verify_atlas,
        verify_budget,
        verify_heat,
        verify_inverse,
        verify_lattice,
        verify_layers,
        verify_offsets,
        verify_periodic,
        verify_sensor,
        verify_spectral,
        verify_spectroscopy,
        verify_spin,
    )
else:
    import verify_atlas
    import verify_budget
    import verify_heat
    import verify_inverse
    import verify_lattice
    import verify_layers
    import verify_offsets
    import verify_periodic
    import verify_sensor
    import verify_spectral
    import verify_spectroscopy
    import verify_spin

HANDLERS = {
    "lightcone.binary-power/1": verify_layers.verify,
    "lightcone.measurements/1": verify_sensor.verify,
    "lightcone.scale-atlas/1": verify_atlas.verify,
    "lightcone.uniform-offsets/1": verify_offsets.verify,
    "lightcone.periodic-pair/1": verify_periodic.verify,
    "lightcone.spin-resolution/1": verify_spectroscopy.verify_resolution,
    "lightcone.spin-spectrum/1": verify_spectroscopy.verify,
    "lightcone.spin-family/1": verify_spin.verify_family,
    "lightcone.spin-crossing/1": verify_spin.verify_crossing,
    "lightcone.spin-evidence/1": verify_spin.verify,
    "lightcone.inverse-evidence/1": verify_inverse.verify,
    "lightcone.heat-evidence/1": verify_heat.verify,
    "lightcone.sparse-heat-evidence/1": verify_lattice.verify,
    "lightcone.spectral-evidence/1": verify_spectral.verify,
    "lightcone.budget/1": verify_budget.verify,
}


def replay(receipt, world=None):
    if "schema" not in receipt and "evidence" in receipt:
        receipt = receipt["evidence"]
    check = HANDLERS.get(receipt["schema"])
    if check is None:
        raise ValueError("not a supported evidence file")
    data = receipt["world"] if world is None else world
    claim = check(data, receipt)
    result = dict(
        binding="embedded input only" if world is None else "independent input matched",
        law=data["law"],
        status=claim.get("status", "certified"),
        checked=claim,
    )
    if receipt["schema"] == "lightcone.uniform-offsets/1":
        result["verification_scope"] = (
            "Spatially constant, additive real permittivity offsets. The reversal test concerns the sign alone."
        )
    if receipt["schema"] == "lightcone.scale-atlas/1":
        result["verification_scope"] = (
            "Only the marked regions of the moving periodic Maxwell model are certified. "
            "The search trace records the proposal cost and is outside the proof."
        )
    if receipt["schema"] == "lightcone.periodic-pair/1":
        result["verification_scope"] = (
            "Continuous periodic Maxwell model or specified Galerkin cutoffs, bounded real permittivity errors, fixed positive loss."
        )
    if receipt["schema"].startswith("lightcone.spin"):
        result["verification_scope"] = (
            "Moment evidence and positive bounds only. Execution history is unaudited. "
            "Unresolved means no positive statement was made."
        )
    if "center" in claim and claim["radius"] is not None:
        mid = Fraction(claim["center"])
        radius = Fraction(claim["radius"])
        bounds = mid - radius, mid + radius
    elif (
        receipt["schema"]
        in (
            "lightcone.inverse-evidence/1",
            "lightcone.spin-evidence/1",
            "lightcone.spin-resolution/1",
            "lightcone.spin-crossing/1",
            "lightcone.spin-family/1",
        )
        and claim.get("interval") is not None
    ):
        bounds = tuple(map(Fraction, claim["interval"]))
    else:
        bounds = None
    if bounds:
        try:
            lo = math.nextafter(float(bounds[0]), -math.inf)
            hi = math.nextafter(float(bounds[1]), math.inf)
        except OverflowError:
            return result  # Keep the exact interval when no finite display exists.
        if math.isfinite(lo) and math.isfinite(hi):
            result["display_interval"] = [lo, hi]
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipt", type=Path)
    p.add_argument("--world", type=Path, help="pin a separately supplied experiment")
    args = p.parse_args()
    try:
        world = json.loads(args.world.read_text()) if args.world else None
        result = replay(json.loads(args.receipt.read_text()), world)
        print(json.dumps(result, indent=2, allow_nan=False))
        return 0 if result["status"] == "certified" else 2
    except (
        ArithmeticError,
        OSError,
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        AttributeError,
    ) as exc:
        print(json.dumps(dict(status="invalid", error=str(exc))), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
