"""Portable problem descriptions. No source strings are evaluated."""

import json
import math
from pathlib import Path

import numpy as np

from .antenna import FREQUENCIES, Board
from .atlas import discover_scales
from .atlas import validate as validate_scales
from .compile import Archive
from .inverse import InverseSession
from .layers import compare_layers, validate_binary
from .linewidth import resolve_linewidth
from .meter import Meter
from .periodic import PeriodicPair, compare_periodic
from .ports import LinearWorld
from .sensor import design_measurements, scenarios
from .spectral import SpectralSession
from .spin import SpinSession, first_crossing
from .spin_family import solve_spin_family
from .spin_spectrum import Spectroscopy
from .thermal import read_patch, solve_heat
from .validate import full_check
from .wave import WaveWorld

LAWS = {
    "binary_maxwell": (
        "(curl curl - binary permittivity + i loss) E = b exp(i q dot x)",
        "eliminate every other wave and bound its effect from slab balance and section mixing",
    ),
    "periodic_measurements": (
        "choose the larger Maxwell power with an unknown periodic permittivity",
        "check all worlds, then minimize observation cutoff and worst-case threshold bits",
    ),
    "periodic_scales": (
        "(curl curl - permittivity(K) + i loss) E = b, K >= 113",
        "discover sign changes by moving Fourier supports, prove entire families by quartic bounds",
    ),
    "periodic_maxwell": (
        "(curl curl - permittivity + i loss) E = b on the 3D torus",
        "compare dissipated powers by complementary real trials and exact Fourier residuals",
    ),
    "spin_family": (
        "first Pauli correlation threshold across binary Hamiltonian edits",
        "split assignments only on terms meeting the noncommuting moment prefix",
    ),
    "spin_resolution": (
        "inf eta > 0 with max_w (sum_k |p_k(w+i eta)|^2/h_k)^(-1) <= tolerance",
        "search linewidth, verify an adverse frequency below and an entire band above",
    ),
    "spin_spectrum": (
        "R(w) = integral eta^2 / ((lambda-w)^2+eta^2) d mu(lambda)",
        "integer Pauli commutators, orthogonal resolvent bounds and continuous peak isolation",
    ),
    "spin_crossing": (
        "first t > 0 with Tr(O(t) O) / 2^N = threshold",
        "increase the commutator order until a strict derivative and two endpoint bounds hold",
    ),
    "spin_chain": (
        "dO/dt = i[H,O], C(t) = Tr(O(t) O) / 2^N",
        "sparse local Pauli moments, finite Jacobi chain and uniform spectral remainder",
    ),
    "identify_reaction": (
        "−div(K grad u) + (m(x) + t C(x)) u = f(x), observe u(x*)",
        "uniform polynomial response with an infinite residual and a strict derivative bound",
    ),
    "sine_diffusion": (
        "−div(K grad u) + m(x)u = f(x)",
        "adaptive Fourier support with an infinite residual bound",
    ),
    "sparse_heat": (
        "6u + m u − sum(neighbors) = f",
        "infinite cubic lattice with grounded images and passive exterior bounds",
    ),
    "steady_heat": ("6u + m u − sum(neighbors) = f", "integer residual and maximum principle"),
    "wave": (
        "u(t+1) = (2−d)u(t) − (1−d)u(t−1) + c² Δu(t) + port loads",
        "cone intersection and causal port convolution",
    ),
    "linear_ports": (
        "(K + U diag(a) Vᵀ)x = b",
        "eliminate the fixed operator and differentiate the remaining system",
    ),
    "patterned_substrate": (
        "curl μ⁻¹ curl E − ω² ε(x) E = −iωJ",
        "constrain the conductors in air and iterate on the nonuniform volume polarization",
    ),
    "substrate_antenna": (
        "curl μ⁻¹ curl E − ω² ε E = −iωJ",
        "fold mirror sectors and close the ground after eliminating the air and substrate",
    ),
}


def _triplet(v):
    if not (type(v) in (tuple, list) and len(v) == 3 and all(type(q) is int for q in v)):
        raise ValueError("expected three integer coordinates")
    return tuple(v)


def _number(x):
    if type(x) not in (float, int) or not math.isfinite(x):
        raise ValueError("expected a finite number")
    return x


def field(spec, shape):
    if type(spec) is not dict:
        return np.full(shape, _number(spec))
    if set(spec) - {"fill", "blocks"}:
        raise ValueError("unknown field property")
    out = np.full(shape, _number(spec["fill"]), dtype=float)
    for block in spec.get("blocks", []):
        if set(block) != {"lo", "hi", "value"}:
            raise ValueError("expected lo, hi and value")
        lo, hi = _triplet(block["lo"]), _triplet(block["hi"])
        if not all(0 <= a < b <= n for a, b, n in zip(lo, hi, shape)):
            raise ValueError("block outside volume")
        out[tuple(slice(a, b) for a, b in zip(lo, hi))] = _number(block["value"])
    return out


def _port(idx, n):
    if type(idx) is not int or not 0 <= idx < n:
        raise ValueError("invalid port number")
    return idx


def _sample_wave(doc):
    expected = {
        "schema",
        "law",
        "shape",
        "boundary",
        "steps",
        "ports",
        "speed2",
        "damping",
        "drive",
        "sweep",
        "observation",
        "tolerance",
    }
    if (
        set(doc) - expected - {"displacement", "velocity"}
        or not expected <= doc.keys()
        or doc["boundary"] != "dirichlet_zero"
    ):
        raise ValueError("invalid wave world")
    shape = _triplet(doc["shape"])
    if min(shape) < 1 or math.prod(shape) > 2**25:
        raise ValueError("invalid portable wave grid")
    T = doc["steps"]
    P = len(doc["ports"])
    spec = doc["sweep"]
    B = spec["count"]
    if (
        type(B) is not int
        or type(T) is not int
        or not 1 <= B <= 65536
        or not 1 <= T <= 20000
        or T * P * B > 2**26
        or set(spec) != {"count", "stiffness", "port", "cubic"}
    ):
        raise ValueError("invalid experiment size or sweep")
    initial = {k: field(doc[k], shape) for k in ["displacement", "velocity"] if k in doc}
    w = WaveWorld(
        shape, doc["ports"], T, field(doc["speed2"], shape), field(doc["damping"], shape), **initial
    )
    drive = np.zeros((T, P))
    t = np.arange(T)
    for term in doc["drive"]:
        p = _port(term["port"], P)
        if term["kind"] == "burst" and set(term) == {
            "port",
            "kind",
            "width",
            "center",
            "radians_per_step",
            "amplitude",
        }:
            if _number(term["width"]) <= 0:
                raise ValueError("expected positive envelope width")
            drive[:, p] += (
                _number(term["amplitude"])
                * np.sin(_number(term["radians_per_step"]) * t)
                * np.exp(-(((t - _number(term["center"])) / term["width"]) ** 2))
            )
        elif (
            term["kind"] == "samples"
            and set(term) == {"kind", "port", "values"}
            and len(term["values"]) == T
        ):
            drive[:, p] += [_number(x) for x in term["values"]]
        else:
            raise ValueError("invalid drive program")
    a, b = spec["stiffness"]
    k = np.zeros((1, P, B))
    cubic = np.zeros((1, P, 1))
    p = _port(spec["port"], P)
    k[0, p] = np.linspace(_number(a), _number(b), B)
    cubic[0, p] = _number(spec["cubic"])
    sensor = _port(doc["observation"]["port"], P)
    if (
        set(doc["observation"]) != {"port", "quantity"}
        or doc["observation"]["quantity"] != "sum_squared"
    ):
        raise ValueError("unknown wave observation")
    return w, drive, k, cubic, sensor, p


def layouts():
    # Portable resources shared by the CLI, wheel and static laboratory.
    path = Path(__file__).with_name("web") / "layouts.json"
    return json.loads(path.read_text())


def layout(spec, flips=()):
    b = Board()
    a = b.parse(layouts()[spec] if isinstance(spec, str) else spec)
    for pair in flips:
        a = b.flip(a, *pair)
    return a


def plan(doc):
    if type(doc) is not dict or doc.get("schema") != "lightcone/1" or doc.get("law") not in LAWS:
        raise ValueError("expected a lightcone/1 world with a supported law")
    law = doc["law"]
    equation, method = LAWS[law]
    if law == "binary_maxwell":
        validate_binary(doc)
        return dict(
            law=law,
            equation=equation,
            method=method,
            minimum_slabs=doc["slabs"],
            retained_components=3,
        )
    if law == "periodic_measurements":
        return dict(
            law=law,
            equation=equation,
            method=method,
            alternatives=len(scenarios(doc)),
            observation_cutoff_limit=doc["limit"],
        )
    if law == "periodic_scales":
        pair = validate_scales(doc)
        return dict(
            law=law,
            equation=equation,
            method=method,
            minimum_pattern=113,
            trial_mode_budget=pair.limit,
            node_budget=doc["max_nodes"],
        )
    if law == "periodic_maxwell":
        pair = PeriodicPair.read(doc)
        return dict(
            law=law,
            equation=equation,
            method=method,
            trial_mode_budget=pair.limit,
            cutoff=pair.cutoff if pair.cutoff is not None else "continuum",
            observation="dissipated power difference at fixed impressed drive",
        )
    if law == "wave" and doc["sweep"]["count"] <= len(doc["ports"]):
        method = "direct grid, fewer experiments than impulse columns"
    if law == "substrate_antenna" and doc.get("mirror", True) is False:
        method = "couple four mirror sectors through changed edges, expand globally for wide edits"
    if law == "steady_heat":
        method = "grow an adjoint patch until the exact residual bound is sufficient"
    if law == "patterned_substrate":
        from .refinement import grid_plan

        return dict(law=law, equation=equation, method=method, grid=grid_plan(doc))
    return dict(law=law, equation=equation, method=method)


class Laboratory:
    """A reusable, thread-confined session. A stateless call is Laboratory().run(spec)."""

    def __init__(self, archive="work/greens", workers=4):
        if type(workers) is not int or not 1 <= workers <= 64:
            raise ValueError("expected 1..64 CPU workers")
        self.archive = Archive(archive)
        self.workers = workers
        self.wave = None
        self.patch = None
        self.shared = None
        self.volume = None
        self.spectral = SpectralSession()
        self.spin = SpinSession()
        self.spectroscopy = Spectroscopy()
        self.inverse = InverseSession()

    def run(self, doc):
        meter = Meter()
        info = plan(doc)
        law = info["law"]
        if law == "binary_maxwell":
            receipt = compare_layers(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "periodic_measurements":
            receipt = design_measurements(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "periodic_scales":
            receipt = discover_scales(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "periodic_maxwell":
            receipt = compare_periodic(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "spin_family":
            receipt = solve_spin_family(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "spin_crossing":
            receipt = first_crossing(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "spin_resolution":
            receipt = resolve_linewidth(doc, self.spectroscopy)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "spin_spectrum":
            receipt = self.spectroscopy.run(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "spin_chain":
            receipt = self.spin.run(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "identify_reaction":
            receipt = self.inverse.run(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "sine_diffusion":
            receipt = self.spectral.run(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "sparse_heat":
            from .lattice import solve_lattice

            receipt = solve_lattice(doc)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        elif law == "steady_heat":
            receipt = solve_heat(doc, prior=self.patch)
            self.patch = read_patch(receipt)
            result = dict(status=receipt["claim"]["status"], evidence=receipt)
        else:
            tol = _number(doc["tolerance"])
            if tol < 0:
                raise ValueError("negative tolerance")
            if law == "wave":
                result = self._waves(doc, tol)
            elif law == "patterned_substrate":
                result = self._material(doc, tol)
            elif law == "substrate_antenna":
                result = self._board(doc, tol)
            else:
                result = self._linear(doc, tol)
        return dict(plan=info, **result, counters=meter.read())

    def _waves(self, doc, tol):
        w, d, k, c, sensor, p = _sample_wave(doc)
        B = k.shape[-1]

        def full(i):
            return w.direct(d, k[0, :, i], c[0, :, 0])

        if B <= len(w.ports):
            y = np.stack([full(i) for i in range(B)], axis=-1)
            physical = dict(route="full grid", cell_updates=int(B * w.steps * math.prod(w.shape)))
        else:
            op = w.compile(previous=self.wave)
            y = op.solve(d, k, c, self.workers)
            self.wave = (w, op)
            physical = dict(
                route="finite cones",
                rebuilt_columns=list(op.columns),
                cell_updates=op.updates + op.initial_updates,
                unpruned_impulses=op.dense_updates,
            )
        energies = (y[:, sensor, :] ** 2).sum(0)
        best = int(np.argmax(energies))
        fresh = full(best)
        gap = float(np.max(abs(fresh - y[:, :, best])))
        return dict(
            status="checked" if gap <= tol else "unresolved",
            execution=physical,
            comparison="selected trajectory against direct time stepping",
            checked_index=best,
            max_abs_difference=gap,
            stiffness=float(k[0, p, best]),
            value=float(energies[best]),
            values=energies.tolist(),
            trace=y[:, sensor, best].tolist(),
        )

    def _linear(self, doc, tol):
        expected = {
            "schema",
            "law",
            "matrix",
            "load",
            "actuators",
            "observers",
            "edits",
            "tolerance",
        }
        if set(doc) - expected - {"sensors"} or not expected <= doc.keys():
            raise ValueError("unrecognized linear system")

        def a(key):
            return np.asarray(doc[key], dtype=float)

        w = LinearWorld(
            a("matrix"),
            a("load"),
            a("actuators"),
            a("observers"),
            a("sensors") if "sensors" in doc else None,
        )
        r = w.compile()
        edits = a("edits")
        if edits.ndim != 2 or not len(edits):
            raise ValueError("expected one or more edit rows")
        y, c, J = r.solve(edits, derivative=True)
        residual = max(w.residual(w.recover(control), x) for x, control in zip(edits, c))
        return dict(
            status="checked" if residual <= tol else "unresolved",
            max_relative_residual=residual,
            outputs=y.tolist(),
            jacobians=J.tolist(),
        )

    def _material(self, doc, tol):
        from .dielectric import fabric
        from .refinement import resolution
        from .volume import VolumeSolver

        if set(doc) - {"grid"} != {
            "schema",
            "law",
            "layout",
            "ghz",
            "pattern",
            "start_eps",
            "end_eps",
            "strength",
            "tolerance",
        }:
            raise ValueError("expected a patterned substrate experiment")
        frequency = _number(doc["ghz"])
        if not frequency > 0 or not tol > 0:
            raise ValueError("positive frequency and comparison tolerance required")
        tiles = layout(doc["layout"])
        box, pitch = resolution(doc)
        material = fabric(
            box,
            doc["pattern"],
            doc["start_eps"],
            doc["end_eps"],
            doc["strength"],
            cells_per_tile=pitch,
        )
        key = (box, pitch, frequency, tiles.tobytes())
        reused = self.volume is not None and self.volume[0] == key
        if reused:
            _, solver, initial = self.volume
        else:
            self.volume = None
            solver = VolumeSolver(box, frequency, tiles, cells_per_tile=pitch)
            initial = None
        result = solver.solve(material, initial=initial, tol=min(2e-11, max(tol * 0.01, 2e-14)))
        self.volume = (key, solver, result.state)
        gap = max(*result.checks.values(), result.residual)
        sensitivity = result.power_gradient.sum(2).reshape(21, pitch[0], 21, pitch[1]).sum((1, 3))
        return dict(
            status="checked" if gap <= tol else "unresolved",
            measurements=result.metrics,
            checks=result.checks,
            largest_check=gap,
            volume_residual=result.residual,
            iterations=result.iterations,
            reused_air_and_metal=reused,
            power_gradient_by_column=sensitivity.T[::-1].tolist(),
        )

    def _board(self, doc, tol):
        expected = {"schema", "law", "layout", "frequencies_ghz", "tolerance"}
        if set(doc) - expected - {"flips", "mirror"} or not expected <= doc.keys():
            raise ValueError("unrecognized antenna option")
        mirrored = doc.get("mirror", True)
        if type(mirrored) is not bool:
            raise ValueError("mirror must be true or false")
        base = layout(doc["layout"])
        a = base.copy()
        for x, y in doc.get("flips", []):
            if mirrored:
                a = Board().flip(a, x, y)
            else:
                if type(x) is not int or type(y) is not int or not 0 <= x < 21 or not 0 <= y < 21:
                    raise ValueError("tile outside the board")
                a[y, x] ^= True
        gs = doc["frequencies_ghz"]
        if not gs or len(gs) != len(set(gs)) or any(_number(g) not in FREQUENCIES for g in gs):
            raise ValueError("choose distinct compiled antenna frequencies")
        records = []
        for g in gs:
            if mirrored:
                data = self.archive.response(g, True)
                records.append(full_check(data, a, self.archive.box))
                del data
            else:
                from .asymmetric import SharedBoard

                if (
                    self.shared is None
                    or self.shared.ghz != g
                    or not np.array_equal(self.shared.reference, base)
                ):
                    self.shared = SharedBoard(self.archive.path, g, base)
                records.append(self.shared.solve(a, verify=True))
        if mirrored:
            gap = max(
                x[k]
                for x in records
                for k in [
                    "relative_rhs",
                    "relative_field",
                    "far_relative",
                    "cross_relative",
                    "voltage_relative",
                    "pec_max_over_port",
                ]
            )
        else:
            gap = max(
                max(*x["checks"].values(), x["free_current_error"], x["relative_metal_field"])
                for x in records
            )
        return dict(
            status="checked" if gap <= tol else "unresolved",
            checks=records,
            tiles=["".join("x" if b else "." for b in row) for row in a[::-1]],
            largest_check=gap,
            objective=sum(r["measurements"]["objective"] for r in records),
        )


def run(doc, **options):
    return Laboratory(**options).run(doc)
