"""Physical grids for testing the fixed antenna feed and material pattern."""

from math import ceil, log

from .box import Box

GRIDS = {
    "nominal": (3, 3, 25, 0),
    "outward": (3, 3, 25, 8),
    "depth": (3, 3, 49, 0),
    "along": (5, 3, 25, 0),
    "across": (3, 5, 25, 0),
    "plane": (5, 5, 25, 0),
    "all": (5, 5, 41, 0),
    "seven": (7, 7, 57, 0),
}


def mesh(spec):
    """Refine the given axes, keeping lengths, feed width and maximum exterior step fixed."""
    if (
        type(spec) not in (list, tuple)
        or any(type(v) is not int for v in spec)
        or tuple(spec) not in GRIDS.values()
    ):
        raise ValueError("choose a documented mesh preset")
    x, y, z, extra = spec
    cells = (21 * x, 21 * y, z)
    base = Box()
    h = tuple(a * step / b for a, b, step in zip(base.cells, cells, base.step))
    pad = tuple(
        p + extra + ceil(log(a / b, 1.2) - 1e-9) for p, a, b in zip(base.padding, base.step, h)
    )
    return Box(cells=cells, step=h, padding=pad)


def resolution(doc):
    name = doc.get("grid", "nominal")
    if type(name) is not str or name not in GRIDS:
        raise ValueError("choose a grid from " + ", ".join(GRIDS))
    params = GRIDS[name]
    # The default preserves the exact binary64 step of the released 0.2.0 case.
    box = Box() if name == "nominal" else mesh(params)
    return box, params[:2]


def grid_plan(doc):
    box, (a, b) = resolution(doc)
    return dict(
        preset=doc.get("grid", "nominal"),
        cells_per_tile=[a, b],
        substrate_cells=list(box.cells),
        padded_cells=list(box.shape),
        spacing_mm=[v * box.dx * 1000 for v in box.step],
        electric_components=box.unknowns,
    )
