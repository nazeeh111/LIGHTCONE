"""Optional per-process memory and energy counters. Missing counters stay null."""

import ctypes as ct
import platform
from pathlib import Path
from time import perf_counter, process_time

from .compile import peak_bytes


class Meter:
    def __init__(self):
        self.lib = None
        path = Path(__file__).resolve().parents[1] / "build" / "meter.dylib"
        if not path.is_file():
            path = next(Path(__file__).parent.glob("_meter*.so"), path)
        if platform.system() == "Darwin" and path.exists():
            self.lib = ct.CDLL(str(path))
            self.lib.lc_meter.argtypes = [ct.POINTER(ct.c_uint64)]
            self.lib.lc_meter.restype = ct.c_int
            self.lib.lc_device.restype = ct.c_char_p
        self.reset()

    def _read(self):
        d = (ct.c_uint64 * 8)()
        ok = self.lib and self.lib.lc_meter(d) == 0
        return dict(
            rss_peak_bytes=max(peak_bytes(), d[3]),
            footprint_peak_bytes=max(d[0], d[4]) or None,
            host_ram_bytes=d[5] or None,
            cpus=d[6] or None,
            thermal=int(d[7]) if self.lib else None,
            energy_nj=d[1] if ok and d[1] else None,
        )

    def reset(self):
        self.before = self._read()
        self.time = perf_counter(), process_time()

    def read(self):
        value = self._read()
        first, last = self.before["energy_nj"], value.pop("energy_nj")
        value["process_energy_j"] = (
            (last - first) / 1e9 if first and last and last >= first else None
        )
        value["wall_s"] = perf_counter() - self.time[0]
        value["cpu_s"] = process_time() - self.time[1]
        return value
