/* Exact eliminations of the stored binary64 trace, evaluated in floating point.
 * The coefficients are interleaved real/imaginary pairs in row-major order.
 * No WebAssembly, network access or remote execution is required. */
'use strict';
function LightconeTrace(bundle) {
  const n = bundle.controllers.length + 2,
    cache = new Map();
  function matrix(ghz) {
    if (!cache.has(ghz)) {
      const source = bundle.matrices[String(ghz)];
      if (!source) throw Error('Frequency is not in the stored response.');
      const bytes = Uint8Array.from(atob(source), (c) => c.charCodeAt(0));
      if (bytes.length !== 16 * n * n) throw Error('Incomplete projected matrix.');
      const values = new Float64Array(bytes.buffer);
      if (new Uint8Array(new Uint16Array([1]).buffer)[0] !== 1) {
        const data = new DataView(bytes.buffer);
        for (let i = 0; i < values.length; i++) values[i] = data.getFloat64(8 * i, true);
      }
      if (!values.every(Number.isFinite)) throw Error('Nonfinite operator.');
      cache.set(ghz, values);
    }
    return cache.get(ghz);
  }

  function solve(code, ghz, sheet = 0) {
    if (
      !Number.isInteger(code) ||
      code < 0 ||
      code > 4095 ||
      !Number.isFinite(sheet) ||
      sheet < 0 ||
      sheet > 100
    )
      throw Error('Use a valid layout number and a sheet resistance from 0 to 100 Ω.');
    const m = matrix(ghz);
    const ids = [];
    for (let i = 0; i < n - 2; i++) if (code & bundle.controllers[i]) ids.push(i);
    const k = ids.length,
      stride = 2 * (k + 1),
      A = new Float64Array(k * stride);
    let norm = 0;
    for (let i = 0; i < k; i++) {
      const row = 2 * ids[i] * n;
      for (let j = 0; j < k; j++) {
        const src = row + 2 * ids[j],
          dst = i * stride + 2 * j;
        A[dst] = m[src] - (i === j ? sheet / 18000 : 0);
        A[dst + 1] = m[src + 1];
        norm = Math.max(norm, Math.abs(A[dst]), Math.abs(A[dst + 1]));
      }
      A[i * stride + 2 * k] = -m[row + 2 * (n - 2)];
      A[i * stride + 2 * k + 1] = -m[row + 2 * (n - 2) + 1];
    }
    for (let i = 0; i < k; i++) {
      let pivot = i,
        peak = -1;
      const a = i * stride;
      for (let r = i; r < k; r++) {
        const j = r * stride + 2 * i,
          len = A[j] * A[j] + A[j + 1] * A[j + 1];
        if (len > peak) {
          peak = len;
          pivot = r;
        }
      }
      if (!(Math.sqrt(peak) > 1e-12 * norm))
        throw Error('Unresolved pivot in the reduced problem.');
      if (i !== pivot)
        for (let j = 2 * i; j < stride; j++) {
          const b = pivot * stride + j,
            x = A[a + j];
          A[a + j] = A[b];
          A[b] = x;
        }
      const u = A[a + 2 * i] / peak,
        v = -A[a + 2 * i + 1] / peak;
      for (let j = 2 * i + 2; j < stride; j += 2) {
        const x = A[a + j],
          y = A[a + j + 1];
        A[a + j] = x * u - y * v;
        A[a + j + 1] = x * v + y * u;
      }
      for (let r = i + 1; r < k; r++) {
        const row = r * stride,
          x = A[row + 2 * i],
          y = A[row + 2 * i + 1];
        for (let j = 2 * i + 2; j < stride; j += 2) {
          A[row + j] -= x * A[a + j] - y * A[a + j + 1];
          A[row + j + 1] -= x * A[a + j + 1] + y * A[a + j];
        }
      }
    }
    const j = new Float64Array(2 * k);
    for (let i = k - 1; i >= 0; i--) {
      const r = i * stride;
      let x = A[r + 2 * k],
        y = A[r + 2 * k + 1];
      for (let a = i + 1; a < k; a++) {
        x -= A[r + 2 * a] * j[2 * a] - A[r + 2 * a + 1] * j[2 * a + 1];
        y -= A[r + 2 * a] * j[2 * a + 1] + A[r + 2 * a + 1] * j[2 * a];
      }
      j[2 * i] = x;
      j[2 * i + 1] = y;
    }
    function apply(i) {
      const row = 2 * n * i;
      let x = m[row + 2 * (n - 2)],
        y = m[row + 2 * (n - 2) + 1];
      for (let a = 0; a < k; a++) {
        const idx = row + 2 * ids[a],
          u = m[idx],
          v = m[idx + 1];
        x += u * j[2 * a] - v * j[2 * a + 1];
        y += u * j[2 * a + 1] + v * j[2 * a];
      }
      return [x, y];
    }
    let residual = 0,
      rhs = 0;
    for (let i = 0; i < k; i++) {
      const [x, y] = apply(ids[i]),
        src = 2 * (n * ids[i] + n - 2);
      residual = Math.max(
        residual,
        Math.hypot(x - (j[2 * i] * sheet) / 18000, y - (j[2 * i + 1] * sheet) / 18000),
      );
      rhs = Math.max(rhs, Math.hypot(m[src], m[src + 1]));
    }
    const relative = k ? residual / rhs : 0;
    if (!(relative < 1e-8)) throw Error('Surface residual exceeds tolerance.');
    const [x, y] = apply(n - 2).map((u) => -4500 * u),
      [a, b] = apply(n - 1);
    const denom = (x + 50) ** 2 + y * y;
    const s = [1 - (100 * (x + 50)) / denom, (100 * y) / denom];
    const wave = (2 * Math.PI * ghz * 1e9) / 299792457.9998211;
    const I = 2 / (6000 * 18000);
    const D = (wave * wave * (a * a + b * b)) / (4 * Math.PI * 376.7303134118051 * I * I * x);
    const S = Math.hypot(...s);
    if (!(x > 0 && Number.isFinite(D) && S > 0 && S < 1 + 1e-7))
      throw Error('Non-passive projection.');
    return {
      ghz,
      impedance_ohm: [x, y],
      s11: s,
      directivity: D,
      reflection_db: 20 * Math.log10(S),
      objective: 200 * S * S + (15 - D) ** 2,
      residual: relative,
      edges: k,
      sheet_ohm: sheet,
    };
  }
  return { solve };
}
if (typeof module !== 'undefined') module.exports = LightconeTrace;
