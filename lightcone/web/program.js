'use strict';
// This deterministic command interpreter is shared by the laboratory and Node tests.
function LightconeProgram(D, S, trace) {
  const F = D.family,
    FREQ = D.frequency;
  const sum = (a) => a.reduce((x, y) => x + y, 0);
  const score = (band, w = 200, d = 15) =>
    sum(band.map((v) => w * (v[0] ** 2 + v[1] ** 2) + (d - v[2]) ** 2));
  const optimizeBand = (values, w, d) =>
    values.reduce(
      (best, v, id) => {
        const cost = score(v, w, d);
        return cost < best.cost ? { cost, id } : best;
      },
      { id: -1, cost: Infinity },
    );
  const optimal = (w, d) => optimizeBand(F.values, w, d);
  const bitsToTiles = (code) =>
    F.base.map((row, j) =>
      [...row]
        .map((c, i) => {
          const k = F.locations.findIndex(
            ([x, y]) => x === Math.min(i, 20 - i) && y === Math.min(j, 20 - j),
          );
          return k === -1 ? c : (code >> k) & 1 ? 'x' : '.';
        })
        .join(''),
    );
  const shortName = { original: 'Published', challenger: 'Optimized' };
  const match = (a, b) => a.join('') === b.join('');
  if (!match(bitsToTiles(F.winner), D.designs.challenger.tiles) || optimal(200, 15).id !== F.winner)
    throw Error('Family does not match report');
  const bytes = Uint8Array.from(atob(S.table), (x) => x.charCodeAt(0));
  const table = new Float32Array(bytes.buffer);
  if (new Uint8Array(new Uint16Array([1]).buffer)[0] !== 1) {
    const v = new DataView(bytes.buffer);
    for (let i = 0; i < table.length; i++) table[i] = v.getFloat32(4 * i, true);
  }
  if (table.length !== 4096 * 41 * 3 || !table.every(Number.isFinite))
    throw Error('Incomplete spectrum table.');

  function sample(a, b, d, ghz) {
    const denominator = (1 - a) ** 2 + b * b;
    return {
      ghz,
      s11: [a, b],
      directivity: d,
      reflection_db: 20 * Math.log10(Math.hypot(a, b)),
      impedance_ohm: [(50 * (1 - a * a - b * b)) / denominator, (100 * b) / denominator],
      objective: score([[a, b, d]]),
    };
  }
  function readings(id) {
    return Array.from({ length: 41 }, (_, i) => {
      const k = (id * 41 + i) * 3;
      return sample(table[k], table[k + 1], table[k + 2], 25 + i / 4);
    });
  }
  function branch(id) {
    if (!Number.isInteger(id) || id < 0 || id >= F.values.length)
      throw Error('Layout must be an integer from 0 to 4095.');
    if (id === F.winner) return saved('challenger');
    const band = F.values[id].map(([a, b, d], i) => sample(a, b, d, FREQ[i]));
    const samples = readings(id);
    if (id === S.hidden.worst) samples[Math.round((S.hidden.ghz - 25) * 4)] = S.hidden.direct;
    return {
      name: 'Layout ' + id,
      code: id,
      tiles: bitsToTiles(id),
      band,
      samples,
      spectrum: samples.map((m) => [m.ghz, m.reflection_db, m.directivity]),
    };
  }
  function saved(key) {
    if (!Object.hasOwn(D.designs, key))
      throw Error('Use design("original") or design("challenger").');
    return { ...D.designs[key], key, name: shortName[key], samples: S.samples[key] };
  }
  function identify(rows) {
    for (const key of Object.keys(D.designs))
      if (match(rows, D.designs[key].tiles)) return saved(key);
    const id = F.locations.reduce(
      (k, [x, y], i) => k | ((rows[20 - y][x] === 'x' ? 1 : 0) << i),
      0,
    );
    return match(rows, bitsToTiles(id)) ? branch(id) : null;
  }
  function flip(rows, x, y) {
    if (![x, y].every((n) => Number.isInteger(n) && n >= 0 && n <= 20))
      throw Error('Use tile coordinates 0 through 20.');
    if (y === 10 && Math.abs(x - 10) <= 1) throw Error('The drive and its two contacts are fixed.');
    return rows.map((row, j) =>
      [...row]
        .map((ch, i) =>
          (j === y || 20 - j === y) && (i === x || 20 - i === x) ? (ch === 'x' ? '.' : 'x') : ch,
        )
        .join(''),
    );
  }
  function execute(source) {
    let g = 30,
      tiles = D.designs.challenger.tiles,
      ranked = null,
      sheet = 0;
    if (!source.trim() || source.length > 4096)
      throw Error('Use a short program of one or more commands.');
    const program = [];
    for (const line of source.split('\n')) {
      if (!line.trim() || line.trim().startsWith('#')) continue;
      const m = line.trim().match(/^([a-z]+)\((.*)\)$/);
      if (!m) throw Error('Expected a command such as frequency(30).');
      const args = JSON.parse('[' + m[2] + ']');
      const [a, b] = args;
      if (
        m[1] === 'frequency' &&
        args.length === 1 &&
        Number.isFinite(a) &&
        a >= 25 &&
        a <= 35 &&
        Number.isInteger(a * 4)
      ) {
        g = a;
        continue;
      }
      if (m[1] === 'sheet' && args.length === 1 && Number.isFinite(a) && a >= 0 && a <= 100) {
        sheet = a;
        program.push(line);
        continue;
      }
      ranked = null;
      if (m[1] === 'design' && args.length === 1 && typeof a === 'string') tiles = saved(a).tiles;
      else if (m[1] === 'branch' && args.length === 1) tiles = branch(a).tiles;
      else if (m[1] === 'flip' && args.length === 2) tiles = flip(tiles, a, b);
      else if (
        m[1] === 'optimize' &&
        args.length === 2 &&
        Number.isFinite(a) &&
        Number.isFinite(b) &&
        a >= 0 &&
        a <= 10000 &&
        b >= 0 &&
        b <= 100
      ) {
        ranked = optimal(a, b);
        tiles = bitsToTiles(ranked.id);
      } else throw Error('Invalid command or arguments. Open ? for examples.');
      program.push(line);
    }
    let next = identify(tiles);
    let residual = null;
    const code = next?.key === 'challenger' ? F.winner : next?.code;
    if (!FREQ.includes(g) && (sheet > 0 || !next))
      throw Error('Only the five design frequencies support new materials or geometry.');
    if (code !== undefined) {
      const band = FREQ.map((v) => trace.solve(code, v, sheet));
      residual = Math.max(...band.map((m) => m.residual));
      if (sheet > 0)
        next = { name: 'Loaded ' + code, code, band, tiles, program: program.join('\n') };
      else next = { ...next, band };
    } else if (sheet > 0) throw Error('Sheet edits require a layout in the 12-group family.');
    if (ranked && sheet > 0)
      throw Error('Optimization uses ideal metal. Remove the sheet command.');
    return { next, g, tiles, program, ranked, residual };
  }
  return {
    execute,
    branch,
    score,
    optimal,
    optimizeBand,
    bitsToTiles,
    saved,
    shortName,
    sum,
    readings,
  };
}
if (typeof module !== 'undefined') module.exports = LightconeProgram;
