'use strict';
// These are display computations. The JSON export retains the original
// rational witness or a runnable physical input for a fresh field solve.
function ExperimentModels(data) {
  const { material, switches } = data;
  const { numerator, denominator } = material.projection.display;
  if (
    material.band.length !== 41 ||
    switches.claim.configurations !== 4096 ||
    numerator.length !== denominator.length ||
    denominator.some((x) => !(x > 0))
  ) {
    throw Error('Invalid experimental records');
  }
  function power(t) {
    if (!Number.isFinite(t) || t < 0 || t > 1) throw RangeError('Enter a strength from 0 to 1');
    // Evaluate in the smaller of the two projective coordinates.
    const flip = t > 0.5,
      u = flip ? (1 - t) / t : t / (1 - t);
    let a = 0,
      b = 0;
    for (let i = 0; i < numerator.length; i++) {
      const j = flip ? i : numerator.length - 1 - i;
      a = a * u + numerator[j];
      b = b * u + denominator[j];
    }
    if (!(b > 0 && a > 0)) throw Error('Unresolved material estimate');
    return a / b;
  }
  function experiment(t) {
    power(t);
    const doc = material.physical;
    return { ...doc, layout: doc.layout.slice(), pattern: doc.pattern.slice(), strength: t };
  }
  function real(fraction) {
    const [x, y = '1'] = fraction.split('/');
    // Display only. Decimal strings remain intact in exported certificates.
    return Number(x) / Number(y);
  }
  const reps = switches.records;
  const lookup = new Int32Array(4096);
  lookup.fill(-1);
  for (const [index, r] of reps.entries()) {
    const bits = Number(r.code),
      fixed = Number(r.fixed);
    for (let c = 0; c < 4096; c++)
      if (!((c ^ bits) & fixed)) {
        if (lookup[c] !== -1) throw Error('Overlapping switch classes');
        lookup[c] = index;
      }
  }
  if (lookup.includes(-1)) throw Error('Incomplete switch partition');
  const row = (code) => {
    if (!Number.isInteger(code) || code < 0 || code >= 4096)
      throw RangeError('Enter a 12-bit code');
    return reps[lookup[code]];
  };
  function crossing(code) {
    const r = row(code);
    const base = switches.world.event,
      source = base.world;
    const chosen = switches.world.switches.filter((_, j) => ((code >> j) & 1) !== 0);
    const world = { ...source, edits: [...source.edits, ...chosen] };
    const input = { ...base, world };
    const proof = {
      schema: 'lightcone.spin-evidence/1',
      world: { ...world, max_order: r.order, horizon: r.horizon },
      witness: r.witness,
      claim: r.observation,
    };
    return {
      schema: 'lightcone.spin-crossing/1',
      world: input,
      evidence: proof,
      claim: r.crossing,
    };
  }
  function response(code) {
    const r = row(code);
    const times = r.crossing.interval.map(real);
    const tmax = real(r.horizon);
    const c = r.witness.coefficients.map((v) => Number(v) / 2 ** r.witness.precision);
    const center = switches.world.event.world.probe.site;
    return {
      code,
      order: r.order,
      index: lookup[code],
      horizon: tmax,
      times,
      protected: r.crossing.protected_sites.map((x) => x - center),
      fixed: Number(r.fixed),
      words: r.witness.words.at(-1),
      at(t) {
        if (!Number.isFinite(t) || t < 0 || t > tmax) throw RangeError('Time outside the witness');
        const u = (t / tmax) ** 2;
        let y = 0;
        for (let i = c.length - 1; i >= 0; i--) y = u * y + c[i];
        return y;
      },
    };
  }
  // Clenshaw recurrence on [-1,1]. The two coefficient tables have
  // the same omitted power of two. It cancels in their ratio.
  function spectrum(grid = 'nominal') {
    const source = material.spectra[grid];
    if (
      !source ||
      source.schema !== 'lightcone.cosine-surface/1' ||
      source.grid !== grid ||
      source.band_ghz.join(',') !== '25,35'
    )
      throw Error('Unknown spectrum');
    const { p, d } = source.factors;
    if (
      !p.length ||
      p.length !== d.length ||
      !p[0].length ||
      p.length > 65 ||
      p[0].length > 129 ||
      [...p, ...d].some((row) => row.length !== p[0].length || !row.every(Number.isSafeInteger))
    )
      throw Error('Invalid spectrum');
    function evaluate(c, x) {
      let a = 0,
        b = 0;
      for (let k = c.length - 1; k >= 1; k--) {
        const next = 2 * x * a - b + c[k];
        b = a;
        a = next;
      }
      return x * a - b + c[0];
    }
    function project(g) {
      if (!Number.isFinite(g) || g < 25 || g > 35) throw RangeError('Frequency outside 25–35 GHz');
      const x = (g - 30) / 5,
        left = p.map((row) => evaluate(row, x)),
        right = d.map((row) => evaluate(row, x));
      return function (t) {
        if (!Number.isFinite(t) || t < 0 || t > 1) throw RangeError('Strength outside [0,1]');
        const y = 2 * t - 1,
          denominator = evaluate(right, y),
          ratio = evaluate(left, y) / denominator;
        if (!(denominator > 0) || !Number.isFinite(ratio)) throw Error('Unresolved reflection');
        return ratio;
      };
    }
    const decibels = (p) => 10 * Math.log10(Math.max(1e-10, p));
    function sweep(n) {
      if (!Number.isInteger(n) || n < 2 || n > 4097) throw RangeError('Invalid frequency count');
      const axis = Array.from({ length: n }, (_, i) => 25 + (10 * i) / (n - 1));
      const nodes = axis.map(project);
      return {
        slice(t) {
          return nodes.map((f, i) => [axis[i], decibels(f(t))]);
        },
        raster(buffer, h) {
          if (!Number.isInteger(h) || h < 2 || buffer.length !== n * h * 4)
            throw RangeError('Incorrect image dimensions');
          const stops = [
            [19, 25, 50],
            [41, 55, 121],
            [19, 121, 148],
            [85, 200, 197],
            [235, 164, 88],
            [237, 96, 80],
          ];
          for (let j = 0; j < h; j++) {
            const t = j / (h - 1);
            for (let i = 0; i < n; i++) {
              const v = Math.max(0, Math.min(5, (decibels(nodes[i](t)) + 30) / 5));
              const k = Math.min(4, Math.floor(v)),
                w = v - k,
                a = 4 * (j * n + i);
              for (let q = 0; q < 3; q++)
                buffer[a + q] = Math.round(stops[k][q] * (1 - w) + stops[k + 1][q] * w);
              buffer[a + 3] = 255;
            }
          }
        },
      };
    }
    return {
      grid,
      project,
      sweep,
      decibels,
      experiment(g, t) {
        project(g)(t);
        return { ...experiment(t), ghz: g, grid };
      },
    };
  }
  const instruments = [];
  function instrument(index) {
    if (!Number.isInteger(index) || index < 0 || index > 2)
      throw RangeError('Unknown spectrum experiment');
    if (instruments[index]) return instruments[index];
    const receipt = data.lines[index];
    const { world, witness, claim } = receipt;
    const { low, denominator, gap } = witness.curve;
    if (
      receipt.schema !== 'lightcone.spin-spectrum/1' ||
      world.band.join(',') !== '0,8' ||
      low.length !== denominator.length ||
      !low.length ||
      low.length > 32 ||
      real(world.tolerance) !== 0.000025
    )
      throw Error('Invalid spin spectrum');
    const p = low.map(BigInt),
      d = denominator.map(BigInt),
      g = BigInt(gap);
    // Rational Horner evaluation at w=k/128. Both polynomials share
    // the same denominator. Expand to decimal endpoints only at the end.
    const unit = 10000000000n;
    function at(k) {
      if (!Number.isInteger(k) || k < 0 || k > 1024) throw RangeError('Unknown frequency');
      const square = BigInt(k * k);
      let a = p.at(-1),
        b = d.at(-1),
        base = 1n;
      for (let i = p.length - 2; i >= 0; i--) {
        base *= 16384n;
        a = a * square + p[i] * base;
        b = b * square + d[i] * base;
      }
      if (b <= 0n || g < 0n || a > b || a + base * g < 0n) throw Error('Invalid spectral envelope');
      const lower = a < 0n ? 0n : a;
      const upper = a + base * g > b ? b : a + base * g;
      const left = Number((lower * unit) / b);
      const right = Number((upper * unit + b - 1n) / b);
      return {
        omega: k / 128,
        left,
        right,
        center: (left + right) / 2e10,
        span: Number((g * base * unit + b - 1n) / b) / 1e4,
      };
    }
    const samples = Array.from({ length: 1025 }, (_, i) => at(i));
    return (instruments[index] = { receipt, claim, samples, at, order: witness.words.length - 1 });
  }
  const fieldCache = new Map();
  function modeRecord(i, assumption) {
    if (
      !Number.isInteger(i) ||
      i < 0 ||
      i >= 5 ||
      !['nominal', 'uniform', 'spatial'].includes(assumption)
    )
      throw RangeError('Unknown resolution test');
    const row = data.resolution[i];
    if (row.cutoff !== [111, 112, 113, 114, 'continuum'][i]) throw Error('Incorrect cutoff');
    const evidence = row[assumption] || row.spatial;
    const claim = evidence.claim;
    if ((evidence.world.cutoff ?? 'continuum') !== row.cutoff) throw Error('Incorrect comparison');
    return {
      cutoff: row.cutoff,
      evidence,
      claim,
      left: row.fields[0].power,
      right: row.fields[1].power,
    };
  }
  const palette = [
    [16, 25, 37],
    [34, 72, 112],
    [33, 142, 170],
    [130, 219, 213],
    [247, 223, 157],
  ];
  function slice(i, side, depth, pixels, w, h) {
    // Reconstruct real and negative imaginary parts from signed inversion pairs.
    // Coefficients are quantized by 2^58 in the independent field calculation.
    if (
      !Number.isFinite(depth) ||
      Math.abs(depth) > Math.PI ||
      ![0, 1].includes(side) ||
      !Number.isInteger(w) ||
      !Number.isInteger(h) ||
      w <= 0 ||
      h <= 0 ||
      w * h > 150000 ||
      pixels.length !== 4 * w * h
    )
      throw RangeError('Invalid field slice');
    const trial = modeRecord(i, 'nominal');
    const key = i * 2 + side;
    if (!fieldCache.has(key)) {
      fieldCache.set(
        key,
        data.resolution[i].fields[side].rows.map(([k, l, m, ...v]) => [
          k,
          l,
          m,
          ...v.map((s) => (Number(s) * (k || l || m ? 2 : 1)) / 2 ** 58),
        ]),
      );
    }
    const work = new Float64Array(6 * w * h);
    const loss = real(trial.evidence.world.loss);
    for (const [k, l, m, a, b, c, d, e, f] of fieldCache.get(key)) {
      const step = k / w,
        stepC = Math.cos(step),
        stepS = Math.sin(step);
      for (let y = 0; y < h; y++) {
        const angle = k * (0.5 / w - 0.5) + l * (0.5 - (y + 0.5) / h) * 0.625 + m * depth;
        let cos = Math.cos(angle),
          sin = Math.sin(angle);
        let p = 6 * y * w;
        for (let x = 0; x < w; x++) {
          work[p++] += a * cos;
          work[p++] += b * cos;
          work[p++] += c * cos;
          work[p++] += d * cos;
          work[p++] += e * cos;
          work[p++] += f * cos;
          const old = cos;
          cos = old * stepC - sin * stepS;
          sin = sin * stepC + old * stepS;
        }
      }
    }
    const density = new Float64Array(w * h);
    for (let j = 0; j < w * h; j++) {
      let v = 0;
      for (let t = 6 * j; t < 6 * j + 6; t++) v += work[t] * work[t];
      density[j] = loss * v;
      const u = Math.max(0, Math.min(4, density[j] / 8)),
        index = Math.min(3, Math.floor(u)),
        alpha = u - index;
      if (!Number.isFinite(u)) throw Error('Invalid field amplitude');
      for (let k = 0; k < 3; k++)
        pixels[4 * j + k] = (1 - alpha) * palette[index][k] + alpha * palette[index + 1][k];
      pixels[4 * j + 3] = 255;
    }
    return density;
  }
  return {
    power,
    experiment,
    crossing,
    response,
    real,
    lookup,
    spectrum,
    instrument,
    modeRecord,
    slice,
  };
}

function ExperimentPanels(data) {
  const model = ExperimentModels(data),
    m = data.material;
  const el = (id) => document.getElementById(id);
  const cyan = '#72d9ee',
    copper = '#efb37a',
    white = '#f4f5f7',
    gray = '#a1a4ac';
  let strength = m.physical.strength,
    code = 0,
    materialView = 'path',
    spinView = 'signal';
  let angle = 28;
  const number = (x, d = 2) => x.toFixed(d).replace(/^-/, '−');
  const title = (x, y, text, fill = gray, size = 13, anchor = 'start') =>
    '<text x="' +
    x +
    '" y="' +
    y +
    '" fill="' +
    fill +
    '" font-size="' +
    size +
    '" text-anchor="' +
    anchor +
    '">' +
    text +
    '</text>';
  const line = (x1, y1, x2, y2, color, width = 1, dash = '') =>
    '<line x1="' +
    x1 +
    '" x2="' +
    x2 +
    '" y1="' +
    y1 +
    '" y2="' +
    y2 +
    '" stroke="' +
    color +
    '" stroke-width="' +
    width +
    '" stroke-dasharray="' +
    dash +
    '"/>';
  const dot = (x, y, c, r = 3) =>
    '<circle cx="' + x + '" cy="' + y + '" r="' + r + '" fill="' + c + '"/>';
  const svg = (w, h, label, content) =>
    '<svg viewBox="0 0 ' +
    w +
    ' ' +
    h +
    '" role="img" aria-label="' +
    label +
    '">' +
    content +
    '</svg>';
  const path = (points, color, stroke = 2) =>
    '<polyline fill="none" stroke="' +
    color +
    '" stroke-width="' +
    stroke +
    '" stroke-linejoin="round" points="' +
    points.map(([x, y]) => x.toFixed(3) + ',' + y.toFixed(3)).join(' ') +
    '"/>';
  function compare({ label, xs, ys, series, points, reference, mark }) {
    const w = 740,
      h = 225;
    const x = (t) => 43 + (676 * (t - xs[0])) / (xs.at(-1) - xs[0]);
    const y = (v) => 188 - (165 * (v - ys[0])) / (ys.at(-1) - ys[0]);
    let out = '';
    for (const k of ys)
      out +=
        line(43, y(k), 719, y(k), '#30333c') +
        title(34, y(k) + 5, String(k).replace('-', '−'), gray, 13, 'end');
    for (const k of xs) out += title(x(k), 212, String(k), gray, 13, 'middle');
    if (reference !== undefined)
      out += line(43, y(reference), 719, y(reference), '#9099aa', 1.2, '5 5');
    for (const [rows, c] of series) {
      const coords = rows.map(([u, v]) => [x(u), y(v)]);
      out += path(coords, c);
      if (points) for (const [a, b] of coords) out += dot(a, b, c, 2.9);
    }
    if (mark)
      out +=
        line(x(mark[0]), 20, x(mark[0]), 188, gray, 1, '3 4') +
        dot(x(mark[0]), y(mark[1]), '#12151d', 7) +
        dot(x(mark[0]), y(mark[1]), white, 4.4);
    return svg(w, h, label, out);
  }
  const list = (a, b, n, f) =>
    Array.from({ length: n + 1 }, (_, i) => {
      const x = a + (b - a) * (i / n);
      return [x, f(x)];
    });
  const db = (t) => 10 * Math.log10(model.power(t));
  const curve = list(0, 1, 260, db);
  const selected = m.physical;
  function drawBoard() {
    // Parallel projection of two numerical masks in x, y, depth coordinates.
    const r = (angle * Math.PI) / 180,
      A = Math.cos(r),
      B = Math.sin(r);
    const project = (i, j, z) => [354 + 13 * (A * i + B * j), 107 + 6.05 * (B * i - A * j) - z];
    const tile = (p, c, b) =>
      '<polygon points="' +
      p.map((v) => v.map((t) => t.toFixed(2)).join(',')).join(' ') +
      '" fill="' +
      c +
      '" stroke="' +
      b +
      '" stroke-width=".48"/>';
    const color = materialView === 'band' ? 1 : strength;
    let drawing = '';
    for (const x of [-10.5, 10.5])
      for (const y of [-10.5, 10.5]) {
        drawing += line(...project(x, y, 0), ...project(x, y, -116), '#425464', 0.8, '3 5');
      }
    const masks = [
      [selected.pattern, -116],
      [selected.layout, 0],
    ];
    for (const [grid, z] of masks) {
      for (let i = 0; i < 21; i++)
        for (let j = 0; j < 21; j++) {
          const tilex = i - 10.5,
            tiley = 9.5 - j;
          const corners = [
            [0, 0],
            [1, 0],
            [1, 1],
            [0, 1],
          ].map(([u, v]) => project(tilex + u, tiley + v, z));
          const on = grid[j][i] === 'x';
          const fill =
            z === 0
              ? on
                ? copper
                : i === 10 && j === 10
                  ? '#fff'
                  : '#121a23b0'
              : on
                ? 'rgb(' +
                  [32 + 60 * color, 92 + 116 * color, 118 + 102 * color].map(Math.round).join(',') +
                  ')'
                : '#172736';
          drawing += tile(corners, fill, on ? '#0d161e' : '#344659');
        }
    }
    drawing += title(22, 50, 'Metal · 1802', copper, 16) + title(22, 72, 'Fixed layout', gray, 13);
    drawing +=
      title(565, 239, 'Substrate', cyan, 16) + title(565, 260, '96 edited columns', gray, 13);
    el('materialBoard').innerHTML = svg(
      740,
      331,
      'Fixed metal above selected dielectric columns',
      drawing,
    );
  }
  let spectrumGrid = 'nominal',
    mapStrength = selected.strength,
    mapGHz = selected.ghz;
  let axis, chart, plotStrength;
  const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
  function showSpectrum() {
    const pixels = el('surfacePixels'),
      wrap = el('surfaceWrap');
    if (!chart || chart.grid !== spectrumGrid) {
      chart = model.spectrum(spectrumGrid);
      axis = chart.sweep(pixels.width);
      const context = pixels.getContext('2d');
      if (!context) throw Error('Canvas unavailable');
      const raster = context.createImageData(pixels.width, pixels.height);
      axis.raster(raster.data, pixels.height);
      context.putImageData(raster, 0, 0);
      plotStrength = null;
    }
    if (plotStrength !== mapStrength) {
      plotStrength = mapStrength;
      showSpectrum.curve = axis.slice(mapStrength);
    }
    const current = chart.project(mapGHz)(mapStrength);
    const value = chart.decibels(current);
    const eps = 3.5 - 2.5 * mapStrength;
    const peak = showSpectrum.curve.reduce((a, b) => (a[1] >= b[1] ? a : b));
    el('mapReflection').textContent = number(value) + ' dB';
    el('mapPower').textContent = number(100 * current, 4) + '%';
    el('mapFLabel').textContent = number(mapGHz, 5) + ' GHz';
    el('mapELabel').textContent = number(eps, 5);
    el('mapGHz').value = mapGHz;
    el('mapEps').value = eps;
    el('surfaceMarker').style.left = (mapGHz - 25) * 10 + '%';
    el('surfaceMarker').style.top = mapStrength * 100 + '%';
    el('spectrumMeshes').hidden = !m.spectra.all;
    el('referenceMesh').setAttribute('aria-pressed', String(spectrumGrid === 'nominal'));
    el('fineMesh').setAttribute('aria-pressed', String(spectrumGrid === 'all'));
    const other = spectrumGrid === 'all' ? 'nominal' : 'all';
    el('meshComparison').hidden = !m.spectra.all;
    if (m.spectra.all) {
      const alternate = model.spectrum(other);
      el('mapOtherName').textContent = other === 'all' ? 'Refined estimate' : 'Reference estimate';
      el('mapOtherDB').textContent =
        number(alternate.decibels(alternate.project(mapGHz)(mapStrength))) + ' dB';
    }
    el('mapFinding').textContent =
      'Highest reflection in ' +
      pixels.width +
      ' samples is ' +
      number(peak[1]) +
      ' dB at ' +
      number(peak[0], 3) +
      ' GHz. ' +
      (mapStrength === model.real(m.joint[0].request.center)
        ? 'Across both models, no material in this pattern meets −10 dB everywhere with ±0.1 permittivity variation.'
        : mapStrength === selected.strength && mapGHz === 25
          ? 'Fresh field solves confirm a change from passing to failing the −10 dB target under refinement.'
          : spectrumGrid === 'nominal' && mapStrength === model.real(m.band_proof.request.center)
            ? 'The separate band proof covers this reference design with ±0.1 variation in relative permittivity.'
            : 'A new field solve checks one point.');
    const floor = Math.max(
      -100,
      Math.min(-30, Math.floor(Math.min(...showSpectrum.curve.map((v) => v[1]), value) / 10) * 10),
    );
    const ys = Array.from({ length: 1 - floor / 10 }, (_, i) => floor + i * 10);
    el('materialPlot').innerHTML = compare({
      label: 'Predicted reflection along the highlighted material slice',
      xs: [25, 27, 29, 31, 33, 35],
      ys,
      series: [[showSpectrum.curve, cyan]],
      reference: -10,
      mark: [mapGHz, value],
    });
    el('mapWorst').onclick = () => {
      mapGHz = peak[0];
      showSpectrum();
    };
    function point(event) {
      const rect = wrap.getBoundingClientRect();
      if (!rect.width || !rect.height) return;
      mapStrength = clamp((event.clientY - rect.top) / rect.height, 0, 1);
      mapGHz = 25 + 10 * clamp((event.clientX - rect.left) / rect.width, 0, 1);
      showSpectrum();
    }
    wrap.onpointerdown = (event) => {
      wrap.setPointerCapture(event.pointerId);
      point(event);
    };
    wrap.onpointermove = (event) => {
      if (wrap.hasPointerCapture(event.pointerId)) point(event);
    };
  }
  function material() {
    const band = materialView === 'band',
      map = materialView === 'map';
    el('mapView').hidden = !map;
    el('mapControls').hidden = !map;
    el('materialBoard').hidden = map;
    el('boardRotation').hidden = map;
    el('pathControls').hidden = band || map;
    el('bandControls').hidden = !band;
    el('materialHeadline').textContent = map
      ? 'Frequency and material'
      : band
        ? 'Checked sweep'
        : 'Projected reflection';
    el('materialUnit').textContent = map
      ? 'Reflection (dB) at selected material · GHz'
      : band
        ? 'Reflection (dB) by frequency (GHz)'
        : 'Reflection (dB) by edit strength';
    el('materialBandLegend').hidden = !band;
    for (const b of document.querySelectorAll('[data-material-view]'))
      b.setAttribute('aria-pressed', String(b.dataset.materialView === materialView));
    if (map) return showSpectrum();
    if (!band) {
      el('materialPlot').innerHTML = compare({
        label: 'Predicted reflection at 25.85693 GHz',
        xs: [0, 0.2, 0.4, 0.6, 0.8, 1],
        ys: [-20, -15, -10, -5, 0],
        series: [[curve, cyan]],
        mark: [strength, db(strength)],
        reference: -10,
      });
      el('materialStrength').value = Math.round(strength * 4096);
      el('strengthValue').textContent = number(strength, 6);
      el('materialEps').textContent = number(
        selected.start_eps + strength * (selected.end_eps - selected.start_eps),
        5,
      );
      el('materialDB').textContent = number(db(strength)) + ' dB';
      el('materialPower').textContent = number(100 * model.power(strength)) + '%';
      el('editNotice').textContent =
        strength === selected.strength
          ? 'The full-field solve at this grid point returned ' +
            number(m.edited.reflection_db, 4) +
            ' dB.'
          : strength === 0
            ? 'The original full-field result was ' + number(m.baseline.reflection_db, 4) + ' dB.'
            : 'This value comes from the reduced equations. Export the experiment for a full-field check.';
    } else {
      el('materialPlot').innerHTML = compare({
        label: 'All 41 sampled frequencies before and after the selected edit',
        xs: [25, 27, 29, 31, 33, 35],
        ys: [-30, -25, -20, -15, -10, -5, 0],
        series: [
          [m.band.map((d) => [d[0], d[1]]), copper],
          [m.band.map((d) => [d[0], d[2]]), cyan],
        ],
        points: true,
        reference: -10,
      });
    }
    drawBoard();
  }
  function chain(s) {
    let out = '';
    const x = (j) => 370 + j * 49;
    const dim = '#47505c';
    const switches = data.switches.world.switches;
    const center = data.switches.world.event.world.probe.site;
    for (let j = -7; j < 7; j++) out += line(x(j), 95, x(j + 1), 95, dim, 2);
    for (const j of s.protected) out += dot(x(j), 95, '#20424c', 21);
    for (let j = -7; j <= 7; j++) {
      const on = s.protected.includes(j);
      out += dot(x(j), 95, j === 0 ? white : on ? cyan : '#667381', j === 0 ? 10 : 7);
      if (j % 2 === 0)
        out += title(
          x(j),
          142,
          j === 0 ? 'Probe' : (j > 0 ? '+' : '') + j,
          on ? white : gray,
          14,
          'middle',
        );
    }
    switches.forEach((sw, k) => {
      const at = sw.site - center;
      const on = !(code & (1 << k));
      if (sw.term === 'ZZ') {
        out += line(x(at) + 11, 95, x(at + 1) - 11, 95, on ? copper : '#11151c', 3);
        if (!on) out += title(x(at) + 24.5, 101, '×', gray, 18, 'middle');
      } else {
        out += line(x(at), 61, x(at), 79, on ? copper : dim, 2.3);
        out += title(x(at), 55, on ? 'X' : '×', on ? copper : gray, 14, 'middle');
      }
    });
    out += title(
      370,
      190,
      s.protected.length + ' protected sites  ·  first crossing only',
      cyan,
      15,
      'middle',
    );
    el('spinChain').innerHTML = svg(
      740,
      214,
      'Spin chain showing protected sites, active transverse fields and bonds',
      out,
    );
  }
  const signal = model.response(0);
  const reps = data.switches.records;
  const middle = (r) => (r.times[0] + r.times[1]) / 2;
  const classes = reps
    .map((r) => model.response(Number(r.code)))
    .sort((a, b) => middle(a) - middle(b));
  let lineCase = 2,
    lineTick = 131;
  function showLine() {
    const trial = model.instrument(lineCase);
    const { claim, samples, order } = trial;
    const reading = trial.at(lineTick);
    const ok = claim.status === 'certified';
    const visible = samples.filter((_, i) => !(i % 2));
    const xs = [0, 1, 2, 3, 4, 5, 6, 7, 8];
    el('spinChain').innerHTML = compare({
      label: 'Midpoint of the Lorentzian response by angular frequency',
      xs,
      ys: [0, 0.2, 0.4, 0.6],
      series: [[visible.map((r) => [r.omega, r.center]), cyan]],
      mark: [reading.omega, reading.center],
    });
    el('spinLegend').hidden = true;
    el('spinChartTitle').textContent = 'Interval width · parts per million of full scale';
    el('spinPlot').innerHTML = compare({
      label: 'Moment uncertainty by frequency. The dashed threshold is 25 parts per million.',
      xs,
      ys: [0, 25, 50, 75],
      series: [[visible.map((r) => [r.omega, r.span]), ok ? cyan : copper]],
      reference: 25,
      mark: [reading.omega, reading.span],
    });
    el('lineTick').value = lineTick;
    el('lineTick').setAttribute('aria-valuetext', String(reading.omega));
    el('lineFrequency').textContent = number(reading.omega, 6);
    el('lineInterval').textContent =
      '[' + number(reading.left / 1e10, 10) + ', ' + number(reading.right / 1e10, 10) + ']';
    el('lineDecision').textContent = ok ? 'Certified' : 'Unresolved';
    el('lineDecision').style.color = ok ? cyan : copper;
    el('lineWidth').textContent =
      number(Math.ceil(model.real(claim.uniform_width) * 1e8) / 100, 2) + ' ppm';
    el('lineSites').textContent = String(claim.protected_sites.length);
    el('lineOrder').textContent = String(order);
    const [a, b] = claim.peak_band.map(model.real);
    el('linePeak').textContent = ok
      ? '[' +
        number(Math.floor(a * 1e5) / 1e5, 5) +
        ', ' +
        number(Math.ceil(b * 1e5) / 1e5, 5) +
        ']'
      : 'Unresolved';
    el('lineNote').textContent = [
      'At a half-width of 1, order 18 suffices to locate every peak of maximum height across the band.',
      'Narrow the half-width to 0.85. The same moments leave a gap above 25 ppm near the first peak.',
      'Four more commutators restore the target at 0.85. Order 21 still misses it at frequency 0.75.',
    ][lineCase];
    for (const [i, id] of ['lineBroad', 'lineNarrow', 'lineDeep'].entries())
      el(id).setAttribute('aria-pressed', String(lineCase === i));
  }
  function quantum() {
    const viewingLine = spinView === 'spectrum';
    for (const b of document.querySelectorAll('[data-spin-view]'))
      b.setAttribute('aria-pressed', String(b.dataset.spinView === spinView));
    el('spinControls').hidden = viewingLine;
    el('lineControls').hidden = !viewingLine;
    el('spinIntro').hidden = el('spinDescription').hidden = viewingLine;
    el('lineIntro').hidden = el('lineDescription').hidden = !viewingLine;
    el('spinTitle').textContent = viewingLine ? 'Local spectrum' : 'Local spin memory';
    if (viewingLine) return showLine();
    const s = model.response(code);
    const span = s.times[1] - s.times[0];
    const groups = Array.from(model.lookup).filter((k) => k === s.index).length;
    el('spinCode').value = code;
    el('spinCross').textContent = number(middle(s), 8);
    el('spinLimits').textContent =
      '[' +
      number(Math.floor(s.times[0] * 1e9) / 1e9, 9) +
      ', ' +
      number(Math.ceil(s.times[1] * 1e9) / 1e9, 9) +
      ']';
    el('spinCount').textContent = groups.toLocaleString('en-US');
    el('spinWords').textContent = s.words.toLocaleString('en-US');
    el('spinPrecision').textContent = (span * 1e9).toFixed(2) + ' × 10⁻⁹';
    el('spinSteps').textContent = String(s.order);
    for (const b of document.querySelectorAll('[data-switch-bit]')) {
      const mask = 1 << Number(b.dataset.switchBit);
      const enabled = !(code & mask);
      b.setAttribute('aria-pressed', String(enabled));
      b.classList.toggle('free-bit', !(s.fixed & mask));
      b.title =
        b.getAttribute('aria-label') +
        (enabled ? ' · active' : ' · removed') +
        (s.fixed & mask ? '' : ' · free in this class');
    }
    chain(s);
    if (spinView === 'signal') {
      const horizon = Math.min(signal.horizon, s.horizon);
      const end = Math.floor(10 * horizon) / 10;
      el('spinChartTitle').textContent = 'Autocorrelation by time';
      el('spinLegend').hidden = false;
      el('spinPlot').innerHTML = compare({
        label: 'Signal at the probe, local threshold one half',
        xs: [0, 0.2, 0.4, 0.6, 0.8, end],
        ys: [0, 0.25, 0.5, 0.75, 1],
        series: [
          [list(0, end, 140, signal.at), copper],
          [list(0, end, 140, s.at), cyan],
        ],
        reference: 0.5,
        mark: [middle(s), 0.5],
      });
    } else {
      el('spinLegend').hidden = true;
      el('spinChartTitle').textContent = 'First crossing by class, ordered by time';
      const row = classes.map((r, i) => [i + 1, middle(r)]);
      const mark = row[classes.findIndex((r) => r.index === s.index)];
      el('spinPlot').innerHTML = compare({
        label: 'Crossing times for 49 disjoint classes',
        xs: [1, 9, 17, 25, 33, 41, 49],
        ys: [0.77, 0.78, 0.79, 0.8],
        series: [[row, cyan]],
        points: true,
        mark,
      });
    }
  }
  const cutButtons = ['cut111', 'cut112', 'cut113', 'cut114', 'cutExact'];
  const budgets = ['nominal', 'uniform', 'spatial'];
  let position = 1,
    budget = 'nominal',
    phase = 0,
    drawn = '';
  const boundString = (q, n) => {
    const [s, t = '1'] = q.split('/');
    const v = (BigInt(s) * 10n ** BigInt(n)) / BigInt(t);
    if (v < 0n) throw Error('Expected positive lower endpoint');
    return (Number(v) / 10 ** n).toFixed(n);
  };
  function lossPlot() {
    const key = position + '/' + phase;
    if (drawn === key) return;
    for (const [side, id] of ['modeLeft', 'modeRight'].entries()) {
      const canvas = el(id),
        context = canvas.getContext('2d');
      const img = context.createImageData(canvas.width, canvas.height);
      model.slice(position, side, Math.PI * (phase / 100), img.data, canvas.width, canvas.height);
      context.putImageData(img, 0, 0);
    }
    el('phaseReadout').textContent = number(phase / 100, 2) + ' π';
    drawn = key;
  }
  function gapChart() {
    let out = '';
    for (let j = 0; j < 5; j++) {
      const state = model.modeRecord(j, 'nominal');
      const y = 29 + j * 40,
        delta = state.right - state.left;
      const x = 334 + delta * 81,
        shade = delta > 0 ? cyan : copper;
      if (j === position)
        out += '<rect x="2" y="' + (y - 19) + '" width="735" height="38" rx="4" fill="#222b36"/>';
      out += title(
        14,
        y + 5,
        state.cutoff === 'continuum' ? '∞' : String(state.cutoff),
        j === position ? white : gray,
        17,
      );
      out += line(73, y, 595, y, '#354453');
      out += line(334, y, x, y, shade, 10) + dot(x, y, shade, 5.5);
      out += title(727, y + 5, (delta > 0 ? '+' : '') + number(delta, 5), shade, 17, 'end');
    }
    out += line(334, 5, 334, 210, '#83909c', 1, '3 4');
    out +=
      title(73, 227, 'Left leads', copper, 15) + title(595, 227, 'Right leads', cyan, 15, 'end');
    return svg(
      740,
      236,
      'Nominal right minus left power for five Fourier cutoffs. The winner switches three times.',
      out,
    );
  }
  function resolution() {
    const item = model.modeRecord(position, budget),
      claim = item.claim;
    const rev = claim.kind === 'preference changes',
      open = claim.status === 'unresolved';
    for (const [i, id] of cutButtons.entries())
      el(id).setAttribute('aria-pressed', String(i === position));
    for (const [j, id] of ['modeNominal', 'modeUniform', 'modeSpatial'].entries())
      el(id).setAttribute('aria-pressed', String(budgets[j] === budget));
    el('lossLeft').textContent = number(item.left, 6);
    el('lossRight').textContent = number(item.right, 6);
    el('lossGap').textContent =
      (item.right > item.left ? '+' : '') + number(item.right - item.left, 6);
    el('resolutionGraph').innerHTML = gapChart();
    el('modeAnswer').textContent = rev
      ? 'Either can win'
      : open
        ? 'Unresolved'
        : claim.winner === 'right'
          ? 'Right leads'
          : 'Left leads';
    el('modeAnswer').style.color = rev || open ? white : claim.winner === 'right' ? cyan : copper;
    el('modeLead').textContent = rev
      ? 'Reversal threshold · 9.28% to 9.29% of budget'
      : open
        ? 'The proof cannot establish a 0.1 lead.'
        : 'Guaranteed lead ≥ ' + boundString(claim.lower, 5);
    el('modeDescription').textContent =
      position === 4
        ? 'Continuum includes every spatial mode in the periodic equations.'
        : 'Each wave-vector coordinate has magnitude at most ' +
          item.cutoff +
          '. The drive remains fixed.';
    el('modeBudget').textContent =
      budget === 'nominal'
        ? 'Use the exact material law. Any strict lead counts.'
        : 'Allow ±0.02 shared and ±0.001 per design. Require a lead over 0.1. Errors ' +
          (budget === 'spatial'
            ? 'can vary across the entire volume.'
            : 'are constant throughout each sample.');
    el('modeInterpret').textContent = rev
      ? 'Both preferences are possible. The threshold brackets a change of sign, without requiring a lead of 0.1.'
      : open
        ? position === 1
          ? 'Even constant errors can change the winner. Choose Constant to check two competing settings.'
          : 'Constant errors still allow a robust decision at this cutoff. Spatial errors require a stronger bound.'
        : position === 4
          ? 'The right material wins even after the omitted modes are accounted for. This result requires positive loss and periodic boundaries.'
          : position === 0
            ? 'Every cutoff from 2 to 111 selects the left material. The untruncated equations select the right.'
            : position === 3
              ? 'The right material leads here and on every finer grid, including the continuous model.'
              : position === 2
                ? 'This choice disagrees with the continuous model. Increasing the cutoff by just one changes the answer.'
                : 'This small lead disappears at the next cutoff. Choose Constant to see how little material error it takes to reverse it.';
    const proof = item.evidence.witness;
    const rows = Array.isArray(proof) ? proof[0].rows : proof.rows || proof.safe_rows;
    el('modeCount').textContent =
      String(rows.reduce((n, t) => n + (t[0] || t[1] || t[2] ? 2 : 1), 0)) +
      (Array.isArray(proof) || rev ? ' per test' : '');
    el('modeSlots').textContent =
      position === 4 ? 'Unbounded' : (3 * (2 * item.cutoff + 1) ** 3).toLocaleString('en-US');
    lossPlot();
  }
  function setup() {
    for (const [i, id] of cutButtons.entries())
      el(id).onclick = () => {
        position = i;
        resolution();
      };
    for (const [j, id] of ['modeNominal', 'modeUniform', 'modeSpatial'].entries())
      el(id).onclick = () => {
        budget = budgets[j];
        resolution();
      };
    el('modePhase').oninput = (e) => {
      phase = e.target.valueAsNumber;
      lossPlot();
    };
    el('mapEdge').onclick = () => {
      mapGHz = 25;
      mapStrength = selected.strength;
      showSpectrum();
    };
    el('mapJoint').onclick = () => {
      spectrumGrid = 'all';
      mapStrength = model.real(m.joint[0].request.center);
      mapGHz = 25;
      showSpectrum();
    };

    const switchNames = [
      '−2 / −1',
      '−3 / −2',
      '−4 / −3',
      '−5 / −4',
      '−1',
      '−2',
      '+1 / +2',
      '+2 / +3',
      '+3 / +4',
      '+4 / +5',
      '+1',
      '+2',
    ];
    for (const [i, term] of data.switches.world.switches.entries()) {
      const b = document.createElement('button');
      b.dataset.switchBit = i;
      b.textContent = switchNames[i];
      b.setAttribute('aria-label', (term.term === 'ZZ' ? 'Bond ' : 'X field at ') + b.textContent);
      b.onclick = () => {
        code ^= 1 << i;
        quantum();
      };
      el(term.term === 'ZZ' ? 'bondFlags' : 'fieldFlags').appendChild(b);
    }
    el('spinCode').onchange = (e) => {
      const k = e.target.valueAsNumber;
      if (Number.isInteger(k) && k >= 0 && k < 4096) code = k;
      quantum();
    };
    el('spinEarliest').onclick = () => {
      code = classes[0].code;
      quantum();
    };
    el('spinLatest').onclick = () => {
      code = classes.at(-1).code;
      quantum();
    };
    el('spinDefault').onclick = () => {
      code = 0;
      quantum();
    };
    for (const [i, id] of ['lineBroad', 'lineNarrow', 'lineDeep'].entries())
      el(id).onclick = () => {
        lineCase = i;
        showLine();
      };
    el('lineTick').oninput = (e) => {
      lineTick = e.target.valueAsNumber;
      showLine();
    };
    el('lineWitness').onclick = () => {
      lineTick = 96;
      showLine();
    };
    el('lineMaximum').onclick = () => {
      lineTick = Math.round(model.real(model.instrument(lineCase).claim.witness_frequency) * 128);
      showLine();
    };
    el('materialStrength').oninput = (e) => {
      strength = e.target.valueAsNumber / 4096;
      material();
    };
    el('materialPick').onclick = () => {
      strength = selected.strength;
      material();
    };
    el('materialReset').onclick = () => {
      strength = 0;
      material();
    };
    el('mapGHz').oninput = (e) => {
      mapGHz = clamp(e.target.valueAsNumber, 25, 35);
      showSpectrum();
    };
    el('mapEps').oninput = (e) => {
      mapStrength = clamp((3.5 - e.target.valueAsNumber) / 2.5, 0, 1);
      showSpectrum();
    };
    el('mapReset').onclick = () => {
      mapStrength = 0;
      mapGHz = selected.ghz;
      showSpectrum();
    };
    el('mapOptimum').onclick = () => {
      spectrumGrid = 'nominal';
      mapStrength = model.real(m.band_proof.request.center);
      mapGHz = model.real(m.band_proof.request.witnesses[0].ghz);
      showSpectrum();
    };
    el('referenceMesh').onclick = () => {
      spectrumGrid = 'nominal';
      showSpectrum();
    };
    el('fineMesh').onclick = () => {
      if (m.spectra.all) {
        spectrumGrid = 'all';
        showSpectrum();
      }
    };
    el('boardTurn').oninput = (e) => {
      angle = e.target.valueAsNumber;
      drawBoard();
    };
    for (const b of document.querySelectorAll('[data-material-view]'))
      b.onclick = () => {
        materialView = b.dataset.materialView;
        material();
      };
    for (const b of document.querySelectorAll('[data-spin-view]'))
      b.onclick = () => {
        spinView = b.dataset.spinView;
        quantum();
      };
  }
  setup();
  return {
    material,
    quantum,
    resolution,
    exportView: (page) =>
      page === 'resolution'
        ? model.modeRecord(position, budget).evidence
        : page === 'material'
          ? materialView === 'map'
            ? chart.experiment(mapGHz, mapStrength)
            : model.experiment(materialView === 'band' ? selected.strength : strength)
          : spinView === 'spectrum'
            ? model.instrument(lineCase).receipt
            : model.crossing(code),
  };
}
if (typeof module !== 'undefined') module.exports = { ExperimentModels, ExperimentPanels };
