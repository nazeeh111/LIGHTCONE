'use strict';
(() => {
  const $ = (id) => document.getElementById(id);
  const all = (selector) => Array.from(document.querySelectorAll(selector));
  const trace = LightconeTrace(window.LC_OPERATOR);
  const D = window.LC_DATA,
    stage = window.LC_STAGE,
    F = D.family,
    FREQ = D.frequency;
  if (!D || F.values.length !== 4096 || FREQ.length !== 5)
    throw Error('Invalid laboratory dataset');
  const format = (value, n = 2) => value.toFixed(n).replace(/^-/, '−');
  const power = (v) =>
    Number(v)
      .toExponential(2)
      .replace('e-', ' × 10⁻')
      .replace(/⁻(\d+)/, (_, s) => '⁻' + [...s].map((c) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[c]).join(''));
  const stat = (key, value, unit = '', extra = '') =>
    '<div class="stat ' +
    extra +
    '"><span>' +
    key +
    '</span><strong>' +
    value +
    (unit ? ' <small>' + unit + '</small>' : '') +
    '</strong></div>';
  const S = window.LC_SPECTRA;
  const model = LightconeProgram(D, S, trace);
  const { sum, score, optimal, bitsToTiles, shortName, branch, saved } = model;
  let current = saved('challenger'),
    freq = 30,
    page = 'field',
    selection = F.winner;
  let sceneData = null,
    remote = false,
    busy = false,
    thermalMode = 'temperature';
  const extended = ExperimentPanels(window.LC_EXPERIMENTS);
  const titles = {
    field: ['Electromagnetics / 01', 'Substrate antenna'],
    space: ['Inverse design / 02', 'Design space'],
    coupling: ['Multiphysics / 03', 'Electrothermal contact'],
    bulk: ['Sparse heat / 04', 'Cooling a lattice'],
    material: ['Electromagnetics / 05', 'Dielectric design'],
    quantum: ['Quantum dynamics / 06', 'A trillion-spin chain'],
    resolution: ['Periodic Maxwell / 07', 'Mesh sensitivity'],
    proof: ['Reproduction / 08', 'Verification'],
  };
  function setPage(p) {
    page = p;
    for (const id of Object.keys(titles)) $(id).hidden = id !== p;
    $('topic').textContent = titles[p][0];
    $('title').textContent = titles[p][1];
    all('nav button').forEach((btn) =>
      btn.setAttribute('aria-pressed', String(btn.dataset.page === p)),
    );
    $('presets').hidden = p !== 'field' && p !== 'proof';
    if (p === 'bulk') drawCooling();
    if (p === 'proof') audit();
    if (p === 'material' || p === 'quantum' || p === 'resolution') extended[p]();
    if (p === 'field') render();
    if (p === 'space') select(selection);
    if (p === 'coupling') feedback();
    pressed();
  }
  function pressed() {
    const key = page === 'proof' && !current.key ? 'challenger' : current.key;
    all('[data-design]').forEach((btn) =>
      btn.setAttribute('aria-pressed', String(key === btn.dataset.design)),
    );
  }
  function chart(series, other, horiz, v, unit, idx) {
    const W = 338,
      H = 177,
      left = 35,
      right = 12,
      top = 9,
      bottom = 26;
    const ax = (x) => left + ((W - left - right) * (x - horiz[0])) / (horiz[1] - horiz[0]);
    const ay = (y) => top + ((H - top - bottom) * (v[1] - y)) / (v[1] - v[0]);
    let out =
      '<svg role="img" aria-label="' + unit + ' samples" viewBox="0 0 ' + W + ' ' + H + '">';
    const line = (x1, y1, x2, y2, color) =>
      '<path d="M' +
      x1 +
      ' ' +
      y1 +
      ' L' +
      x2 +
      ' ' +
      y2 +
      '" stroke="' +
      color +
      '" stroke-width="1"/>';
    const label = (x, y, t, align) =>
      '<text x="' +
      x +
      '" y="' +
      y +
      '" text-anchor="' +
      align +
      '" fill="#a9adb6" font-size="11">' +
      t +
      '</text>';
    for (let i = 0; i <= 4; i++) {
      const y = v[0] + ((v[1] - v[0]) * i) / 4;
      out +=
        line(left, ay(y), W - right, ay(y), '#303038') +
        label(left - 6, ay(y) + 4, format(y, unit === 'GHz' ? 0 : 4), 'end');
      const x = horiz[0] + ((horiz[1] - horiz[0]) * i) / 4;
      out += label(
        ax(x),
        H - 5,
        Number(x.toFixed(2)) + (i === 4 ? ' ' + unit : ''),
        i === 4 ? 'end' : 'middle',
      );
    }
    if (idx !== undefined) out += line(ax(idx), top, ax(idx), H - bottom, '#6c7580');
    const curve = (seq, col, selected) => {
      if (!seq) return;
      const path = seq.map(([x, y], i) => (i ? 'L' : 'M') + ax(x) + ' ' + ay(y)).join('');
      out +=
        '<path fill="none" d="' +
        path +
        '" stroke-linejoin="round" stroke="' +
        col +
        '" stroke-width="' +
        (selected ? 2 : 1.3) +
        '"/>';
      for (const [x, y] of seq)
        if (selected && (unit === 'GHz' || idx === x)) {
          out +=
            '<circle cx="' +
            ax(x) +
            '" cy="' +
            ay(y) +
            '" r="' +
            (x === idx ? 4.5 : seq.length > 8 ? 1.5 : 2.5) +
            '" fill="' +
            col +
            '" stroke="' +
            (x === idx ? 'white' : col) +
            '"><title>' +
            x +
            ' ' +
            unit +
            ' · ' +
            y.toFixed(4) +
            '</title></circle>';
        }
    };
    curve(other, '#989394', false);
    curve(series, '#67cde4', true);
    return out + '</svg>';
  }
  function render() {
    pressed();
    const i = FREQ.indexOf(freq);
    const m = i === -1 ? current.samples?.find((m) => m.ghz === freq) : current.band[i];
    if (!m) {
      freq = 30;
      render();
      return;
    }
    $('fine').hidden = !current.samples;
    $('fineFreq').value = (freq - 25) * 4;
    $('fineLabel').textContent = format(freq, 2) + ' GHz';
    $('activeName').textContent = current.name;
    $('band').innerHTML = FREQ.map(
      (g) =>
        '<button data-ghz="' +
        g +
        '" aria-pressed="' +
        (freq === g) +
        '">' +
        g +
        '<span class="unit">GHz</span></button>',
    ).join('');
    all('[data-ghz]').forEach(
      (btn) =>
        (btn.onclick = () => {
          if (busy) return;
          freq = +btn.dataset.ghz;
          writeCode();
          render();
        }),
    );
    const [a, b] = m.impedance_ohm;
    $('comparison').innerHTML =
      stat('Reflection', format(m.reflection_db), 'dB', 'primary') +
      stat('Broadside directivity', format(m.directivity), 'linear') +
      stat(
        'Input impedance',
        format(a, 1) + (b < 0 ? ' − ' : ' + ') + format(Math.abs(b), 1) + 'i',
        'Ω',
      );
    const compare = current.key === 'original' ? 'challenger' : 'original';
    const points = current.spectrum || current.band.map((q) => [q.ghz, q.reflection_db]);
    const low =
      Math.floor(
        Math.min(-30, ...points.map((p) => p[1]), ...D.designs[compare].spectrum.map((p) => p[1])) /
          10,
      ) * 10;
    $('plot').innerHTML = chart(
      points,
      D.designs[compare].spectrum,
      [25, 35],
      [low, 0],
      'GHz',
      freq,
    );
    $('legend').innerHTML =
      '<span><i></i>' +
      current.name +
      ' · ' +
      points.length +
      ' samples</span><span><i class="other"></i>' +
      shortName[compare] +
      '</span>';
    const val = sum(current.band.map((m) => m.objective));
    const original = sum(D.designs.original.band.map((m) => m.objective));
    const delta = 100 * (1 - val / original);
    $('bandScore').innerHTML =
      stat('Five-point objective', format(val)) +
      '<p>' +
      (Math.abs(delta) < 0.001
        ? 'Published five-point score. Lower is better.'
        : format(Math.abs(delta), 1) +
          '% ' +
          (delta > 0 ? 'lower' : 'higher') +
          ' than published at five design frequencies.') +
      '</p>';
    sceneData = current.key ? window.LC_FIELDS[current.key + '-' + freq] : current.field?.[freq];
    if (current.code === S.hidden.worst && freq === S.hidden.ghz && !current.program)
      sceneData = S.field;
    $('detail').textContent = sceneData
      ? 'Full-grid field available'
      : 'Computed response · no stored field for this sample';
    const showPeak = current.code === S.hidden.worst && !current.program;
    $('peakInfo').hidden = !showPeak;
    if (showPeak) {
      const v = D.refined_peak.full.measurements;
      $('peakInfo').textContent =
        'A separate full-grid solve between samples gave ' +
        format(v.reflection_db, 3) +
        ' dB at ' +
        format(v.ghz, 5) +
        ' GHz. The stored field for this case is at 25.75 GHz.';
    }
    stage.set(current.tiles, sceneData);
  }
  function writeCode() {
    if (current.program) {
      $('code').value = current.program + '\nfrequency(' + freq + ')';
    } else
      $('code').value =
        (current.key ? 'design("' + current.key + '")' : 'branch(' + current.code + ')') +
        '\nfrequency(' +
        freq +
        ')';
    lineNumbers();
  }
  function lineNumbers() {
    const n = Math.max(3, $('code').value.split('\n').length);
    $('nums').textContent = Array.from({ length: n }, (_, i) => i + 1).join('\n');
    $('code').rows = n;
  }
  function preset(key) {
    current = saved(key);
    if (!FREQ.includes(freq)) freq = 30;
    writeCode();
    $('alert').textContent = '';
    $('consoleStatus').textContent = 'Ready';
    if (page === 'proof') {
      pressed();
      audit();
    } else render();
  }
  async function execute() {
    if (busy) return;
    const source = $('code').value;
    $('alert').textContent = '';
    busy = true;
    $('run').disabled = true;
    try {
      let { next, g, tiles, program, ranked, residual } = model.execute(source);
      if (!next) {
        if (!remote)
          throw Error(
            'This geometry needs a new solve. Start the local lab server with a compiled archive.',
          );
        $('consoleStatus').textContent = 'Solving five frequencies…';
        const res = await fetch('/api/solve', {
          method: 'POST',
          headers: { 'Content-Type': 'application/json' },
          body: JSON.stringify({ tiles, ghz: g }),
        });
        const doc = await res.json();
        if (!res.ok) throw Error(doc.error || 'Unresolved solve.');
        next = {
          tiles,
          band: doc.band,
          field: { [g]: doc.field },
          name: 'Custom',
          program: program.join('\n'),
        };
      }
      if ($('code').value !== source) throw Error('Program changed during the solve. Run again.');
      current = next;
      freq = g;
      render();
      if (sceneData) stage.show('electric');
      $('consoleStatus').textContent = ranked
        ? 'Best layout ' + ranked.id
        : residual !== null
          ? 'Five solves · residual ' + power(residual)
          : current.name + ' · ' + freq + ' GHz';
    } catch (e) {
      $('alert').textContent = e.message;
      $('consoleStatus').textContent = 'Last view retained';
    } finally {
      busy = false;
      $('run').disabled = false;
    }
  }
  let sampleCount = 5;
  const gridBands = { 5: F.values };
  function scatterPoints() {
    return gridBands[sampleCount].map((row) => [
      Math.max(...row.map((v) => 20 * Math.log10(Math.hypot(v[0], v[1])))),
      sum(row.map((v) => v[2])) / row.length,
    ]);
  }
  let points = scatterPoints();
  all('[data-samples]').forEach(
    (b) =>
      (b.onclick = () => {
        sampleCount = +b.dataset.samples;
        if (sampleCount === 41 && !gridBands[41]) {
          gridBands[41] = F.values.map((_, i) =>
            model.readings(i).map((m) => [...m.s11, m.directivity]),
          );
        }
        all('[data-samples]').forEach((v) =>
          v.setAttribute('aria-pressed', String(+v.dataset.samples === sampleCount)),
        );
        points = scatterPoints();
        rank();
      }),
  );
  let scatterPos = [],
    best = F.winner;
  function scatter() {
    const { ctx, w, h } = stage.context($('scatter'));
    if (!w) return;
    const low = Math.floor(Math.min(...points.map((p) => p[0]))),
      high = Math.ceil(Math.max(...points.map((p) => p[0])));
    const y0 = Math.floor(Math.min(...points.map((p) => p[1]))),
      y1 = Math.ceil(Math.max(...points.map((p) => p[1])));
    const xp = (x) => 42 + ((x - low) / (high - low)) * (w - 64),
      yp = (y) => h - 52 - ((y - y0) / (y1 - y0)) * (h - 82);
    ctx.font = '12px "Public Sans",sans-serif';
    ctx.fillStyle = '#abafb7';
    ctx.fillText('Mean directivity', 5, 14);
    ctx.textAlign = 'center';
    ctx.fillText('Worst reflection in band (dB)', w * 0.5, h - 4);
    for (let i = 0; i <= 4; i++) {
      const x = low + ((high - low) * i) / 4,
        y = y0 + ((y1 - y0) * i) / 4;
      ctx.fillText(x.toFixed(1), xp(x), h - 31);
      ctx.fillText(y.toFixed(1), 18, yp(y) + 4);
      ctx.fillStyle = '#303037';
      ctx.fillRect(40, yp(y), w - 60, 1);
      ctx.fillStyle = '#abafb7';
    }
    scatterPos = points.map(([x, y]) => [xp(x), yp(y)]);
    ctx.fillStyle = '#7fafd64d';
    for (const [x, y] of scatterPos) {
      ctx.beginPath();
      ctx.arc(x, y, 2.15, 0, 2 * Math.PI);
      ctx.fill();
    }
    const [x, y] = scatterPos[best];
    ctx.translate(x, y);
    ctx.rotate(Math.PI / 4);
    ctx.fillStyle = '#67e4ff';
    ctx.fillRect(-5, -5, 10, 10);
    ctx.rotate(-Math.PI / 4);
    ctx.translate(-x, -y);
    const [a, b] = scatterPos[selection];
    ctx.fillStyle = 'white';
    ctx.fillRect(a - 9, b - 1, 18, 2);
    ctx.fillRect(a - 1, b - 9, 2, 18);
  }
  function select(id) {
    if (!Number.isInteger(id) || id < 0 || id > 4095) return;
    selection = id;
    $('codeNumber').value = id;
    $('designNumber').textContent = id;
    const { ctx, w } = stage.context($('tilemap'));
    const size = w / 21;
    bitsToTiles(id).forEach((row, j) =>
      [...row].forEach((val, i) => {
        ctx.fillStyle = val === 'x' ? '#ebb073' : '#25313a';
        ctx.fillRect(i * size, j * size, size - 0.6, size - 0.6);
        if (F.locations.some(([x, y]) => Math.min(i, 20 - i) === x && Math.min(j, 20 - j) === y)) {
          ctx.strokeStyle = '#77d6ef';
          ctx.lineWidth = 1.4;
          ctx.strokeRect(i * size + 0.8, j * size + 0.8, size - 1.6, size - 1.6);
        }
      }),
    );
    const [s, d] = points[id];
    const wgt = Number($('weight').value),
      t = Number($('target').value);
    $('selectionStats').innerHTML =
      stat('Score', format(score(gridBands[sampleCount][id], wgt, t))) +
      stat('Worst reflection', format(s), 'dB') +
      stat('Mean directivity', format(d));
    const fineWorst = Math.max(...model.readings(id).map((x) => x.reflection_db));
    $('screenResult').textContent =
      'Worst of 41 points · ' +
      format(fineWorst) +
      ' dB. ' +
      (S.hidden.missed.includes(id)
        ? 'This layout fails between design frequencies.'
        : fineWorst <= -10
          ? 'All 41 meet −10 dB.'
          : 'This layout misses −10 dB.');
    scatter();
  }
  function rank() {
    const a = $('weight').valueAsNumber,
      b = $('target').valueAsNumber;
    if (!(a >= 0 && a <= 10000 && b >= 0 && b <= 100)) {
      $('rankInfo').textContent = 'Use a penalty from 0 to 10,000 and a target from 0 to 100.';
      return;
    }
    const win = model.optimizeBand(gridBands[sampleCount], a, b);
    best = win.id;
    select(best);
    $('rankInfo').textContent =
      'Best of 4,096 layouts · ' +
      format(win.cost) +
      '. Each score sums ' +
      a +
      ' |S₁₁|² + (' +
      b +
      ' − D)² across ' +
      sampleCount +
      ' frequencies. ' +
      (sampleCount === 41 ? 'The denser display uses rounded responses.' : '');
  }
  function feedback() {
    const entry = D.feedback,
      i = +$('current').value,
      v = entry.points[i];
    $('amps').textContent = format(v.peak_A * 1000, 1) + ' mA';
    $('feedback').innerHTML =
      stat('Dissipation', format(v.contact_W * 1000, 4), 'mW') +
      stat('Contact heating', format(v.max_temperature_rise_K, 4), 'K') +
      stat('Opening', format(v.max_displacement_nm, 4), 'nm') +
      stat('Sheet resistance', format(v.max_sheet_ohm, 6), 'Ω') +
      stat('Reflection', format(v.reflection_db, 5), 'dB');
    $('resistance').innerHTML = chart(
      entry.points.map((a) => [a.peak_A, a.max_sheet_ohm]),
      null,
      [0, 0.32],
      [0.12, 0.1208],
      'A',
      v.peak_A,
    );
    $('lossText').textContent =
      'At maximum drive, holding the gap fixed gives ' +
      format(entry.fixed_gap.reflection_db, 6) +
      ' dB. Allowing expansion gives ' +
      format(entry.final.reflection_db, 6) +
      ' dB.';
    const heat = thermalMode === 'temperature',
      maps = heat ? entry.temperature_map : entry.motion_map;
    if (!maps) return;
    const values = maps.map((row) =>
      row.map((a) => sum(a.map((v, k) => v * entry.points[i].folded_power_W[k]))),
    );
    const max = Math.max(...values.flat());
    const divisor = max > 0 ? max : 1;
    const { ctx, w, h } = stage.context($('thermal'));
    if (!w) return;
    const k = Math.min(w / (63 * 1.55), h / (63 * 0.95));
    function project(i, j, v) {
      return [
        w / 2 + (i - j) * 0.695 * k,
        h * 0.6 + (i + j - 63) * 0.328 * k - (v / divisor) * k * 17,
      ];
    }
    for (let i = 0; i < 62; i++)
      for (let j = 0; j < 62; j++) {
        const value = values[j][i];
        ctx.beginPath();
        for (const [x, y] of [
          [i, j],
          [i + 1, j],
          [i + 1, j + 1],
          [i, j + 1],
        ]) {
          const p = project(x, y, values[y][x]);
          x === i && y === j ? ctx.moveTo(...p) : ctx.lineTo(...p);
        }
        ctx.closePath();
        ctx.fillStyle = stage.palette(0.14 + 0.83 * (value / divisor) ** 0.36);
        ctx.fill();
        ctx.strokeStyle = stage.palette(0.1 + 0.78 * (value / divisor) ** 0.36);
        ctx.lineWidth = 0.6;
        ctx.stroke();
      }
    $('thermalLegend').textContent =
      'Surface maximum ' +
      max.toPrecision(5) +
      (heat ? ' K' : ' nm') +
      ' · Height normalized to this sample';
    $('thermalNote').textContent =
      'Six groups of resistive feed edges heat the substrate. Thermal expansion opens a compliant contact and raises its resistance. This example uses assumed material properties. The chart exaggerates height and uses a nonlinear color scale.';
  }
  function audit() {
    const evidence = current.key ? current : saved('challenger');
    const c = evidence.cert,
      checks = evidence.checks,
      r = D.run;
    const table = (headers, rows) =>
      '<div class="overflow"><table><thead><tr>' +
      headers.map((x) => '<th>' + x + '</th>').join('') +
      '</tr></thead><tbody>' +
      rows.map((row) => '<tr>' + row.map((x) => '<td>' + x + '</td>').join('') + '</tr>').join('') +
      '</tbody></table></div>';
    $('audit').innerHTML =
      '<article class="panel"><h2>' +
      evidence.name +
      ' · Five checks</h2><p>Each row compares a reconstructed field with the original staggered-grid equations, then a separate checker bounds the error in the stored matrix solution.</p>' +
      table(
        ['GHz', 'Field residual', 'Inverse defect', 'Endpoint gap'],
        checks.map((v, i) => [
          v.measurements.ghz,
          power(v.relative_feed),
          power(c.checks[i].defect_upper),
          power(c.checks[i].max_endpoint_gap),
        ]),
      ) +
      '<p>The field residual uses the six feed edges for normalization. The inverse defect must be below one. The endpoint gap is the largest absolute distance to an enclosing interval boundary across both reflection components, directivity and objective.</p></article>' +
      '<article class="panel"><h2>Reproduction</h2>' +
      stat('Grid unknowns', r.unknowns.toLocaleString('en-US')) +
      stat('Independent top edges', r.design.toLocaleString('en-US')) +
      stat('Peak footprint', format(r.peak / 1e9), 'GB') +
      stat('Cold run', format(r.time / 60, 1), 'min') +
      '<p>' +
      r.hardware +
      ' · ' +
      r.trials +
      ' proposals, ' +
      r.accepted +
      ' accepted. The published pattern matched on all 441 tiles. Release ' +
      r.release +
      '.</p></article>' +
      '<article class="panel"><h2>How much work changed?</h2><p>For 4,096 layouts at five frequencies, the branch tree removes a tile’s electrical unknowns as soon as the remaining choices no longer need them.</p>' +
      table(
        ['Method', 'Evaluation', 'With conditioning'],
        [
          ['Tree', r.comparison.tree],
          ['Parallel LU', r.comparison.parallel_lu],
          ['LAPACK', r.comparison.lapack],
        ].map(([k, v]) => [k, format(v) + ' s', format(v + r.prep) + ' s']),
      ) +
      '<p>Sum of three-run medians. Both comparisons start with a compiled antenna. Frequency precomputation and verification are separate costs.</p></article>' +
      '<article class="panel"><h2>Limits of the evidence</h2><p>The interval check treats the stored response coefficients as exact. The full-field check measures a residual. Neither establishes continuum error, material uncertainty, fabrication tolerance or a continuous-band guarantee.</p><p>The feedback example is a separate resistive contact model.</p></article>' +
      '<article class="panel"><h2>Is the ranking resolved?</h2><p>Under the fixed five-point objective, layout ' +
      S.certificate.candidate +
      ' leads the 4,096-member family. Its upper score bound is ' +
      (Math.ceil(S.certificate.candidate_interval[1] * 1e8) / 1e8).toFixed(8) +
      '. The smallest lower bound among other layouts is ' +
      (Math.floor(S.certificate.other_lower_bound * 1e8) / 1e8).toFixed(8) +
      ' for layout ' +
      S.certificate.nearest_lower_index +
      '.</p><p>The integer and interval checks took ' +
      format(S.certificate.wall_s / 60, 1) +
      ' min. This result covers the twelve selected groups and the stored operators.</p></article>' +
      '<article class="panel"><h2>The frequency gap</h2><p>Of ' +
      S.hidden.coarse.toLocaleString('en-US') +
      ' five-point passes, ' +
      S.hidden.missed.length +
      ' failed the denser test. A separate field solve on layout ' +
      S.hidden.worst +
      ' gave ' +
      format(D.refined_peak.full.measurements.reflection_db, 3) +
      ' dB at ' +
      format(D.refined_peak.spec.ghz, 5) +
      ' GHz. The 401-point estimate identified no further threshold failures.</p><button id="inspectMiss" class="text-button">Open the missed peak →</button></article>';
    $('inspectMiss').onclick = showMiss;
  }
  const cooling = LightconeCooling(window.LC_BULK);
  const allocation = () =>
    cooling.experiment($('allocation').valueAsNumber, $('distance').valueAsNumber);
  function drawCooling() {
    const {
      field,
      bands,
      probe,
      proof,
      lead,
      gap,
      setback,
      width: cols,
      height: rows,
    } = allocation();
    const first = probe.x;
    const second = 65 - first;
    $('splitLabel').textContent = 'A  ' + first + '   /   B  ' + second;
    $('distanceLabel').textContent = setback.toLocaleString('en-US');
    const pass = proof.claim.status === 'certified';
    $('bulkReadout').innerHTML =
      stat('Probe estimate', format(probe.center, 8), '', 'primary') +
      stat('Error at most', power(probe.r)) +
      stat('Requested error', power(3e-8)) +
      stat('Result', pass ? 'Certified' : 'Unresolved');
    $('bulkDecision').textContent =
      (gap > 0
        ? 'A ' +
          lead +
          ' and B ' +
          (65 - lead) +
          ' give the lowest temperature even if the distant losses vary.'
        : 'The intervals overlap. These bounds cannot distinguish the two leading splits.') +
      (pass
        ? ' The interval meets the requested accuracy.'
        : ' The bound is too wide at this distance.');
    $('bulkDecision').style.color = pass ? 'var(--muted)' : 'var(--warning)';
    $('bestSplit').disabled = gap <= 0;
    const { ctx, w, h } = stage.context($('bulkField'));
    if (!w || !h) return;
    const cell = Math.min((w - 12) / cols, (h - 38) / rows);
    const left = (w - cell * cols) / 2,
      top = (h - rows * cell - 28) / 2;
    const place = (x, z) => [
      left + (x + Math.floor(cols / 2) + 0.5) * cell,
      top + (rows - 0.5 - z) * cell,
    ];
    // Fixed range across the family. The two source strengths stay constant.
    for (let j = 0; j < rows; j++)
      for (let i = 0; i < cols; i++) {
        const v = field[j * cols + i];
        ctx.fillStyle = stage.palette(Math.log1p(Math.max(v, 0) * 1000) / Math.log1p(1600));
        ctx.fillRect(left + i * cell, top + j * cell, cell - 0.55, cell - 0.55);
      }
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    ctx.font = '500 12px "Public Sans",sans-serif';
    for (const [x, z, label, power] of [
      [0, 2, 'A', first],
      [1, 3, 'B', second],
    ]) {
      const [cx, cy] = place(x, z);
      const r = cell * (0.18 + 0.26 * Math.sqrt(power / 64));
      ctx.fillStyle = '#102231';
      ctx.strokeStyle = '#9eeaff';
      ctx.lineWidth = 1.8;
      ctx.beginPath();
      ctx.arc(cx, cy, r, 0, 2 * Math.PI);
      ctx.fill();
      ctx.stroke();
      const p = cx + (x === 0 ? -3 : 3) * cell,
        q = cy - 4.1 * cell;
      ctx.beginPath();
      ctx.moveTo(cx, cy - r);
      ctx.lineTo(p, q + 11);
      ctx.stroke();
      ctx.fillStyle = '#b7f2ff';
      ctx.fillText(label + ' · ' + power, p, q);
    }
    for (const x of [-1, 2]) {
      const [cx, cy] = place(x, 1);
      ctx.fillStyle = '#f4b272';
      ctx.strokeStyle = '#6a3009';
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.arc(cx, cy, Math.max(2, cell * 0.22), 0, Math.PI * 2);
      ctx.fill();
      ctx.stroke();
    }
    const [cx, cy] = place(0, 1);
    for (const sw of [3.8, 1.7]) {
      ctx.strokeStyle = sw > 2 ? '#05212a' : 'white';
      ctx.lineWidth = sw;
      ctx.beginPath();
      ctx.moveTo(cx - cell * 0.37, cy);
      ctx.lineTo(cx + cell * 0.37, cy);
      ctx.moveTo(cx, cy - cell * 0.37);
      ctx.lineTo(cx, cy + cell * 0.37);
      ctx.stroke();
    }
    ctx.fillStyle = '#889ba8';
    ctx.fillRect(left, top + cell * rows, cols * cell, 1.5);
    ctx.fillText('Grounded face', w / 2, top + cell * rows + 17);
    const c = stage.context($('budgetCurve'));
    const a = c.ctx,
      firstY = Math.min(...bands.map((b) => b.low)),
      lastY = Math.max(...bands.map((b) => b.high));
    const x = (i) => 54 + ((c.w - 69) * (i - 1)) / 63,
      y = (t) => c.h - 27 - ((c.h - 44) * (t - firstY)) / (lastY - firstY);
    a.font = '11px "Public Sans",sans-serif';
    a.textAlign = 'right';
    a.fillStyle = '#a1a4ac';
    for (let i = 0; i <= 2; i++) {
      const v = firstY + ((lastY - firstY) * i) / 2;
      a.fillStyle = '#a1a4ac';
      a.fillText(format(v, 4), 46, y(v) + 4);
      a.fillStyle = '#313239';
      a.fillRect(54, y(v), c.w - 69, 1);
    }
    a.textAlign = 'center';
    a.fillStyle = '#a1a4ac';
    for (const i of [1, 16, 32, 48, 64]) a.fillText(i, x(i), c.h - 5);
    a.fillStyle = '#70d8e852';
    a.beginPath();
    for (const b of bands) a.lineTo(x(b.x), y(b.high));
    for (const b of bands.slice().reverse()) a.lineTo(x(b.x), y(b.low));
    a.closePath();
    a.fill();
    a.beginPath();
    a.strokeStyle = '#67cde4';
    a.lineWidth = 1.6;
    for (const b of bands) a.lineTo(x(b.x), y(b.center));
    a.stroke();
    a.fillStyle = 'white';
    a.beginPath();
    a.arc(x(first), y(probe.center), 4.2, 0, Math.PI * 2);
    a.fill();
  }
  $('allocation').oninput = drawCooling;
  $('distance').oninput = drawCooling;
  $('bestSplit').onclick = () => {
    $('allocation').value = window.LC_BULK.budget.winner;
    drawCooling();
  };
  $('bulkReset').onclick = () => {
    $('distance').value = window.LC_BULK.distances.indexOf(350000);
    $('bestSplit').onclick();
  };
  function download() {
    const evidence = page === 'proof' && !current.key ? saved('challenger') : current;
    const doc =
      page === 'material' || page === 'quantum' || page === 'resolution'
        ? extended.exportView(page)
        : page === 'space'
          ? {
              view: page,
              layout: selection,
              tiles: bitsToTiles(selection),
              band: branch(selection).band,
              samples: model.readings(selection),
              sample_count: sampleCount,
              weight: +$('weight').value,
              target: +$('target').value,
            }
          : page === 'coupling'
            ? { view: page, drive: D.feedback.points[+$('current').value] }
            : {
                view: page,
                ghz: freq,
                layout: evidence.name,
                tiles: evidence.tiles,
                band: evidence.band,
                samples: evidence.samples,
                verification: evidence.cert,
                checks: evidence.checks,
                extra_solve:
                  evidence.code === S.hidden.worst && !evidence.program
                    ? D.refined_peak
                    : undefined,
              };
    const link = document.createElement('a');
    link.href = URL.createObjectURL(
      new Blob(
        [page === 'bulk' ? cooling.serialize(allocation().proof) : JSON.stringify(doc, null, 2)],
        { type: 'application/json' },
      ),
    );
    link.download = 'lightcone-' + page + '.json';
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 1000);
  }
  function showMiss() {
    selection = S.hidden.worst;
    freq = S.hidden.ghz;
    current = branch(selection);
    writeCode();
    setPage('field');
    stage.show('electric');
    $('consoleStatus').textContent = 'Confirmed missed peak';
  }
  $('miss').onclick = showMiss;
  $('fineFreq').oninput = () => {
    freq = 25 + Number($('fineFreq').value) / 4;
    writeCode();
    render();
  };
  all('[data-page]').forEach((b) => (b.onclick = () => setPage(b.dataset.page)));
  all('[data-design]').forEach((b) => (b.onclick = () => preset(b.dataset.design)));
  all('[data-thermal]').forEach(
    (b) =>
      (b.onclick = () => {
        thermalMode = b.dataset.thermal;
        all('[data-thermal]').forEach((v) => v.setAttribute('aria-pressed', String(v === b)));
        feedback();
      }),
  );
  $('current').max = D.feedback.points.length - 1;
  $('current').value = $('current').max;
  $('current').oninput = feedback;
  $('codeNumber').onchange = () => select($('codeNumber').valueAsNumber);
  $('scatter').onclick = (e) => {
    const r = e.currentTarget.getBoundingClientRect();
    const dist = scatterPos.map(([x, y]) =>
      Math.hypot(x + r.left - e.clientX, y + r.top - e.clientY),
    );
    select(dist.indexOf(Math.min(...dist)));
  };
  $('tilemap').onclick = (e) => {
    const r = e.currentTarget.getBoundingClientRect();
    const i = Math.floor((21 * (e.clientX - r.left)) / r.width),
      j = Math.floor((21 * (e.clientY - r.top)) / r.height);
    const bit = F.locations.findIndex(
      ([x, y]) => Math.min(i, 20 - i) === x && Math.min(j, 20 - j) === y,
    );
    if (bit >= 0) select(selection ^ (1 << bit));
  };
  $('rerank').onclick = rank;
  $('rankInfo').textContent =
    'Select a point or toggle a blue-outlined group. Each edit mirrors across both axes.';
  $('openLayout').onclick = () => {
    current = branch(selection);
    freq = 30;
    writeCode();
    setPage('field');
    stage.show(current.key ? 'electric' : 'solid');
  };
  $('run').onclick = execute;
  $('code').oninput = lineNumbers;
  $('code').onkeydown = (e) => {
    if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) {
      e.preventDefault();
      execute();
    }
  };
  $('download').onclick = download;
  $('help').onclick = () => $('syntax').showModal();
  $('closeDialog').onclick = () => $('syntax').close();
  $('example').onclick = () => {
    $('code').value = 'optimize(450, 12)\nfrequency(30)';
    lineNumbers();
    $('syntax').close();
    $('code').focus();
  };
  const resize = new ResizeObserver(() => {
    if (page === 'space') select(selection);
    if (page === 'coupling') feedback();
    if (page === 'bulk') drawCooling();
  });
  resize.observe($('scatter'));
  resize.observe($('thermal'));
  resize.observe($('bulkField'));
  lineNumbers();
  setPage('field');
  if (
    !document.body.hasAttribute('data-offline') &&
    location.protocol === 'http:' &&
    ['127.0.0.1', 'localhost'].includes(location.hostname)
  ) {
    fetch('/api/health')
      .then((r) => (r.ok ? r.json() : null))
      .then((doc) => {
        if (doc?.ready) {
          remote = true;
          $('mode').textContent = 'Engine connected';
        }
      })
      .catch(() => {});
  }
})();
