const fs = require('node:fs');
const assert = require('node:assert/strict');
const { ExperimentModels, ExperimentPanels } = require('../lightcone/web/experiments.js');
const source = fs.readFileSync('lightcone/web/experiments-data.js', 'utf8').trim();
const data = JSON.parse(source.slice(source.indexOf('=') + 1, -1));
const model = ExperimentModels(data);
const analysis = JSON.parse(fs.readFileSync('results/quantum-line.json'));
const lines = [
  JSON.parse(fs.readFileSync('results/spectroscopy.json')),
  JSON.parse(fs.readFileSync('results/narrow-line.json')),
  analysis.evidence,
];
assert.deepEqual(data.lines, lines);
for (const i of [0, 1, 2]) {
  const instrument = model.instrument(i);
  assert.equal(instrument.samples.length, 1025);
  assert.equal(instrument.order, i === 2 ? 22 : 18);
  assert.equal(instrument.claim.status, i === 1 ? 'unresolved' : 'certified');
  assert.equal(instrument.at(96).span > 25, i === 1);
  for (const v of instrument.samples) {
    assert(v.left >= 0 && v.left <= v.right && v.right <= 1e10);
    assert(v.span <= model.real(instrument.claim.uniform_width) * 1e6 + 0.00011);
  }
  for (const v of [-1, 1.1, 1025, '3', Infinity]) assert.throws(() => instrument.at(v));
}
for (const [f, a, b] of analysis.display) {
  const x = model.instrument(2).at(f * 128);
  assert(x.left / 1e10 <= a && x.right / 1e10 >= b);
  assert(a - x.left / 1e10 <= 1e-10 && x.right / 1e10 - b <= 1e-10);
}
for (const i of [-1, 2.5, 3, '1', null]) assert.throws(() => model.instrument(i));
const surface = model.spectrum();
assert.deepEqual(data.material.spectra.nominal, JSON.parse(fs.readFileSync('results/cosine.json')));
const controls = JSON.parse(fs.readFileSync('results/band-fields.json'));
for (const row of controls.rows) {
  const [a, b = 1] = row.strength.split('/').map(Number);
  const q = surface.project(row.ghz)(a / b);
  assert(Math.abs(q - row.pencil_power) < 1e-9);
  assert(Math.abs(q - row.power) < 1e-7);
}
if (data.material.spectra.all)
  assert.deepEqual(
    data.material.spectra.all,
    JSON.parse(fs.readFileSync('results/cosine-all.json')),
  );
for (const g of [24, Infinity, NaN, '27']) assert.throws(() => surface.project(g));
for (const t of [-0.1, 1.01, NaN, '0.2']) assert.throws(() => surface.project(28)(t));
const material = JSON.parse(fs.readFileSync('results/material.json'));
const proof = JSON.parse(fs.readFileSync('results/switches-proof.json'));
assert.deepEqual(data.switches, proof);
assert.deepEqual(data.material.projection, JSON.parse(fs.readFileSync('results/path-proof.json')));
const exposure = Array.from({ length: 4097 }, (_, i) => model.power(i / 4096));
assert.equal(exposure.indexOf(Math.min(...exposure)), 1302);
for (const c of material.checks) {
  const err = Math.abs(model.power(c.strength) - 10 ** (c.metrics.reflection_db / 10));
  assert(err < 1e-8, 'out-of-sample power error ' + err);
}
assert.deepEqual(
  model.experiment(1302 / 4096),
  JSON.parse(fs.readFileSync('examples/patterned.json')),
);
for (const t of [NaN, -0.1, Infinity, 1.1, '1', null]) assert.throws(() => model.power(t));
assert.throws(() => model.response(-1));
const first = model.response(0);
assert.equal(first.protected.length, 9);
assert.equal(first.order, 9);
assert.equal(first.words, 471);
const counts = new Int32Array(49);
const examples = new Map();
let maxdelta = 0;
for (let k = 0; k < 4096; k++) {
  const r = model.response(k),
    doc = model.crossing(k);
  counts[r.index]++;
  examples.set(r.index, doc);
  assert(Math.abs(r.at(0) - 1) < 1e-12);
  const delta = Math.max(...r.times.map((t) => Math.abs(r.at(t) - 0.5)));
  assert(delta < 1e-8);
  maxdelta = Math.max(maxdelta, delta);
  assert.deepEqual(
    doc.world.world.edits,
    proof.world.switches.filter((_, i) => (k >> i) & 1),
  );
  assert.deepEqual(doc.claim, proof.records[r.index].crossing);
  assert.deepEqual(doc.evidence.witness, proof.records[r.index].witness);
  assert.throws(() => r.at(r.horizon + 0.1));
}
for (const [i, r] of proof.records.entries()) {
  const mask = Number(r.fixed);
  assert.equal(counts[i], 2 ** (12 - mask.toString(2).replace(/0/g, '').length));
}
if (process.argv.includes('--export')) {
  for (const receipt of examples.values()) console.log(JSON.stringify(receipt));
  return;
}
if (process.argv.includes('--values')) {
  console.log(JSON.stringify(exposure));
  return;
}
// Exercise panel state transitions using the real identifiers and input data.
const markup = fs.readFileSync('lightcone/web/index.html', 'utf8');
const elements = new Map();
const buttons = [];
function control() {
  const tags = {};
  const item = {
    dataset: {},
    style: {},
    children: [],
    textContent: '',
    innerHTML: '',
    setAttribute: (k, v) => (tags[k] = v),
    getAttribute: (k) => tags[k],
    classList: { toggle() {} },
    appendChild(c) {
      this.children.push(c);
      buttons.push(c);
    },
  };
  return item;
}
for (const m of markup.matchAll(/id="([^"]+)"/g)) elements.set(m[1], control());
for (const m of markup.matchAll(/data-(spin|material)-view="(\w+)"/g)) {
  const b = control();
  b.dataset[m[1] + 'View'] = m[2];
  buttons.push(b);
}
global.document = {
  getElementById(name) {
    assert(elements.has(name), 'unknown id ' + name);
    return elements.get(name);
  },
  querySelectorAll(key) {
    const field = {
      '[data-switch-bit]': 'switchBit',
      '[data-material-view]': 'materialView',
      '[data-spin-view]': 'spinView',
    }[key];
    assert(field, key);
    return buttons.filter((b) => b.dataset[field] !== undefined);
  },
  createElement() {
    return control();
  },
};
const pixels = elements.get('surfacePixels'),
  wrap = elements.get('surfaceWrap');
pixels.width = 641;
pixels.height = 251;
let image;
pixels.getContext = (kind) => {
  assert.equal(kind, '2d');
  return {
    createImageData(w, h) {
      return { width: w, height: h, data: new Uint8ClampedArray(w * h * 4) };
    },
    putImageData(v) {
      image = v;
    },
  };
};
wrap.getBoundingClientRect = () => ({ top: 10, left: 20, width: 700, height: 280 });
wrap.setPointerCapture = (id) => {
  wrap.pointer = id;
};
wrap.hasPointerCapture = (id) => wrap.pointer === id;
const panels = ExperimentPanels(data);
panels.material();
assert.equal(elements.get('materialDB').textContent, '−16.23 dB');
elements.get('materialReset').onclick();
assert.equal(elements.get('materialDB').textContent, '−5.94 dB');
elements.get('materialStrength').oninput({ target: { valueAsNumber: 2048 } });
assert.equal(panels.exportView('material').strength, 0.5);
buttons.find((b) => b.dataset.materialView === 'band').onclick();
assert.equal(panels.exportView('material').strength, 1302 / 4096);
assert.equal(elements.get('materialPlot').innerHTML.match(/<circle/g).length, 82);
assert.equal(elements.get('materialBoard').innerHTML.match(/<polygon/g).length, 882);
buttons.find((b) => b.dataset.materialView === 'map').onclick();
assert.equal(elements.get('mapView').hidden, false);
assert.equal(elements.get('materialBoard').hidden, true);
assert.equal(image.data.length, 641 * 251 * 4);
assert(image.data.every((v, i) => i % 4 !== 3 || v === 255));
assert(new Set(image.data).size > 170);
assert.equal(panels.exportView('material').grid, 'nominal');
wrap.onpointerdown({ clientX: 370, clientY: 150, pointerId: 2 });
let point = panels.exportView('material');
assert.equal(point.ghz, 30);
assert.equal(point.strength, 0.5);
assert.equal(elements.get('surfaceMarker').style.left, '50%');
assert.equal(elements.get('surfaceMarker').style.top, '50%');
wrap.onpointermove({ clientX: 750, clientY: -50, pointerId: 2 });
assert.equal(panels.exportView('material').ghz, 35);
assert.equal(panels.exportView('material').strength, 0);
elements.get('mapGHz').oninput({ target: { valueAsNumber: 27.4 } });
elements.get('mapEps').oninput({ target: { valueAsNumber: 2.75 } });
point = panels.exportView('material');
assert.equal(point.ghz, 27.4);
assert.equal(point.strength, 0.3);
elements.get('mapOptimum').onclick();
assert.equal(panels.exportView('material').strength, 0.3190514534);
assert.match(elements.get('mapFinding').textContent, /proof/);
elements.get('mapReset').onclick();
assert.equal(elements.get('mapReflection').textContent, '−5.94 dB');
elements.get('mapWorst').onclick();
assert(Math.abs(panels.exportView('material').ghz - 25.85693) < 0.01);
if (data.material.spectra.all) {
  elements.get('fineMesh').onclick();
  assert.equal(panels.exportView('material').grid, 'all');
  elements.get('mapEdge').onclick();
  assert.equal(elements.get('mapReflection').textContent, '−9.56 dB');
  assert.equal(elements.get('mapOtherDB').textContent, '−12.49 dB');
  assert.equal(panels.exportView('material').ghz, 25);
  elements.get('mapJoint').onclick();
  assert.equal(panels.exportView('material').strength, 0.26446944875);
  assert.match(elements.get('mapFinding').textContent, /no material/);
  elements.get('referenceMesh').onclick();
}
buttons.find((b) => b.dataset.materialView === 'path').onclick();
assert.equal(elements.get('mapView').hidden, true);
assert.equal(panels.exportView('material').strength, 0.5);
panels.quantum();
assert.equal(elements.get('spinWords').textContent, '471');
elements.get('spinCode').onchange({ target: { valueAsNumber: 2315 } });
assert.deepEqual(panels.exportView('quantum'), model.crossing(2315));
for (const b of document.querySelectorAll('[data-switch-bit]')) b.onclick();
assert.equal(elements.get('spinCode').value, 2315 ^ 4095);
elements.get('spinEarliest').onclick();
const min = Number(elements.get('spinCross').textContent);
elements.get('spinLatest').onclick();
const max = Number(elements.get('spinCross').textContent);
assert(min < 0.775 && max > 0.7937);
buttons.find((b) => b.dataset.spinView === 'classes').onclick();
assert.equal(elements.get('spinPlot').innerHTML.match(/<circle/g).length, 51);
const last = panels.exportView('quantum');
buttons.find((b) => b.dataset.spinView === 'spectrum').onclick();
assert.equal(elements.get('spinControls').hidden, true);
assert.equal(elements.get('lineControls').hidden, false);
for (const [i, id] of ['lineBroad', 'lineNarrow', 'lineDeep'].entries()) {
  elements.get(id).onclick();
  assert.equal(elements.get('lineDecision').textContent, i === 1 ? 'Unresolved' : 'Certified');
  assert.equal(elements.get('lineSites').textContent, i === 2 ? '23' : '19');
  assert.deepEqual(panels.exportView('quantum'), lines[i]);
  elements.get('lineWitness').onclick();
  assert.equal(elements.get('lineFrequency').textContent, '0.750000');
  elements.get('lineMaximum').onclick();
  assert(Math.abs(Number(elements.get('lineFrequency').textContent) - 1) < 0.05);
}
elements.get('lineTick').oninput({ target: { valueAsNumber: 128 } });
assert.equal(elements.get('lineFrequency').textContent, '1.000000');
assert.equal(elements.get('lineWidth').textContent, '24.64 ppm');
buttons.find((b) => b.dataset.spinView === 'signal').onclick();
assert.deepEqual(panels.exportView('quantum'), last);
assert.equal(elements.get('spinControls').hidden, false);
assert.equal(elements.get('lineControls').hidden, true);
const periodicFields = JSON.parse(fs.readFileSync('results/periodic-fields.json'));
const order = ['left', 'right', 'left', 'right', 'right'];
const responseExports = [];
const modePictures = new Map();
for (const id of ['modeLeft', 'modeRight']) {
  const layer = elements.get(id);
  layer.width = 320;
  layer.height = 200;
  layer.getContext = (kind) => {
    assert.equal(kind, '2d');
    return {
      createImageData: (w, h) => ({ width: w, height: h, data: new Uint8ClampedArray(w * h * 4) }),
      putImageData: (raster) => modePictures.set(id, raster),
    };
  };
}
panels.resolution();
assert.equal(elements.get('lossGap').textContent, '+0.012486');
assert.equal(elements.get('modeSlots').textContent, (3 * 225 ** 3).toLocaleString('en-US'));
const beforeSlice = modePictures.get('modeLeft');
elements.get('modePhase').oninput({ target: { valueAsNumber: -42 } });
assert.notDeepEqual(modePictures.get('modeLeft').data, beforeSlice.data);
assert.equal(elements.get('phaseReadout').textContent, '−0.42 π');
for (const [i, btn] of ['cut111', 'cut112', 'cut113', 'cut114', 'cutExact'].entries()) {
  elements.get(btn).onclick();
  for (const [j, name] of ['modeNominal', 'modeUniform', 'modeSpatial'].entries()) {
    elements.get(name).onclick();
    const result = panels.exportView('resolution');
    assert.equal(result.world.cutoff ?? 'continuum', periodicFields.checks[i].cutoff);
    assert.equal(
      result.claim.winner ?? 'varies',
      j === 2 && (i === 1 || i === 2) ? 'unresolved' : j === 1 && i === 1 ? 'varies' : order[i],
    );
    responseExports.push(result);
  }
  const view = model.modeRecord(i, 'nominal');
  const record = periodicFields.checks[i];
  assert.equal(view.left, record.left.power);
  assert.equal(view.right, record.right.power);
  for (const [side, part] of ['left', 'right'].entries()) {
    assert.deepEqual(data.resolution[i].fields[side].rows, record[part].rows);
    const pixels = new Uint8ClampedArray(81 * 51 * 4);
    const z = Math.PI * 0.12,
      densities = model.slice(i, side, z, pixels, 81, 51);
    assert(pixels.every((v, p) => p % 4 !== 3 || v === 255));
    for (const [x, y] of [
      [0, 0],
      [80, 50],
      [40, 25],
      [7, 19],
    ]) {
      let amp = Array(6).fill(0);
      for (const [k, l, m, ...values] of record[part].rows) {
        const arg = k * ((x + 0.5) / 81 - 0.5) + l * (0.5 - (y + 0.5) / 51) * 0.625 + m * z;
        amp = amp.map(
          (v, j) => v + (Number(values[j]) * Math.cos(arg) * (k || l || m ? 2 : 1)) / 2 ** 58,
        );
      }
      const direct = amp.reduce((s, a) => s + 0.18 * a * a, 0);
      assert(Math.abs(direct - densities[81 * y + x]) < 1e-9);
    }
  }
}
assert.equal(elements.get('modeSlots').textContent, 'Unbounded');
assert.throws(() => model.modeRecord(9, 'nominal'));
assert.throws(() => model.modeRecord(0, 'bands'));
assert.throws(() => model.slice(1, 0, 12, new Uint8ClampedArray(4), 1, 1));
if (process.argv.includes('--cutoffs')) {
  for (const row of responseExports) console.log(JSON.stringify(row));
  return;
}
if (process.argv.includes('--graphics')) {
  const figure = () => ({
    left: Buffer.from(modePictures.get('modeLeft').data).toString('base64'),
    right: Buffer.from(modePictures.get('modeRight').data).toString('base64'),
    gap: elements.get('resolutionGraph').innerHTML,
    label: ['lossLeft', 'lossRight', 'modeAnswer', 'modeLead', 'lossGap'].map(
      (id) => elements.get(id).textContent,
    ),
  });
  const out = [];
  elements.get('modePhase').oninput({ target: { valueAsNumber: 0 } });
  elements.get('modeNominal').onclick();
  for (const id of ['cut111', 'cut112', 'cut113', 'cut114', 'cutExact']) {
    elements.get(id).onclick();
    out.push(figure());
  }
  console.log(JSON.stringify(out));
  return;
}
for (const [id, item] of elements) assert(!/NaN|Infinity|undefined/.test(item.innerHTML), id);
console.log({
  powers: exposure.length,
  settings: model.lookup.length,
  classes: examples.size,
  maxdelta,
  min,
  max,
});
