const fs = require('node:fs');
const assert = require('node:assert/strict');
function data(name) {
  const source = fs.readFileSync('lightcone/web/' + name + '.js', 'utf8').trim();
  return JSON.parse(source.slice(source.indexOf('=') + 1, -1));
}
const D = data('data'),
  S = data('spectra');
const solver = require('../lightcone/web/solver.js')(data('operator'));
const model = require('../lightcone/web/program.js')(D, S, solver);
const result = model.execute('optimize(200, 15)\nfrequency(30)');
assert.equal(result.next.key, 'challenger');
assert.equal(result.ranked.id, S.certificate.candidate);
assert.ok(Math.abs(result.ranked.cost - 73.58003714587) < 1e-7);
assert.ok(result.residual < 1e-9);
const drop = model.execute('branch(1802)\nfrequency(25.75)');
assert.equal(drop.g, 25.75);
assert.equal(
  drop.next.samples[3].reflection_db,
  S.hidden.worst_db < 0 ? S.hidden.direct.reflection_db : 0,
);
assert.ok(Math.abs(drop.next.samples[3].reflection_db + 6.01245272) < 1e-7);
const loaded = model.execute('design("challenger")\nsheet(1)').next;
assert.ok(loaded.band[2].reflection_db !== result.next.band[2].reflection_db);
const variant = model.execute('branch(0)\nflip(2,9)').next;
assert.equal(variant.code, 1);
const reference = model.execute('design("original")\nfrequency(26.5)').next;
assert.equal(reference.key, 'original');
const offgrid = model.execute('design("original")\nflip(2,6)');
assert.equal(offgrid.next, null);
for (const program of [
  'flip(-1,0)',
  'sheet("abc")',
  'frequency(30.55)',
  'branch(5000)',
  'sheet(1)\nfrequency(25.75)',
  'flip(10,10)',
  'evaluate(document)',
  'design("__proto__")',
]) {
  assert.throws(() => model.execute(program));
}
let coarse = 0,
  fine = 0,
  missed = [];
for (let i = 0; i < 4096; i++) {
  const s = model.readings(i);
  const ok5 = s.filter((v, j) => j % 10 === 0).every((m) => m.reflection_db <= -10);
  const ok41 = s.every((m) => m.reflection_db <= -10);
  if (ok5) coarse++;
  if (ok41) fine++;
  if (ok5 && !ok41) missed.push(i);
}
assert.equal(coarse, S.hidden.coarse);
assert.equal(fine, S.hidden.fine);
assert.deepEqual(missed, S.hidden.missed);
console.log({
  coarse,
  fine,
  missed: missed.length,
  best: result.ranked.id,
  residual: result.residual,
});
const bands = Array.from({ length: 4096 }, (_, id) =>
  model.readings(id).map((m) => [...m.s11, m.directivity]),
);
const fineWin = model.optimizeBand(bands, 200, 15);
assert.equal(fineWin.id, 605);
assert.ok(Math.abs(fineWin.cost / 41 - 10.7151172) < 0.0001);
assert.equal(D.refined_peak.spec.code, 1802);
assert.ok(Math.abs(D.refined_peak.full.measurements.reflection_db + 5.93898026) < 1e-6);
