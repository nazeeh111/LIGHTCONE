const fs = require('node:fs');
const assert = require('node:assert/strict');
const texts = fs.readFileSync('lightcone/web/bulk.js', 'utf8').trim();
const data = JSON.parse(texts.slice(texts.indexOf('=') + 1, -1));
const lab = require('../lightcone/web/cooling.js')(data);
const base = data.distances.indexOf(350000);
const best = lab.experiment(45, base);
assert.ok(Math.abs(best.gap - 9.8276334627485e-7) < 1e-14);
assert.equal(best.proof.claim.status, 'certified');
assert.equal(lab.experiment(45, 0).proof.claim.status, 'unresolved');
assert.ok(lab.experiment(45, 0).gap < 0);
for (let left = 1; left <= 64; left++)
  for (let i = 0; i < data.distances.length; i++) {
    const view = lab.experiment(left, i);
    const r = lab.serialize(view.proof);
    assert.ok(view.field.every(Number.isFinite));
    assert.equal(view.probe.x, left);
    assert.equal(JSON.parse(r).world.sinks[1].value, 65 - left);
    for (const n of view.proof.witness.dyadic_sink_values) assert.ok(r.includes(n));
    if (process.argv.includes('--export') && (i === base || left === 45))
      process.stdout.write(r + '\n');
  }
if (!process.argv.includes('--export'))
  console.log('Checked all 832 thermal views and exported numerators.');
