const assert = require('node:assert/strict');
const fs = require('node:fs');
function read(file) {
  const code = fs.readFileSync('lightcone/web/' + file + '.js', 'utf8').trim();
  return JSON.parse(code.slice(code.indexOf('=') + 1, -1));
}
const trace = require('../lightcone/web/solver.js')(read('operator'));
const lab = read('data');
let maxError = 0,
  maxResidual = 0;
const layouts = process.argv.includes('--full')
  ? Array.from({ length: 4096 }, (_, i) => i)
  : Array.from(
      new Set([
        0,
        1,
        3,
        7,
        255,
        1044,
        1046,
        4095,
        ...Array.from({ length: 32 }, (_, i) => i * 127),
      ]),
    );
for (const code of layouts) {
  lab.frequency.forEach((g, i) => {
    const val = trace.solve(code, g),
      target = lab.family.values[code][i];
    [val.s11[0], val.s11[1], val.directivity].forEach(
      (x, j) => (maxError = Math.max(maxError, Math.abs(x - target[j]))),
    );
    maxResidual = Math.max(maxResidual, val.residual);
  });
}
assert.ok(maxError < 1e-8 && maxResidual < 1e-8);
assert.throws(() => trace.solve(-1, 30));
assert.throws(() => trace.solve(42, 30, -0.1));
assert.throws(() => trace.solve(4096, 30));
assert.throws(() => trace.solve(123, 25.9));
const loading = [0, 0.12, 1, 10, 100].map((s) => trace.solve(1046, 30, s));
assert.ok(loading[4].reflection_db !== loading[0].reflection_db);
console.log(
  JSON.stringify({ checks: layouts.length * 5, maxError, maxResidual, loading }, null, 2),
);
