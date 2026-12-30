'use strict';

// The display uses floating point. Exports preserve the exact rational values
// and the dyadic sink temperatures consumed by the standard-library checker.
function LightconeCooling(data) {
  const { budget, distances, curves, kernel, width, height } = data;
  const copy = (x) => JSON.parse(JSON.stringify(x));
  const decimal = (text) => {
    const [a, b = 1] = String(text).split('/');
    return Number(a) / Number(b);
  };
  if (
    budget.budget !== 65 ||
    budget.candidates.length !== 64 ||
    kernel.length !== 4 ||
    kernel.some((a) => a.length !== width * height)
  ) {
    throw Error('Invalid thermal experiment.');
  }
  function receipt(first, index) {
    if (
      !Number.isInteger(first) ||
      first < 1 ||
      first > 64 ||
      !Number.isInteger(index) ||
      !Object.hasOwn(distances, index)
    ) {
      throw Error('Choose an integer budget split and a listed loss region.');
    }
    const row = budget.candidates[first - 1];
    const [status, radius, remote, naive] = curves[first - 1][index];
    const world = copy(budget.world);
    world.sinks[0].value = first;
    world.sinks[1].value = 65 - first;
    world.passive_zones[0].lo[0] = 500000 + distances[index];
    const claim = copy(row.claim);
    claim.status = status;
    claim.radius = radius;
    claim.parts.boundary_and_zones = remote;
    claim.parts.without_cancellation = naive;
    return {
      schema: 'lightcone.sparse-heat-evidence/1',
      world,
      grid_points: '1000000000000000000',
      witness: copy(row.witness),
      claim,
    };
  }
  function experiment(first, index) {
    const proof = receipt(first, index);
    const q = proof.world.sources.map((row) => row.value);
    const sink = proof.witness.dyadic_sink_values;
    // Convert for display only. The witness preserves the original decimal integers.
    for (let i = 0; i < 2; i++) q.push((-proof.world.sinks[i].value * Number(sink[i])) / 2 ** 56);
    const field = kernel[0].map((_, i) => kernel.reduce((s, z, j) => s + z[i] * q[j], 0));
    const probeIndex = width * (height - 2) + Math.floor(width / 2);
    if (Math.abs(field[probeIndex] - decimal(proof.claim.center)) > 1e-12)
      throw Error('Unmatched kernel and probe');
    const bands = budget.candidates.map((row, i) => {
      const center = decimal(row.claim.center);
      const r = decimal(curves[i][index][1]);
      return { x: i + 1, center, r, low: center - r, high: center + r };
    });
    const lead = budget.winner;
    const gap =
      Math.min(...bands.filter((b) => b.x !== lead).map((b) => b.low)) - bands[lead - 1].high;
    return {
      proof,
      lead,
      gap,
      field,
      bands,
      probe: bands[first - 1],
      setback: distances[index],
      width,
      height,
    };
  }
  function serialize(proof) {
    const digits = proof.witness.dyadic_sink_values;
    if (!digits.every((x) => typeof x === 'string' && /^-?[0-9]+$/.test(x)))
      throw Error('Expected exact dyadic numerators');
    const data = JSON.stringify(proof);
    return data.replace(
      '"dyadic_sink_values":' + JSON.stringify(digits),
      '"dyadic_sink_values":[' + digits.join(',') + ']',
    );
  }
  return { receipt, experiment, serialize };
}

if (typeof module !== 'undefined') module.exports = LightconeCooling;
