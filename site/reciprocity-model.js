// Embedded 2+1D, p = 1 throughout. See notes/timelike-reciprocity.md, R1–R3.
// Each pair lists the negative and positive character widths in (0, q/2).
const widths = {
  5:  [[2], [1]],
  8:  [[3], [1]],
  12: [[5], [1]],
  13: [[2, 5, 6], [1, 3, 4]],
  17: [[3, 5, 6, 7], [1, 2, 4, 8]],
  24: [[7, 11], [1, 5]],
  40: [[7, 11, 17, 19], [1, 3, 9, 13]],
};
export const discriminants = Object.keys(widths).map(Number);
const cap = 0.2629091447485228; // directional_coefficients(3, 1/2)[1]
export const earlyEnd = 1 / 8;

// These displayed periods are separate from the longer sums with tail
// corrections used to estimate the compensating tab and coefficient.
function pulses(q, a, count = 100) {
  const intervals = [];
  for (let k = count - 1; k >= 0; k--) {
    const start = 1 / (k*q + a);
    const end = 1 / Math.max(8, k*q);
    if (start < end) intervals.push([start, end]);
  }
  return intervals;
}

// Symmetric difference of disjoint pulses with a delayed copy in the window.
// Every endpoint toggles parity, including coincidences and cross-pulse overlap.
export function changedIntervals(intervals, delay) {
  const ends = intervals.flatMap(([a, b]) => [a, b, a + delay, b + delay]);
  ends.sort((a, b) => a - b);
  const changed = [];
  for (let i = 0; i < ends.length && ends[i] < earlyEnd; i += 2) {
    if (ends[i] < ends[i+1]) changed.push([ends[i], Math.min(earlyEnd, ends[i+1])]);
  }
  return changed;
}

function lane(q, a) {
  const x = a/q, count = 4096;
  // Integrate the triangular loss in R2 by parts on each period. For
  // T(k) = sqrt(k+x)-sqrt(k)+sqrt(k+1-x)-sqrt(k+1), the leading tail
  // is x(1-x)/(2 sqrt(count)); midpoint expansion leaves O(count^-5/2).
  let sum = x*(1-x)/(2*Math.sqrt(count));
  let duration = a/(q*q*count); // first tail term of the pulse lengths
  for (let k = 0; k < count; k++) {
    sum += (Math.sqrt(k+x) - Math.sqrt(k)) - (Math.sqrt(k+1) - Math.sqrt(k+1-x));
    duration += Math.max(0, 1/Math.max(8, k*q) - 1/(k*q+a));
  }
  return {a, intervals: pulses(q, a), tabEnd: 0.5 - duration, loss: 4*sum/Math.sqrt(q)};
}

// Independent of the widths and loss integral: count roots of a maximal
// order generator modulo each prime, including 2 and ramified primes.
function splitting(q, prime) {
  const k = q % 4, m = (q-k)/4;
  let roots = 0;
  for (let x = 0; x < prime; x++) {
    if ((x*x-k*x-m) % prime === 0) roots++;
  }
  return roots - 1;
}

function primeProducts(q) {
  // For alpha = 1/2, p = 1, R3 reduces to cap/(2 pi) times L(3/2, chi).
  const steps = [];
  let value = cap/(2*Math.PI);
  for (let prime = 2; steps.length < 64; prime++) {
    if (steps.some(step => prime % step.prime === 0)) continue;
    const sign = splitting(q, prime);
    const factor = 1/(1 - sign/prime**1.5);
    value *= factor;
    // Evenness identifies residues r and q-r; nonunits have no lane.
    const r = prime % q, a = sign === 0 ? null : Math.min(r, q-r);
    steps.push({prime, sign, a, factor, value});
  }
  return steps;
}

export function comparison(q) {
  const regions = widths[q].map(list => {
    const lanes = list.map(a => lane(q, a));
    return {lanes, coefficient: cap/2 * lanes.reduce((s, l) => s + l.loss, 0)};
  });
  const n = regions[0].lanes.length, volume = 11*n/8;
  return {q, regions, volume, area: n + 1 + 2*volume,
    gap: regions[0].coefficient - regions[1].coefficient, steps: primeProducts(q)};
}
