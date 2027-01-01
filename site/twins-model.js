// The inputs to the gain calculation are just two orderings of the dots.
// The second calculation, further down, uses the continuum spectrum instead.
function random(seed) {
  return () => {
    seed = (seed + 0x6D2B79F5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = t + Math.imul(t ^ (t >>> 7), 61 | t) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

export function sprinkle(count, k, seed) {
  const draw = random(seed);
  const points = Array.from({length: count}, () => {
    const a = draw(), b = draw();
    const u = k ? -Math.expm1(a * Math.log1p(-k)) / k : a;
    return {u, v: b / (1 - k * u * (1 - b))};
  }).sort((a, b) => a.u - b.u);
  const order = Array.from(points.keys()).sort((a, b) => points[a].v - points[b].v);
  const ranks = new Int32Array(count);
  order.forEach((index, rank) => { ranks[index] = rank; });
  return {points, ranks};
}

// For each row, sum over earlier events with smaller second rank. Reversing
// both orderings applies the transpose. A prefix tree avoids an N² array.
export function pastSum(ranks, x, transpose = false) {
  const n = ranks.length, tree = new Float64Array(n+1), y = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const row = transpose ? n-1-i : i;
    const rank = transpose ? n-1-ranks[row] : ranks[row];
    let sum = 0;
    for (let j = rank; j > 0; j -= j & -j) sum += tree[j];
    y[row] = sum / n;
    for (let j = rank+1; j <= n; j += j & -j) tree[j] += x[row];
  }
  return y;
}

function dot(x, y) {
  let s = 0;
  for (let j = 0; j < x.length; j++) s += x[j] * y[j];
  return s;
}

function orthonormalize(vectors) {
  vectors.forEach((x, i) => {
    for (let k = 0; k < i; k++) {
      const z = vectors[k], projection = dot(x, z);
      for (let j = 0; j < x.length; j++) x[j] -= projection*z[j];
    }
    const norm = Math.sqrt(dot(x, x));
    for (let j = 0; j < x.length; j++) x[j] /= norm;
  });
}

function rotate(a, b, angle) {
  const c = Math.cos(angle), s = Math.sin(angle);
  for (let j = 0; j < a.length; j++) {
    const old = a[j];
    a[j] = c*old + s*b[j];
    b[j] = c*b[j] - s*old;
  }
}

export function modes(ranks) {
  // Iterate on a subspace, not on the tiny gap between the twins. Keep a
  // fourth direction as a buffer, then diagonalize the small projected map.
  const draw = random(17);
  let x = Array.from({length: 4}, () => Float64Array.from(ranks, () => draw()-.5));
  for (let step = 0; step < 18; step++) {
    x = x.map(v => pastSum(ranks, pastSum(ranks, v), true));
    orthonormalize(x);
  }
  const y = x.map(v => pastSum(ranks, v));
  for (let sweep = 0; sweep < 7; sweep++) {
    for (let i = 0; i < x.length; i++) for (let j = i+1; j < x.length; j++) {
      const a = y[i], b = y[j];
      const angle = .5*Math.atan2(2*dot(a,b), dot(a,a)-dot(b,b));
      rotate(x[i], x[j], angle);
      rotate(a, b, angle);
    }
  }
  return y.map((v, i) => ({gain: Math.sqrt(dot(v,v)), input:x[i]}))
    .sort((a, b) => b.gain-a.gain).slice(0, 3);
}

// Separate 3+1D vacuum plane wave, notes/horizon-orders.md §4. Numerical
// probabilities from wave_diamond(r, amplitude=1, order=64), not collapse data.
const wave = new Map([[1, .09999213234263302], [.75, .09999927207491269], [.5, .0999999849142199]]);

export function pairBudget(r) {
  const p = .1, q = wave.get(r);
  if (q === undefined) throw new RangeError('no wave calculation for that window');
  // Rationalize the root differences: the half-size affinity is within a
  // few ulps of one. Never subtract its rounded value from one.
  const loss = (p-q)**2/2 * ((Math.sqrt(p)+Math.sqrt(q))**-2 +
    (Math.sqrt(1-p)+Math.sqrt(1-q))**-2);
  const logA = Math.log1p(-loss);
  return {missing:Math.round((p-q)*1e9), lower:Math.log(.75)/(2*logA),
    upper:Math.ceil(Math.log(.5)/logA)};
}

// Three rotations of the same unit wave, not a history from collapse.
export function echoTides(x, y, z) {
  return [(y*y-x*x)/2, (z*z-y*y)/2, x*y];
}

// Unit-tide outputs of band_prices(limiting_readings(X*X, 1), X). In the
// small-window limit, reversing the tide exchanges the two threshold sweeps
// and scaling it stretches the threshold axis by the same factor.
const echoBanks = new Map([
  [16, [.151446321781239, .079668575742313]],
  [64, [.203117695851435, .065031930091817]],
  [256, [.085180437475586, .023564043296111]],
  [1024, [.100474012613416, .024153163686103]],
  [2048, [.108244044114276, .025327899176677]],
  [4096, [.167732602397046, .038507282728422]],
]);

export function echoCosts(scale, tides) {
  const bank = echoBanks.get(scale);
  if (!bank) throw new RangeError('no sweep for that band');
  const [strict, flexible] = bank;
  return {gaps:bank.map(rate => tides.map(v => v*rate)),
    ratio:tides.some(v => v !== 0) ? flexible/strict : null};
}

// Count products of the two odd one-direction inverse gains. Include both
// orders off the diagonal. No primality test or character table is used.
export function groups(limit) {
  const m = new Uint16Array(limit+1);
  for (let a = 1; a*a <= limit; a += 2) {
    for (let j = a*a; j <= limit; j += 2*a) m[j] += 2;
    m[a*a]--;
  }
  return m;
}

export function prices(m, limit) {
  let z2 = 0, z3 = 0, weighted = 0;
  for (let n = 1; n <= limit; n += 2) {
    z2 += m[n]**2;
    z3 += m[n]**3;
    weighted += m[n]**3*Math.log2(m[n]);
  }
  return [Math.log2(z2), Math.log2(z3)-weighted/z3];
}

function slope(p) {
  const integral = j => ((-1)**j-1)/(Math.PI*j)**2;
  return 4*(integral((p-1)/2) + integral((p+1)/2))**2;
}

export function scan() {
  const limit = 2**20, m = groups(limit), steps = 256;
  const logX = Float64Array.from({length:steps}, (_,i) => Math.log(20) + Math.log(500)*i/(steps-1));
  const scales = logX.map(t => Math.exp(-t)), raw = new Float64Array(steps), repeat = raw.slice();
  for (let p = 3; p <= limit; p += 2) {
    if (m[p] !== 2) continue;
    const sign = Math.sign(256/(Math.PI*p)**4 - slope(p));
    for (let r = p, coefficient = sign*Math.log(p); r <= limit; r *= p, coefficient *= sign) {
      for (let i = 0; i < steps; i++) {
        const y = r*scales[i], z = y*y*y*y;
        const term = coefficient * 4*z / ((1+z)*(1+z));
        repeat[i] += term;
        if (r === p) raw[i] += term;
      }
    }
  }
  for (let i = 0; i < steps; i++) {
    raw[i] *= Math.sqrt(scales[i]);
    repeat[i] *= Math.sqrt(scales[i]);
  }
  const windowed = repeat.map((y,i) => y*(1-Math.cos(2*Math.PI*i/(steps-1)))/2);
  function power(f) {
    let x = 0, y = 0;
    for (let i = 0; i < steps; i++) {
      x += windowed[i]*Math.cos(f*logX[i]);
      y += windowed[i]*Math.sin(f*logX[i]);
    }
    return x*x + y*y;
  }
  let peak = 1, best = 0;
  for (let j = 20; j <= 400; j++) {
    const score = power(j/20);
    if (score > best) { peak = j/20; best = score; }
  }
  let left = peak-.05, right = peak+.05;
  for (let j = 0; j < 32; j++) {
    const third = (right-left)/3;
    if (power(left+third) < power(right-third)) left += third;
    else right -= third;
  }
  return {logX, raw, repeat, peak:(left+right)/2};
}
