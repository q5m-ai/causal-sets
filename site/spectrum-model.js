// The forward model knows the shelf pattern, not the locations of the zeros.
// Equations S1 and S5 in notes/boundary-spectrum.md. Complex pairs are [re, im].
export const patterns = {thirds: [[1/3, 1]], fifths: [[2/5, 1], [1/5, -1]]};
const periods = 160;
const beta = 0.9066587296704363; // 2 (π/12)^(2/3) / Γ(5/3)
const mul = ([a,b], [c,d]) => [a*c-b*d, b*c+a*d];
const scale = ([a,b], x) => [a*x, b*x];
const polar = (x, angle) => [x*Math.cos(angle), x*Math.sin(angle)];

function shelfTaps(sides) {
  const taps = [];
  let second = 0, fourth = 0;
  for (const [a,sign] of sides) {
    const z = a*(1-a);
    second += sign*z;
    fourth += sign*z*z;
    for (let k = 0; k < periods; k++) {
      taps.push([Math.log(k+a),sign], [Math.log(k+1-a),sign]);
    }
  }
  // Shared endpoints cancel for the opposed pair.
  if (sides.length === 1) {
    for (let k = 1; k <= periods; k++) taps.push([Math.log(k), k === periods ? -1 : -2]);
  }
  return {taps, second, fourth};
}
const tables = {thirds: shelfTaps(patterns.thirds), fifths: shelfTaps(patterns.fifths)};

// Integrate u^λ F_3(u) in log u instead of using a complex gamma library.
const slice = [];
for (let i = -9*32; i < 2*32; i++) {
  const u = Math.exp(i/32), v = Math.PI*u**3/12;
  slice.push([-i/32, Math.PI*u**4*(1-.75*v)*Math.exp(-v)/32]);
}

// Sum taps * exp((σ-1 + iγ) log x). For a row of the phase map, advance
// each tap by a fixed rotation rather than taking a trig call at every pixel.
function transform(taps, real, start, step, count) {
  const re = new Float64Array(count), im = new Float64Array(count);
  for (const [x, w] of taps) {
    let [a,b] = polar(w*Math.exp(real*x), start*x);
    const c = Math.cos(step*x), d = Math.sin(step*x);
    for (let j = 0; j < count; j++) {
      re[j] += a; im[j] += b;
      const next = a*c-b*d;
      b = a*d+b*c; a = next;
    }
  }
  return [re,im];
}

export function scan(pattern, taper, start, step, count) {
  const real = (1-taper)/4; // r = s-1
  const {taps, second, fourth} = tables[pattern];
  const [x,y] = transform(taps, real, start, step, count);
  const [u,v] = transform(slice, real, start, step, count);
  return Array.from({length:count}, (_, i) => {
    const t = start+i*step, r = [real,t];
    const [p,q] = scale(mul([real-1,t], [real-2,t]), -fourth/(12*periods**2));
    const tail = mul(mul(r, [second+p,q]), polar(periods**(real-1), t*Math.log(periods)));
    const sum = [x[i]+tail[0], y[i]+tail[1]];
    const [a,b] = mul(r, [1-real,-t]);
    const loss = scale(mul(sum, [a,-b]), 2/(a*a+b*b));
    const clock = polar(beta*3**real/8, t*Math.log(3));
    const [re,im] = mul(mul(loss,clock), [u[i],v[i]]);
    return {t, re, im, peak:Math.hypot(re,im), phase:Math.atan2(im,re), strength:Math.hypot(...sum)};
  });
}

export function response(pattern, taper, t) {
  return scan(pattern, taper, t, 0, 1)[0];
}

// A small positive circle in the s-plane. Its phase winding estimates the
// order of a candidate. Neither simple zeros nor a complete scan are assumed.
function winding(pattern, t) {
  let change = 0, previous;
  for (let i = 0; i <= 32; i++) {
    const angle = Math.PI*i/16;
    const {phase} = response(pattern, 3-.16*Math.cos(angle), t+.04*Math.sin(angle));
    if (i) change += Math.atan2(Math.sin(phase-previous), Math.cos(phase-previous));
    previous = phase;
  }
  return Math.round(change/(2*Math.PI));
}

export function findDips(pattern) {
  const grid = scan(pattern, 3, 4, .05, 441), dips = [];
  const size = t => response(pattern,3,t).strength;
  for (let i = 1; i < grid.length-1; i++) {
    if (grid[i].strength >= Math.min(grid[i-1].strength, grid[i+1].strength)) continue;
    let lo = grid[i-1].t, hi = grid[i+1].t;
    for (let n = 0; n < 62; n++) {
      const a = (2*lo+hi)/3, b = (lo+2*hi)/3;
      if (size(a) < size(b)) hi = b;
      else lo = a;
    }
    const t = (lo+hi)/2;
    if (size(t) < 1e-7) dips.push({t, turns:winding(pattern,t)});
  }
  return dips;
}

export function shelfWidth(n, taper, t, sign) {
  return n**(-taper)*(1+.5*sign*Math.cos(4*t*Math.log(n)));
}

// Independent reference readings of the earlier real-space geometry, at
// x = 1/2, 1, 3/2. Reproduce with boundary_spectrum.completed_gap (S8).
export const oldGap = [0.9814216637277211, 1.0204156795537458, 1.0607753991302344];
export const bend = 2*Math.log(oldGap[1])-Math.log(oldGap[0])-Math.log(oldGap[2]);
export function modeBend({t, turns}) {
  return -turns*Math.log1p(-.25/(1+t*t)**2);
}
