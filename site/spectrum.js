import {patterns, scan, response, shelfWidth, findDips, modeBend, bend} from './spectrum-model.js';

const el = id => document.getElementById(id);
const phase = el('phase'), ctx = phase.getContext('2d');
const map = el('map'), dial = el('frequency'), taperDial = el('taper');
const cache = new Map();
const reduced = matchMedia('(prefers-reduced-motion: reduce)');
let pattern = 'thirds', frequency = 13.5, taper = 3, animation, orbiting = false, step = 0;
const fraction = t => (t-4)/22;
const clamp = x => Math.max(0, Math.min(1,x));
const fmt = t => t.toFixed(6);
const dips = () => cache.get(pattern).dips;
const nearest = () => dips().reduce((a,b) => Math.abs(a.t-frequency) < Math.abs(b.t-frequency) ? a : b);

// The axis is the unwrapped shelf clock, not linear time. Extrude the same
// depth on both members; multiply every extension by the same magnification.
function shape(x, sign, color) {
  const two = pattern === 'fifths';
  const left = x+(two ? 61 : 18), width = 30, pitch = 9.7;
  const pieces = [];
  function box(l,y,w,h,fill) {
    pieces.push(`<g fill="${fill}"><path opacity=".6" d="M${l} ${y}h${w}v${h}h${-w}z"/>
      <path opacity=".38" d="M${l+w} ${y}l12 -4v${h}l-12 4z"/>
      <path d="M${l} ${y}l12 -4h${w}l-12 4z"/></g>`);
  }
  box(left,10,width,16*pitch,'#52739b');
  for (let n = 32; n < 48; n++) {
    for (const [a,e] of patterns[pattern]) {
      const w = (two ? 38 : 65)*32**taper*shelfWidth(n,taper,frequency,sign*e);
      box(e > 0 ? left+width : left-w, 10+(n-32)*pitch, w, pitch*a, color);
    }
  }
  return `<g>${pieces.join('')}<text fill="${color}" x="${x+82}" y="185" text-anchor="middle">M${sign > 0 ? '+' : '−'}</text></g>`;
}

function plotSignal() {
  const current = response(pattern,taper,frequency);
  const other = response(pattern,taper,frequency-.6);
  const gain = 51/Math.max(current.peak,other.peak,1e-15);
  function path({re,im,t}) {
    let d = '';
    for (let i = 0; i <= 400; i++) {
      const arg = 2*t*i/400;
      d += `${i ? 'L' : 'M'}${(1.3*i).toFixed(1)} ${(61-gain*(re*Math.cos(arg)-im*Math.sin(arg))).toFixed(3)}`;
    }
    return d;
  }
  el('reference').setAttribute('d', path(other));
  el('live').setAttribute('d', path(current));
  el('ghost').textContent = `γ = ${other.t.toFixed(2)}`;
  const quiet = current.strength < 1e-7;
  el('peak').textContent = current.peak < 1e-10 ? '< 10⁻¹⁰' :
    current.peak < 1e-6 ? current.peak.toExponential(3) : current.peak.toFixed(8);
  el('badge').classList.toggle('dip', quiet);
  el('badge').textContent = quiet ? 'Missing mode' : 'Oscillating';
  el('wave').setAttribute('aria-label', `Scaled mean difference: ${el('badge').textContent}, peak ${el('peak').textContent}. Dashed reference at ${other.t.toFixed(2)}.`);
}

// Cyclic phase palette. Remove the nonzero response envelope for brightness
// only; the phase and the oscilloscope are those of the complete coefficient.
const palette = [[72,215,255], [93,118,252], [201,96,254], [255,111,124],
  [255,191,73], [80,239,176], [72,215,255]];
function paint(name, canvas, start, span, exposure) {
  const {width,height} = canvas, image = ctx.createImageData(width,height);
  let i = 0;
  for (let j = 0; j < height; j++) {
    const row = scan(name,2.2+1.6*j/(height-1),start,span/(width-1),width);
    for (const point of row) {
      const h = 3*(1+point.phase/Math.PI), k = Math.min(5,Math.floor(h));
      const intensity = 1-Math.exp(-point.strength/exposure);
      for (let c = 0; c < 3; c++) {
        const hue = palette[k][c]*(1-h+k)+palette[k+1][c]*(h-k);
        image.data[i++] = 5+c*4+intensity*.92*hue;
      }
      image.data[i++] = 255;
    }
  }
  return image;
}

function closeup(dip) {
  const canvas = el('closeup');
  if (!dip.image) {
    const exposure = response(pattern,3,dip.t+.1).strength;
    dip.image = paint(pattern,canvas,dip.t-.2,.4,exposure);
  }
  canvas.getContext('2d').putImageData(dip.image,0,0);
  const turns = `${dip.turns} turn${dip.turns === 1 ? '' : 's'}`;
  el('turns').textContent = `${dip.t.toFixed(4)} · ${turns}`;
  canvas.setAttribute('aria-label', `Phase near ${fmt(dip.t)}: ${turns} around the dark center`);
  const x = (frequency-dip.t)/.2, y = (taper-3)/.8;
  const probe = el('probe');
  probe.hidden = x*x+y*y > 1;
  probe.style.left = `${50+50*x}%`;
  probe.style.top = `${50+50*y}%`;
}

function atlas(name) {
  if (cache.has(name)) return cache.get(name);
  const result = {image:paint(name,phase,4,22,2.6), dips:findDips(name)};
  cache.set(name,result);
  return result;
}

function update(announce = true) {
  dial.value = frequency;
  taperDial.value = taper;
  el('frequency-value').textContent = fmt(frequency);
  el('taper-value').textContent = taper.toFixed(2);
  el('pair').innerHTML = shape(0,1,'#5bd9ff')+shape(170,-1,'#ff987e');
  plotSignal();
  closeup(nearest());
  const y = clamp((taper-2.2)/1.6);
  const cursor = el('cursor').style;
  cursor.left = `${100*fraction(frequency)}%`;
  cursor.top = `${100*y}%`;
  cursor.setProperty('--above', `${Math.max(0,y*map.clientHeight-9)}px`);
  cursor.setProperty('--below', `${Math.max(0,(1-y)*map.clientHeight-9)}px`);
  const selected = dips().findIndex(d => taper === 3 && Math.abs(frequency-d.t)<1e-8);
  Array.from(el('dips').children).forEach((b,i) => b.setAttribute('aria-pressed',i===selected));
  el('tune-label').textContent = selected >= 0 ? 'Next dip' : 'Tune to dip';
  if (!announce) return;
  const source = pattern === 'thirds' ? 'Riemann zeta function' : 'quadratic L-function for 5';
  if (selected >= 0) {
    el('status').textContent = `Dip ${selected+1} at ${fmt(frequency)} matches a zero of the ${source}. Move the taper to bring the wave back.`;
  } else if (taper !== 3) {
    el('status').textContent = `Taper ${taper.toFixed(2)} moves the scan off the critical line. The prediction: no exact cancellation, even at a dip frequency.`;
  } else {
    el('status').textContent = `${dips().length} dips found from overlap alone. The nearest is at ${fmt(nearest().t)}. Tune to it or pick a frequency above.`;
  }
}

function choose(name) {
  pattern = name;
  for (const id of Object.keys(patterns)) el(id).setAttribute('aria-pressed',id===pattern);
  const {image,dips:found} = atlas(pattern);
  ctx.putImageData(image,0,0);
  map.querySelectorAll('.mark').forEach(mark => mark.remove());
  el('dips').replaceChildren();
  for (const d of found) {
    const dot = document.createElement('span');
    dot.className = 'mark';
    dot.style.left = `${100*fraction(d.t)}%`;
    map.append(dot);
    const b = document.createElement('button');
    b.type = 'button';
    b.textContent = d.t.toFixed(4);
    b.setAttribute('aria-label',`Tune to ${fmt(d.t)} at taper 3`);
    b.addEventListener('click', () => set(d.t,3));
    el('dips').append(b);
  }
  phase.setAttribute('aria-label', `Response map: ${found.length} numerical dips at taper 3. Choose one below, or use the frequency and taper sliders.`);
  set(frequency,taper);
}

function stop() {
  cancelAnimationFrame(animation);
  step = 0;
  orbiting = false;
  el('orbit').textContent = reduced.matches ? 'Step orbit' : 'Orbit dip';
}

function orbit() {
  const center = nearest().t;
  if (orbiting) return set(center,3);
  cancelAnimationFrame(animation);
  function move(angle) {
    frequency = center+.12*Math.sin(angle);
    taper = 3-.48*Math.cos(angle);
    update(false);
  }
  if (reduced.matches) {
    if (step === 8) return set(center,3);
    move(step++ * Math.PI/4);
    el('status').textContent = `Around ${fmt(center)} · step ${step} of 8. Follow the white dot around the close-up.`;
    return;
  }
  orbiting = true;
  el('orbit').textContent = 'Stop orbit';
  el('status').textContent = `Circling ${fmt(center)}. Watch the wave shift as the white dot crosses each color.`;
  const start = performance.now();
  function frame(now) {
    const progress = clamp((now-start)/4200);
    if (progress >= 1) return set(center,3);
    move(progress*2*Math.PI);
    animation = requestAnimationFrame(frame);
  }
  animation = requestAnimationFrame(frame);
}

function set(t,b) {
  stop();
  frequency = t;
  taper = b;
  update();
}

function tune() {
  stop();
  const start = performance.now(), a = frequency, b = taper;
  const i = dips().indexOf(nearest());
  const atDip = b === 3 && Math.abs(a-dips()[i].t) < 1e-8;
  const target = dips()[atDip ? (i+1)%dips().length : i].t;
  if (reduced.matches) return set(target,3);
  function frame(now) {
    const progress = clamp((now-start)/1400);
    if (progress >= 1) return set(target,3);
    const f = progress*(2-progress);
    frequency = a+f*(target-a);
    taper = b+f*(3-b);
    update(false);
    animation = requestAnimationFrame(frame);
  }
  animation = requestAnimationFrame(frame);
}

function point(event) {
  const bounds = map.getBoundingClientRect();
  const x = clamp((event.clientX-bounds.left)/bounds.width);
  const y = clamp((event.clientY-bounds.top)/bounds.height);
  const hit = dips().find(d => Math.hypot((fraction(d.t)-x)*bounds.width,(.5-y)*bounds.height)<8);
  if (hit) set(hit.t,3);
  else set(4+x*22,Math.round(220+160*y)/100);
}

function compare() {
  const modes = cache.get('fifths').dips;
  const n = el('count').valueAsNumber, subset = modes.slice(0,n);
  const total = subset.reduce((sum,d) => sum+modeBend(d),0);
  el('meter').replaceChildren(...subset.map(d => {
    const segment = document.createElement('span');
    segment.style.width = `${100*modeBend(d)/bend}%`;
    return segment;
  }));
  el('fraction').textContent = `${(100*total/bend).toFixed(2)}%`;
  el('estimate').textContent = total.toFixed(9);
  el('target').textContent = bend.toFixed(9);
  el('number').textContent = `${n} / ${modes.length}`;
  const last = subset[n-1];
  el('term').textContent = `Dip ${n} at ${fmt(last.t)} adds ${(100*modeBend(last)/bend).toFixed(2)}% of the independently calculated bend.`;
}

el('wave').innerHTML = `<defs><pattern id="mesh" width="26" height="20" y="1" patternUnits="userSpaceOnUse"><path d="M26 0H0V20" stroke="#30415a"/></pattern></defs>
  <rect width="520" height="122" fill="url(#mesh)"/><path d="M0 61H520" stroke="#48617b"/>
  <path id="reference"/><path id="live"/>`;
for (let t = 4; t <= 26; t += 2) {
  const tick = document.createElement('span');
  tick.textContent = t;
  tick.style.left = `${100*fraction(t)}%`;
  map.querySelector('.ticks').append(tick);
}
for (const name of Object.keys(patterns)) el(name).addEventListener('click', () => choose(name));
dial.addEventListener('input', () => set(dial.valueAsNumber,taper));
dial.addEventListener('keydown', event => {
  const direction = {ArrowLeft:-1,ArrowRight:1,ArrowDown:-1,ArrowUp:1}[event.key];
  if (!direction || event.altKey || event.ctrlKey || event.metaKey) return;
  event.preventDefault();
  set(Math.max(4,Math.min(26,frequency+direction*(event.shiftKey ? .001 : .05))),taper);
});
el('orbit').addEventListener('click',orbit);
taperDial.addEventListener('input', () => set(frequency,taperDial.valueAsNumber));
el('tune').addEventListener('click',tune);
el('detune').addEventListener('click', () => set(nearest().t-.6,3));
map.addEventListener('pointerdown', event => {
  map.setPointerCapture(event.pointerId);
  point(event);
});
map.addEventListener('pointermove', event => {
  if (map.hasPointerCapture(event.pointerId)) point(event);
});
el('count').addEventListener('input',compare);
el('show-fifths').addEventListener('click', () => {
  choose('fifths');
  set(dips()[el('count').valueAsNumber-1].t,3);
  el('tune').focus({preventScroll:true});
  el('instrument').scrollIntoView();
});
choose('thirds');
el('fallback').hidden = true;
el('instrument').hidden = false;
new ResizeObserver(() => update(false)).observe(map);
// Defer the second, independent scan until the first view can paint.
requestAnimationFrame(() => requestAnimationFrame(() => {
  const n = atlas('fifths').dips.length;
  el('count').max = n;
  el('count').value = n;
  compare();
  el('comparison').hidden = false;
}));
