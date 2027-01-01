import {sprinkle, modes, groups, prices, scan, pairBudget, echoTides, echoCosts} from './twins-model.js';

const byId = id => document.getElementById(id);
const pct = x => `${(100*x).toFixed(2)}%`;
const cases = ['Flat', 'Expanding'];
let seed = 20270101;

function draw(canvas, points, vector) {
  const ctx = canvas.getContext('2d');
  const size = canvas.width, center = size/2, radius = 7*(256/points.length)**.36;
  ctx.beginPath();
  ctx.moveTo(center, 4); ctx.lineTo(size-4, center); ctx.lineTo(center, size-4);
  ctx.lineTo(4, center); ctx.closePath();
  ctx.fillStyle = '#0c2036'; ctx.fill();
  ctx.strokeStyle = '#60819f'; ctx.lineWidth = 2; ctx.stroke();
  const max = vector.reduce((m,v) => Math.max(m, Math.abs(v)), 0);
  points.forEach(({u,v}, i) => {
    ctx.fillStyle = vector[i] < 0 ? '#ff9975' : '#72ddff';
    ctx.globalAlpha = .22+.78*Math.sqrt(Math.abs(vector[i])/max);
    ctx.beginPath();
    ctx.arc(center+(u-v)*(center-9), center+(1-u-v)*(center-9), radius, 0, 2*Math.PI);
    ctx.fill();
  });
}

function simulate() {
  const count = Number(byId('count').value);
  let correct = 0;
  const cards = cases.map((name,i) => {
    const {points, ranks} = sprinkle(count, i/2, seed+i);
    const [first, a, b] = modes(ranks);
    const gap = 1-b.gain/a.gain;
    const guess = cases[Number(gap > .06)];
    if (guess === name) correct++;
    const card = document.createElement('div');
    card.className = 'case';
    card.innerHTML = `<div class="topline"><h3>${name}</h3><span>Gap <strong>${pct(gap)}</strong></span></div>
      <div class="patterns"></div><div class="verdict">Rule guesses <b>${guess.toLowerCase()}</b> · ${name === guess ? 'Correct' : 'Miss'}</div>`;
    [a,b].forEach(({input, gain}, j) => {
      const part = document.createElement('div');
      const label = j ? 'B' : 'A', value = gain/first.gain;
      part.innerHTML = `<canvas width="400" height="400" role="img" aria-label="${name} diamond, input pattern ${label}"></canvas>
        <div class="scale"><span>Twin ${label}</span><b>${pct(value)}</b></div>
        <div class="track"><div style="width:${Math.min(100, 200*value)}%"></div></div>`;
      draw(part.querySelector('canvas'), points, input);
      card.querySelector('.patterns').append(part);
    });
    return card;
  });
  byId('cases').replaceChildren(...cards);
  byId('report').textContent = `${count.toLocaleString('en-US')} dots each · ${correct} of 2 correct. ` +
    (correct === 2 ? 'The rule separated these examples.' : 'Noise can fool the rule. Try more dots or a new draw.');
}

byId('count').addEventListener('change', simulate);
byId('redraw').addEventListener('click', () => { seed += 2; simulate(); });
simulate();
byId('experiment').hidden = false;

const multiplicities = groups(15);
function select(n) {
  const pairs = [];
  for (let i = 1; i <= n; i += 2) if (n % i === 0) pairs.push(`${i} × ${n/i}`);
  for (const el of byId('choices').children) el.setAttribute('aria-pressed', String(Number(el.value) === n));
  byId('products').replaceChildren(...pairs.map(pair => {
    const span = document.createElement('span');
    span.textContent = pair;
    return span;
  }));
  byId('explain').textContent = `Inverse strength ${n} · ${pairs.length} ways. ` +
    (pairs.length === 2 ? 'A pair of twins.' : 'More than two patterns tie.');
  const [exact, average] = prices(multiplicities, n);
  byId('exact').textContent = exact.toFixed(3);
  byId('lossy').textContent = average.toFixed(3);
}
for (let n = 3; n <= 15; n += 2) {
  const button = document.createElement('button');
  button.type = 'button';
  button.textContent = button.value = String(n);
  button.addEventListener('click', () => select(n));
  byId('choices').append(button);
}
select(15);
byId('group-demo').hidden = false;

function scaleName(count) {
  const index = Math.min(2, Math.floor(Math.log10(count)/3)-3);
  const unit = ['billion', 'trillion', 'quadrillion'][index];
  return `${(count/10**(9+3*index)).toPrecision(3)} ${unit}`;
}

function showWave(r) {
  const {missing, lower, upper} = pairBudget(r);
  byId('missing').textContent = missing.toLocaleString('en-US');
  byId('budget').textContent = `${scaleName(lower)} – ${scaleName(upper)}`;
  byId('band').setAttribute('x', 180-168*r);
  byId('band').setAttribute('width', 336*r);
  for (const el of byId('windows').children) el.setAttribute('aria-pressed', String(Number(el.value) === r));
}
const trace = ['M12 110H180'];
for (let i = 1; i <= 168; i++) trace.push(`L${180+i} ${110-90*Math.exp(1-168/i)}`);
byId('profile').setAttribute('d', trace.join(' '));
for (const el of byId('windows').children) el.addEventListener('click', () => showWave(Number(el.value)));
showWave(1);
byId('windows').hidden = false;

// Map the upper hemisphere orthographically. The opposite ray gives the
// same tide; the ring represents the axis of two caps, not a single ray.
function drawSkies() {
  const ctx = Array.from(document.querySelectorAll('.globe canvas'), c => c.getContext('2d'));
  const size = ctx[0].canvas.width;
  const maps = ctx.map(c => c.createImageData(size, size));
  const warm = [255,153,117], cool = [117,245,209], dark = [10,20,38];
  for (let i = 0; i < size*size; i++) {
    const x = 2*((i%size)+.5)/size-1, y = 1-2*(Math.floor(i/size)+.5)/size;
    if (x*x+y*y > 1) continue;
    echoTides(x, y, Math.sqrt(1-x*x-y*y)).forEach((tide, k) => {
      const rgb = tide < 0 ? warm : cool, weight = 2*Math.abs(tide);
      const {data} = maps[k];
      for (let j = 0; j < 3; j++) data[4*i+j] = dark[j]+weight*(rgb[j]-dark[j]);
      data[4*i+3] = 255;
    });
  }
  ctx.forEach((c, i) => c.putImageData(maps[i], 0, 0));
}

const turn = byId('turn'), tilt = byId('tilt'), bank = byId('echo-bank');
const presets = {x:[0, 0], y:[90, 0], diagonal:[45, Math.asin(1/Math.sqrt(3))*180/Math.PI]};
const echoButtons = byId('echo-axis').children;
let aim = 'diagonal';
function signed(value) {
  if (value === 0) return '0';
  const magnitude = Math.abs(value);
  const number = magnitude < .0001 ? magnitude.toExponential(1) : magnitude.toFixed(4);
  return (value > 0 ? '+' : '−') + number;
}
function showEchoes() {
  const sky = aim === 'sky';
  for (const el of echoButtons) el.setAttribute('aria-pressed', String(el.value === aim));
  for (const slider of [turn, tilt]) {
    slider.disabled = sky;
    const label = sky ? '—' : `${slider.valueAsNumber.toFixed(1)}°`;
    byId(slider.id+'-angle').textContent = label;
    slider.setAttribute('aria-valuetext', label);
  }
  const az = turn.valueAsNumber*Math.PI/180, up = tilt.valueAsNumber*Math.PI/180;
  const x = Math.cos(az)*Math.cos(up), y = Math.sin(az)*Math.cos(up);
  for (const ring of document.querySelectorAll('.globe span')) {
    ring.hidden = sky;
    ring.style.left = `${50*(1+x)}%`;
    ring.style.top = `${50*(1-y)}%`;
  }
  const tides = echoTides(x, y, Math.sin(up)).map(t => sky || Math.abs(t) < 1e-14 ? 0 : t);
  byId('echo-reading').textContent = sky ? 'Sky average: all three leading signals cancel.' :
    'Signed tide: '+tides.map((t,i) => 'ABC'[i]+' '+signed(t)).join(' · ');
  const {gaps, ratio} = echoCosts(Number(bank.value), tides);
  document.querySelectorAll('.echo-cost td').forEach((cell, i) => {
    cell.textContent = signed(gaps[Math.floor(i/3)][i%3]);
  });
  const result = byId('echo-ratio');
  result.textContent = ratio === null ? 'No ratio: both cost gaps are zero.' : 'Flexible ÷ strict · nonzero gaps';
  if (ratio !== null) {
    const value = document.createElement('strong');
    value.textContent = pct(ratio);
    result.prepend(value);
  }
}
function setAim(value) {
  aim = value;
  if (presets[aim]) [turn.value, tilt.value] = presets[aim];
  showEchoes();
}
for (const el of echoButtons) el.addEventListener('click', () => setAim(el.value));
for (const slider of [turn, tilt]) slider.addEventListener('input', () => setAim('custom'));
bank.addEventListener('change', showEchoes);
drawSkies();
setAim(aim);
byId('echo-demo').hidden = false;

// Defer the much larger continuum scan until after the finite experiment.
function plotScan() {
  const {raw, repeat, peak} = scan();
  const button = byId('toggle');
  function plot(withRepeats) {
    const data = withRepeats ? repeat : raw.map(v => -v);
    const zero = withRepeats ? 75 : 144, scale = withRepeats ? 340 : 180;
    const label = withRepeats ? 'Slow minus fast, with repeats' : 'Fast group’s weighted lead';
    byId('plot-title').textContent = label;
    byId('guide').setAttribute('d', `M0 ${zero}H730`);
    const path = Array.from(data, (v,i) => `${i ? 'L':'M'}${730*i/(data.length-1)} ${zero-scale*v}`);
    byId('curve').setAttribute('d', path.join(' '));
    byId('scan').querySelector('svg').setAttribute('aria-label', label+' at 256 scales');
    byId('reading').textContent = withRepeats
      ? `Strongest angular frequency: ${peak.toFixed(5)} · horizontal line = zero`
      : `Fast leads at ${data.filter(y => y > 0).length} of ${data.length} scales · range ${Math.min(...data).toFixed(3)} to ${Math.max(...data).toFixed(3)}`;
    button.setAttribute('aria-pressed', String(withRepeats));
  }
  button.addEventListener('click', () => plot(button.getAttribute('aria-pressed') !== 'true'));
  plot(false);
  byId('scan').hidden = false;
}
setTimeout(plotScan, 0);
