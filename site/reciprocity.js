import {changedIntervals, comparison, discriminants, earlyEnd} from './reciprocity-model.js';

const byId = id => document.getElementById(id);
const drawings = document.querySelectorAll('.drawing');
const chart = byId('product'), count = byId('count'), shift = byId('shift');
let model = comparison(5), detail = false;

// Oblique projection of the actual boxes in §2, fitting the full 2N width.
// Paint from left to right, then bottom to top, so the roof goes on last.
function solid(lanes, id) {
  const span = 2*lanes.length;
  const point = (x, t, depth = 0) => `${72 + 250*x/span + 73*depth},${253 + 30*x/span - 216*t - 30*depth}`;
  let svg = `<defs>
    <linearGradient id="face${id}" x2=".2" y2="1">
      <stop stop-color="var(--tone)"/><stop offset="1" stop-color="var(--shade)"/>
    </linearGradient>
    <linearGradient id="side${id}" x2="1" y2=".25">
      <stop stop-color="var(--shade)"/><stop offset="1" stop-color="#14213c"/>
    </linearGradient>
  </defs>
  <path class="axis" d="M46 253V22m-4 6 4-6 4 6"/>
  <text class="time-name" x="26" y="22">t</text>`;
  for (const t of [0, 0.5, 1]) {
    const y = 253 - 216*t;
    svg += `<text class="time-mark" x="34" y="${y+5}" text-anchor="end">${t === 0.5 ? '½' : t}</text>
      <path class="axis" d="M42 ${y}h30l250 30" stroke-dasharray="4 4"/>`;
  }
  for (let i = 0; i <= 8; i++) {
    svg += `<path d="M${point(span*i/8, 0)}l73 -30M${point(0, 0, i/8)}l250 30" stroke="#263c56"/>`;
  }
  function box(left, right, low, high) {
    const a = point(left, high), b = point(right, high), c = point(right, low);
    const back = point(right, high, 1);
    svg += `<g stroke="currentColor" stroke-width=".8" stroke-linejoin="round">
      <polygon points="${b} ${back} ${point(right, low, 1)} ${c}" fill="url(#side${id})"/>
      <polygon points="${a} ${b} ${back} ${point(left, high, 1)}" fill="currentColor"/>
      <polygon points="${a} ${b} ${c} ${point(left, low)}" fill="url(#face${id})"/>
    </g>`;
  }
  lanes.forEach(({intervals, tabEnd}, i) => {
    const x = 2*i;
    box(x, x + 0.5, 0, 0.5);
    for (const [lo, hi] of intervals.slice(-8)) box(x + 0.5, x + 1, lo, hi);
    box(x + 0.5, x + 1, 0.25, tabEnd);
  });
  box(0, span, 0.5, 1);
  return svg;
}

// Left and right columns show pulse membership before and after translation.
// The centre stripe marks their symmetric difference, not a finite BDG action.
function pulseDetail(lanes, delay, width) {
  const pitch = (width-56)/lanes.length;
  const y = t => 236 - 216*t/earlyEnd;
  let svg = '', changedTime = 0;
  for (let i = 0; i <= 5; i++) {
    const t = i/40;
    svg += `<text class="tick" x="42" y="${y(t)+4}" text-anchor="end">${t}</text>
      <path d="M48 ${y(t)}H${width-8}" stroke="#354660" stroke-dasharray="3 4"/>`;
  }
  function bars(intervals, x, w, fill) {
    const d = intervals.map(([lo, hi]) => `M${x} ${y(lo)}h${w}V${y(Math.min(earlyEnd, hi))}h${-w}Z`).join('');
    if (d) svg += `<path d="${d}" fill="${fill}"/>`;
  }
  lanes.forEach(({a, intervals}, i) => {
    const x = 48 + pitch*(i+0.5), w = Math.min(pitch*0.42, 110);
    const shifted = intervals.filter(([lo]) => lo + delay < earlyEnd).map(([lo, hi]) => [lo+delay, hi+delay]);
    const changed = changedIntervals(intervals, delay);
    for (const [lo, hi] of changed) changedTime += hi-lo;
    svg += `<rect x="${x-w}" y="20" width="${2*w}" height="216" fill="#b6d4ff" opacity=".08"/>
      <text class="tick" x="${x}" y="253" text-anchor="middle">${pitch < 46 ? a : `${a}/${model.q}`}</text>`;
    bars(intervals, x-w, w*.75, 'currentColor');
    bars(shifted, x+w*.25, w*.75, 'currentColor');
    bars(changed, x-w*.2, w*.4, '#ffe282');
  });
  const percent = (100*changedTime/(earlyEnd*lanes.length)).toFixed(1);
  svg += `<text class="changed" x="${width/2}" y="279" text-anchor="middle">Changed: ${percent}%</text>`;
  return {svg, percent};
}

function renderRegions() {
  const delay = shift.valueAsNumber/10000;
  byId('shift-value').textContent = delay.toFixed(4);
  shift.setAttribute('aria-valuetext', delay.toFixed(4));
  drawings.forEach((svg, i) => {
    const {lanes, coefficient} = model.regions[i];
    const widths = lanes.map(lane => `${lane.a}/${model.q}`).join(', ');
    if (detail) {
      const width = Math.max(140, svg.clientWidth);
      const result = pulseDetail(lanes, delay, width);
      svg.setAttribute('viewBox', `0 0 ${width} 288`);
      svg.setAttribute('aria-label', `Original pulses on left, shifted by ${delay.toFixed(4)} on right. ${result.percent}% of displayed pulse time window changed.`);
      svg.innerHTML = result.svg;
    } else {
      svg.setAttribute('viewBox', '0 0 440 288');
      svg.setAttribute('aria-label', `Vertical supports joined by a roof, with pulse widths ${widths}. Time runs upward.`);
      svg.innerHTML = solid(lanes, i);
    }
    svg.parentElement.querySelector('.widths').textContent = (lanes.length > 1 ? 'Pulse widths ' : 'Pulse width ') + widths;
    svg.parentElement.querySelector('strong').textContent = coefficient.toFixed(8);
  });
}

function setView(showDetail) {
  detail = showDetail;
  byId('solid').setAttribute('aria-pressed', !detail);
  byId('detail').setAttribute('aria-pressed', detail);
  byId('shift-row').hidden = !detail;
  byId('view-note').textContent = detail
    ? 'Original pulses on the left, delayed copy on the right. Gold shows where they differ from time 0 to ⅛. Percentages average over lanes using 100 periods. The shift does not change the predicted limits.'
    : 'Time runs upward. Only a few shelves are drawn. Choose Pulse detail to see what a small time shift changes.';
  renderRegions();
}

// Logarithmic count axis keeps the first few, most influential primes legible.
const left = 62, right = 24;
function renderProduct() {
  const {steps, gap, q} = model;
  const n = count.valueAsNumber, step = steps[n-1];
  const values = steps.map(s => s.value);
  const low = Math.min(gap, ...values), high = Math.max(gap, ...values);
  const plotWidth = chart.clientWidth-left-right;
  const x = i => left + plotWidth*Math.log2(i)/Math.log2(steps.length);
  const y = v => 182 - 160*(v-low)/(high-low);
  let svg = '';
  for (let i = 0; i <= 4; i++) {
    const v = low + (high-low)*i/4;
    svg += `<text x="${left-8}" y="${y(v)+4}" text-anchor="end">${v.toFixed(4)}</text>
      <path d="M${left} ${y(v)}H${x(steps.length)}" stroke="var(--line)"/>`;
  }
  for (let i = 1; i <= steps.length; i *= 2) {
    svg += `<text x="${x(i)}" y="216" text-anchor="middle">${i}</text>
      <path d="M${x(i)} 12V198" stroke="var(--line)"/>`;
  }
  const points = values.map((v, i) => `${x(i+1)},${y(v)}`);
  chart.innerHTML = `${svg}
    <path d="M${left} ${y(gap)}H${x(steps.length)}" stroke="currentColor" stroke-dasharray="6 5" stroke-width="2"/>
    <g fill="none" stroke="var(--teal)" stroke-width="2.5" stroke-linejoin="round">
      <polyline points="${points.slice(n-1).join(' ')}" opacity=".32"/>
      <polyline points="${points.slice(0,n).join(' ')}"/>
      <path d="M${x(n)} 12V198" stroke-width="1"/>
      <circle cx="${x(n)}" cy="${y(step.value)}" r="5" fill="var(--paper)"/>
    </g>`;
  byId('estimate').textContent = step.value.toFixed(8);
  byId('target').textContent = gap.toFixed(8);
  byId('field-link').textContent = `ℚ(√${q}) · Change field ↑`;
  byId('count-label').textContent = `${n} / ${steps.length}`;
  byId('previous').disabled = n === 1;
  byId('next').disabled = n === steps.length;
  const {prime, sign, a} = step;
  const effect = ['is inert and lowers the estimate', 'ramifies, leaving the estimate unchanged', 'splits and raises the estimate'][sign+1];
  const match = sign === 0 ? `${prime} divides ${q}, so there is no matching pulse.`
    : `Distance to a multiple of ${q}: ${a} → <b>M${sign < 0 ? '−' : '+'}, width ${a}/${q}</b>`;
  byId('prime-summary').innerHTML = `<span>Prime <b>${prime}</b> ${effect} (×${step.factor.toFixed(6)}).</span><span>${match}</span>`;
  count.setAttribute('aria-valuetext', `${n} primes, estimate ${step.value.toFixed(8)}`);
}

function selectField(q) {
  model = comparison(q);
  byId('volume').textContent = model.volume;
  byId('area').textContent = model.area;
  byId('gap').textContent = '+' + model.gap.toFixed(8);
  renderRegions();
  renderProduct();
}

byId('fields').innerHTML = discriminants.map(q =>
  `<label><input type="radio" name="field" value="${q}" ${q === model.q ? 'checked' : ''}><span>${q}</span></label>`
).join('');
byId('fields').addEventListener('change', e => selectField(Number(e.target.value)));
byId('solid').addEventListener('click', () => setView(false));
byId('detail').addEventListener('click', () => setView(true));
shift.addEventListener('input', renderRegions);
count.addEventListener('input', renderProduct);
byId('previous').addEventListener('click', () => { count.stepDown(); renderProduct(); });
byId('next').addEventListener('click', () => { count.stepUp(); renderProduct(); });
chart.addEventListener('click', e => {
  const fraction = (e.clientX - chart.getBoundingClientRect().left - left)/(chart.clientWidth-left-right);
  count.value = Math.round(model.steps.length ** fraction);
  renderProduct();
});
byId('toolbar').hidden = false;
byId('prime-lab').hidden = false;
byId('static-primes').hidden = true;
setView(false);
renderProduct();
new ResizeObserver(([entry]) => {
  if (!entry.contentRect.width) return;
  if (detail) renderRegions();
  renderProduct();
}).observe(byId('explorer'));
