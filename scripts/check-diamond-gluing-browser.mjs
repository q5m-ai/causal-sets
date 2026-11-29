// Serve site/ locally, then: node scripts/check-diamond-gluing-browser.mjs SITE_URL
import assert from 'node:assert/strict';
const {chromium} = await import(process.env.PLAYWRIGHT_MODULE || 'playwright');
const base = process.argv[2];
if (!base) throw new Error('Supply the URL of the served site/ directory');
const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH});
try {
  for (const [width, javaScriptEnabled] of [[1280, true], [320, true], [360, false]]) {
    const page = await browser.newPage({viewport: {width, height: 850}, javaScriptEnabled,
      colorScheme: width < 400 ? 'dark' : 'light', reducedMotion: 'reduce'});
    // The gluing panel must not depend on fonts, WebGL, or any CDN script.
    await page.route('**/*', route => new URL(route.request().url()).origin === new URL(base).origin
      ? route.continue() : route.abort());
    await page.goto(new URL('index.html#split-diamond', base).href);
    for (const state of ['a', 'b', 'a']) {
      const radio = page.locator(`#glue-${state}`);
      if (!(await radio.isChecked())) await page.keyboard.press(state === 'b' ? 'ArrowRight' : 'ArrowLeft');
      assert.ok(await radio.isChecked());
      await radio.focus();
      assert.ok(await page.locator(`#glue-${state}-copy`).isVisible());
      assert.ok(await page.locator(`.gluing-view svg .from-${state}`).isVisible());
      assert.equal(await page.locator('.gluing-view p:visible').count(), 1);
      assert.equal(await page.locator('.gluing-view path[class]:visible').count(), 1);
    }
    assert.equal(await page.locator('#gluing-plot').isVisible(), javaScriptEnabled);
    assert.equal(await page.locator('#gluing-values').getAttribute('open') !== null, !javaScriptEnabled);
    if (javaScriptEnabled) {
      const points = await page.locator('#gluing-chart circle').evaluateAll(cs => cs.map(c => [c.cx.baseVal.value, c.cy.baseVal.value]));
      assert.equal(points.length, 6);
      const last = points.at(-1);
      assert.ok(points.every(([x, y], i) => i === 0 || (x > points[i-1][0] && y > points[i-1][1])));
      assert.ok(Math.abs(last[1] - 154) < 0.01, 'last point approaches the -1 line');
      await page.locator('#gluing-values summary').click();
    }
    assert.equal(await page.locator('#gluing-values tbody tr:visible').count(), 6);
    assert.ok(await page.locator('#split-diamond').evaluate(el => el.scrollWidth <= el.clientWidth + 1));
    await page.close();
    console.log(`PASS: keyboard link switch, density data and layout (${width}px, JS=${javaScriptEnabled})`);
  }
} finally { await browser.close(); }
