// Serve site/ over HTTP. Then: node scripts/check-spectrum-browser.mjs SITE_URL
import assert from 'node:assert/strict';
const {chromium} = await import(process.env.PLAYWRIGHT_MODULE || 'playwright');
const base = new URL(process.argv[2]);
const browser = await chromium.launch({executablePath:process.env.CHROMIUM_PATH});
try {
  for (const [width, javaScriptEnabled] of [[1280,true], [320,true], [360,false]]) {
    const page = await browser.newPage({viewport:{width,height:860}, javaScriptEnabled,
      reducedMotion:width > 600 ? 'no-preference' : 'reduce', hasTouch:width < 600,
      colorScheme:width > 600 ? 'light' : 'dark'});
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    await page.route('**/*', route => new URL(route.request().url()).origin === base.origin
      ? route.continue() : route.abort());
    const at = selector => page.locator(selector);
    const text = selector => at(selector).textContent();
    const fits = async () => assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    await page.goto(base.href);
    await at('main a[href="spectrum.html"], #research a[href="spectrum.html"]').first().click();
    await fits();
    if (javaScriptEnabled) {
      await at('#comparison').waitFor({state:'visible'});
      assert.equal(await at('#fallback').isVisible(),false);
      assert.equal(await at('#dips button').count(),3);
      assert.equal(await text('#peak'),'0.00037119');
      const first = await at('#pair').innerHTML();
      const waitForDip = () => page.waitForFunction(() => document.getElementById('badge').classList.contains('dip'));
      await at('#tune').press('Enter');
      await waitForDip();
      assert.equal(await text('#frequency-value'),'14.134725');
      assert.notEqual(await at('#pair').innerHTML(),first);
      assert.equal(await text('#peak'),'< 10⁻¹⁰');
      const flat = async () => new Set((await at('#live').getAttribute('d')).match(/ [\d.]+/g)).size === 1;
      assert.ok(await flat());
      assert.equal(await text('#tune-label'),'Next dip');
      if (width < 600) {
        await at('#tune').tap();
        assert.equal(await text('#frequency-value'),'21.022040');
        await at('#dips button').first().tap();
      }
      await at('#taper').press('Home');
      assert.equal(await text('#taper-value'),'2.20');
      assert.ok(!await flat());
      await at('#orbit').click();
      await page.waitForFunction(() => !document.getElementById('probe').hidden);
      if (width < 600) {
        assert.match(await text('#status'),/step 1 of 8/);
        for (let n = 0; n < 8; n++) await at('#orbit').tap();
      } else {
        await page.waitForFunction(() => document.getElementById('orbit').textContent === 'Orbit dip');
      }
      await waitForDip();
      await at('#fifths').press('Enter');
      assert.ok(!await flat());
      assert.equal(await at('#dips button').count(),8);
      await fits();
      await at('#map').scrollIntoViewIfNeeded();
      const rect = await at('#map').boundingBox();
      const hit = [rect.x+rect.width*(6.64845-4)/22,rect.y+rect.height/2];
      if (width < 600) await page.touchscreen.tap(...hit);
      else await page.mouse.click(...hit);
      assert.equal(await text('#frequency-value'),'6.648453');
      assert.ok(await flat());
      await at('#detune').click();
      assert.ok(!await flat());
      await at('#frequency').press('ArrowRight');
      assert.equal(await text('#frequency-value'),'6.098453');
      assert.equal(await text('#fraction'),'98.45%');
      await at('#count').press('Home');
      assert.equal(await text('#fraction'),'70.70%');
      await at('#count').press('ArrowRight');
      await at('#show-fifths').click();
      assert.equal(await text('#frequency-value'),'9.831444');
      assert.ok(await flat());
    } else {
      assert.equal(await at('#instrument').isVisible(),false);
      assert.ok(await at('#fallback svg').isVisible());
      assert.match(await text('#fallback'),/14\.134725/);
    }
    await at('a[href="#ordinary"]').click();
    await at('#ordinary summary').click();
    assert.match(await text('#ordinary details'), /Five readings alone cannot rule out a wave/);
    const rows = await at('#ordinary tbody tr').evaluateAll(nodes => nodes.map(row =>
      Array.from(row.cells, cell => [cell.textContent, cell.querySelector('meter')?.value ?? null])));
    const control = [['1', .179, .186], ['10', .436, .449], ['100', .703, .733],
      ['1,000', .866, .929], ['10,000', .945, 1.035]];
    assert.deepEqual(rows, control.map(([n, a, b]) => [[n, null], [a.toFixed(3), a], [b.toFixed(3), b]]));
    await at('details').evaluateAll(nodes => nodes.forEach(d => d.open = true));
    await fits();
    assert.deepEqual(errors,[]);
    console.log(`PASS: boundary spectrum (${width}px, JS=${javaScriptEnabled})`);
    await page.close();
  }
} finally { await browser.close(); }
