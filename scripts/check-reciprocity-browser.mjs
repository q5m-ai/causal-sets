// Serve site/ locally, then: node scripts/check-reciprocity-browser.mjs SITE_URL
import assert from 'node:assert/strict';
const {chromium} = await import(process.env.PLAYWRIGHT_MODULE || 'playwright');
const base = process.argv[2];
if (!base) throw new Error('Supply the URL of the served site/ directory');
const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH});
try {
  for (const [width, javaScriptEnabled] of [[1280, true], [320, true], [360, false]]) {
    const page = await browser.newPage({viewport: {width, height: 850}, javaScriptEnabled,
      colorScheme: width < 400 ? 'dark' : 'light', reducedMotion: 'reduce'});
    const errors = [];
    page.on('pageerror', error => errors.push(error.message));
    await page.route('**/*', route => new URL(route.request().url()).origin === new URL(base).origin
      ? route.continue() : route.abort());
    await page.goto(new URL('reciprocity.html', base).href);
    const at = selector => page.locator(selector);
    const text = selector => at(selector).textContent();
    const checkLayout = async () => {
      assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
      assert.ok(await at('.drawing').evaluateAll(([a,b]) => a.getBoundingClientRect().top === b.getBoundingClientRect().top));
    };
    await checkLayout();
    assert.equal(await text('#gap'), '+0.02458975');
    assert.equal(await at('#toolbar').isVisible(), javaScriptEnabled);
    assert.equal(await at('#prime-lab').isVisible(), javaScriptEnabled);
    assert.equal(await at('#static-primes').isVisible(), !javaScriptEnabled);
    if (javaScriptEnabled) {
      const faces = await at('.drawing').evaluateAll(svgs => svgs.map(svg =>
        [...svg.querySelectorAll('polygon')].map(face => face.getAttribute('points'))));
      assert.ok(faces[0].length > 0);
      assert.notDeepEqual(faces[0], faces[1]);
      await at('#detail').press('Enter');
      const changes = () => at('.changed').allTextContents();
      assert.deepEqual(await changes(), ['Changed: 30.4%', 'Changed: 23.5%']);
      await at('#shift').press('Home');
      assert.deepEqual(await changes(), ['Changed: 0.0%', 'Changed: 0.0%']);
      await at('#shift').press('End');
      assert.deepEqual(await changes(), ['Changed: 52.0%', 'Changed: 36.9%']);
      assert.equal(await text('#gap'), '+0.02458975'); // moving the copy is not a new limiting action
      await at('input[value="5"]').press('ArrowLeft');
      assert.ok(await at('input[value="40"]').isChecked());
      await checkLayout();
      assert.equal(await text('#area'), '16');
      assert.equal(await text('#volume'), '5.5');
      assert.equal(await text('#target'), '0.04750035');
      assert.equal(await text('#gap'), '+0.04750035');
      await at('#solid').click();
      await checkLayout();
      assert.ok(await at('#shift').isHidden());
      await at('input[value="5"]').check();
      await at('#count').press('Home');
      assert.ok(await at('#previous').isDisabled());
      assert.match(await text('#prime-summary'), /2 is inert.*M−, width 2\/5/);
      await at('#next').click();
      const afterTwo = await text('#estimate');
      await at('#count').press('ArrowRight');
      assert.match(await text('#prime-summary'), /5 ramifies.*no matching pulse/);
      assert.equal(await text('#estimate'), afterTwo);
      await at('#count').press('End');
      assert.ok(await at('#next').isDisabled());
      assert.equal(await text('#estimate'), '0.02459840');
      await at('#product').click({position: {x: 62, y: 20}});
      assert.equal(await at('#count').inputValue(), '1');
    } else {
      assert.equal(await at('.drawing path:visible').count(), 2);
      assert.match(await text('#static-primes'), /0\.024598/);
    }
    await at('summary').click();
    await checkLayout();
    assert.deepEqual(errors, []);
    await page.close();
    console.log(`PASS: regions, pulses, primes and layout (${width}px, JS=${javaScriptEnabled})`);
  }
} finally { await browser.close(); }
