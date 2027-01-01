// Serve site/ over HTTP. Then: node scripts/check-twins-browser.mjs SITE_URL
import assert from 'node:assert/strict';
const {chromium} = await import(process.env.PLAYWRIGHT_MODULE || 'playwright');
const site = new URL(process.argv[2]);
const browser = await chromium.launch({executablePath:process.env.CHROMIUM_PATH});
try {
  for (const [width, javaScriptEnabled] of [[1280,true],[320,true],[360,false]]) {
    const page = await browser.newPage({viewport:{width,height:850}, javaScriptEnabled,
      hasTouch:width < 600, colorScheme:width > 600 ? 'light' : 'dark', reducedMotion:'reduce'});
    const at = selector => page.locator(selector);
    const errors = [];
    page.on('pageerror', error => errors.push(error.message));
    await page.route('**/*', route => new URL(route.request().url()).origin === site.origin
      ? route.continue() : route.abort());
    const fits = async () => assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    await page.goto(site.href);
    await at('#research a[href="twins.html"]').click();
    await fits();
    assert.match(await at('.results').innerText(), /510 \/ 512/);
    if (javaScriptEnabled) {
      await at('#scan').waitFor({state:'visible'});
      assert.equal(await at('canvas').count(), 4);
      assert.match(await at('#report').innerText(), /4,096 dots each · 2 of 2 correct/);
      assert.deepEqual(await at('.topline strong').allTextContents(), ['4.01%', '10.15%']);
      await at('#count').selectOption('256');
      assert.match(await at('#report').innerText(), /1 of 2 correct/);
      const before = await at('.scale').allTextContents();
      if (width < 600) await at('#redraw').tap();
      else await at('#redraw').press('Enter');
      assert.notDeepEqual(await at('.scale').allTextContents(), before);
      await at('#count').selectOption('16384');
      assert.match(await at('#report').innerText(), /16,384 dots/);
      assert.equal(await at('#products span').count(), 4);
      assert.equal(await at('#exact').textContent(), '5.524');
      await at('#choices button[value="3"]').click();
      assert.equal(await at('#products span').count(), 2);
      assert.equal(await at('#exact').textContent(), '2.322');
      await at('#choices button[value="9"]').click();
      assert.equal(await at('#products span').count(), 3);
      assert.match(await at('#reading').innerText(), /256 of 256/);
      const trace = await at('#curve').getAttribute('d');
      await at('#toggle').press('Space');
      assert.notEqual(await at('#curve').getAttribute('d'), trace);
      assert.match(await at('#reading').innerText(), /6\.02117/);
      await at('#toggle').click();
      assert.equal(await at('#curve').getAttribute('d'), trace);
    } else {
      for (const box of ['#experiment','#group-demo','#scan']) assert.ok(!await at(box).isVisible());
      assert.match(await at('main').innerText(), /81 times faster/);
    }
    await at('details').evaluateAll(nodes => nodes.forEach(d => d.open = true));
    await fits();
    assert.deepEqual(errors, []);
    console.log(`PASS: signal twins (${width}px, JS=${javaScriptEnabled})`);
    await page.close();
  }
} finally { await browser.close(); }
