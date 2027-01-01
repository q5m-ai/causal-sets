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
    assert.match(await at('.results').first().innerText(), /510 \/ 512/);
    assert.match(await at('#crossing').innerText(), /local wave calculation/);
    assert.equal(await at('#budget').innerText(), '1.67 billion – 8.06 billion');
    assert.match(await at('#echoes').innerText(), /Three random times/);
    assert.match(await at('#echoes').innerText(), /22\.74%/);
    if (javaScriptEnabled) {
      await at('#scan').waitFor({state:'visible'});
      assert.equal(await at('#experiment canvas').count(), 4);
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
      await at('#windows button[value="0.75"]').click();
      assert.equal(await at('#missing').innerText(), '728');
      assert.equal(await at('#budget').innerText(), '195 billion – 942 billion');
      await at('#windows button[value="0.5"]').press('Enter');
      assert.equal(await at('#missing').innerText(), '15');
      assert.equal(await at('#budget').innerText(), '455 trillion – 2.19 quadrillion');
      assert.equal(await at('#band').getAttribute('width'), '168');
      assert.equal(await at('.globe canvas').count(), 3);
      const axis = value => at(`#echo-axis button[value="${value}"]`);
      const tides = () => at('#echo-reading').innerText();
      assert.match(await tides(), /A 0 · B 0 · C \+0\.3333/);
      assert.deepEqual(await at('.echo-cost td').allTextContents(), ['0','0','+0.0505','0','0','+0.0266']);
      for (const [scale, ratio] of [[16,'52.61'],[64,'32.02'],[256,'27.66'],[1024,'24.04'],[2048,'23.40'],[4096,'22.96']]) {
        await at('#echo-bank').selectOption(String(scale));
        assert.equal(await at('#echo-ratio strong').innerText(), ratio+'%');
      }
      await axis('x').press('Enter');
      assert.match(await tides(), /A −0\.5000 · B 0 · C 0/);
      assert.equal(await at('.echo-cost td').first().innerText(), '−0.0839');
      if (width < 600) await axis('y').tap();
      else await axis('y').click();
      assert.match(await tides(), /A \+0\.5000 · B −0\.5000 · C 0/);
      await at('#turn').press('ArrowLeft');
      assert.equal(await axis('y').getAttribute('aria-pressed'), 'false');
      assert.match(await tides(), /C \+/);
      await at('#tilt').press('End');
      assert.match(await tides(), /A 0 · B \+0\.5000 · C 0/);
      await axis('sky').click();
      assert.ok(await at('#turn').isDisabled());
      assert.match(await at('#echo-ratio').innerText(), /No ratio/);
      assert.deepEqual(await at('.echo-cost td').allTextContents(), Array(6).fill('0'));
      assert.equal(await at('.globe span:visible').count(), 0);
      await axis('diagonal').click();
      assert.ok(await at('#turn').isEnabled());
      assert.match(await tides(), /A 0 · B 0 · C \+0\.3333/);
    } else {
      for (const box of ['#experiment','#group-demo','#scan','#windows','#echo-demo']) assert.ok(!await at(box).isVisible());
      assert.match(await at('main').innerText(), /81 times faster/);
    }
    await at('details').evaluateAll(nodes => nodes.forEach(d => d.open = true));
    await fits();
    assert.deepEqual(errors, []);
    console.log(`PASS: signal twins (${width}px, JS=${javaScriptEnabled})`);
    await page.close();
  }
} finally { await browser.close(); }
