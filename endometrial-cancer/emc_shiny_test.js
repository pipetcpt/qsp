const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch({ args: ['--no-sandbox'] });
  const p = await b.newPage({ viewport: { width: 1600, height: 1100 } });
  const errs = [];
  p.on('console', m => { if (m.type() === 'error') errs.push(m.text()); });
  p.on('pageerror', e => errs.push('PAGEERROR ' + e.message));
  await p.goto('http://127.0.0.1:7788/', { waitUntil: 'networkidle', timeout: 120000 });
  await p.waitForTimeout(20000);
  const tabs = ['profile','pk','pd','tumour','immune','endpoint','compare','tmb','refs'];
  const out = {};
  for (const t of tabs) {
    await p.click(`a[data-value="${t}"]`);
    await p.waitForTimeout(t === 'compare' ? 30000 : 9000);
    if (t === 'tmb') { await p.click('#run_sweep'); await p.waitForTimeout(60000); }
    const imgs = await p.$$eval('.shiny-plot-output img', e => e.filter(x=>x.naturalWidth>50).length);
    const tbls = await p.$$eval('.dataTable tbody tr', e => e.length);
    const boxes = await p.$$eval('.small-box, .info-box', e => e.length);
    const recalc = await p.$$eval('.recalculating', e => e.length);
    const empty = await p.$$eval('.shiny-plot-output', e => e.filter(x=>!x.querySelector('img')).length);
    out[t] = { plots: imgs, emptyPlots: empty, tableRows: tbls, valueBoxes: boxes, recalculating: recalc };
    await p.screenshot({ path: `/tmp/claude-0/-home-user-qsp/061ee36f-2c5c-5f37-bfe8-c6f2a52d1c0d/scratchpad/shot_${t}.png`, fullPage: true, scale: 'css' });
  }
  // exercise inputs
  await p.click('a[data-value="tumour"]');
  for (const [id, val] of [['molclass','4'],['scenario','7. Letrozole + everolimus (Slomovitz 2015)']]) {
    await p.evaluate(([i,v]) => { const s=document.getElementById(i); s.value=v; if (s.selectize) s.selectize.setValue(v); window.Shiny.setInputValue(i, v); }, [id, val]);
    await p.waitForTimeout(15000);
  }
  await p.screenshot({ path: '/tmp/claude-0/-home-user-qsp/061ee36f-2c5c-5f37-bfe8-c6f2a52d1c0d/scratchpad/shot_inputs.png', fullPage: true, scale: 'css' });
  out.afterInputChange = { plots: await p.$$eval('.shiny-plot-output img', e=>e.filter(x=>x.naturalWidth>50).length) };
  console.log(JSON.stringify(out, null, 1));
  console.log('CONSOLE ERRORS: ' + JSON.stringify(errs.slice(0, 20)));
  await b.close();
})();
