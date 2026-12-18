// Launches the Shiny app and visits every tab in headless Chromium.
// Usage (from this directory): node eoe_shiny_test.js
const { spawn } = require('child_process');
const { chromium } = require('playwright');
const PORT = 8765;
(async () => {
  const app = spawn('Rscript', ['-e', `shiny::runApp('eoe_shiny_app.R', port=${PORT}, launch.browser=FALSE)`],
                    { cwd: __dirname });
  let serverErr = '';
  app.stderr.on('data', d => { serverErr += d.toString(); });
  for (let i = 0; i < 120; i++) {
    try { await fetch(`http://127.0.0.1:${PORT}`); break; } catch (e) { await new Promise(r => setTimeout(r, 1000)); }
  }
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1500, height: 1000 } });
  const consoleErr = [];
  page.on('console', m => { if (m.type() === 'error') consoleErr.push(m.text()); });
  page.on('pageerror', e => consoleErr.push(String(e)));
  page.on('response', r => { if (r.status() >= 400) console.log('HTTP', r.status(), r.url()); });
  await page.goto(`http://127.0.0.1:${PORT}`);
  await page.waitForSelector('.nav-tabs');
  const tabs = await page.$$eval('.nav-tabs a', as => as.map(a => a.textContent.trim()));
  let bad = 0;
  for (const t of tabs) {
    await page.click(`.nav-tabs a:text-is("${t}")`);
    if (t === 'Virtual trial') await page.click('#runvt');
    await page.waitForTimeout(500);
    await page.waitForFunction(() => !document.querySelector('html.shiny-busy'), null, { timeout: 120000 });
    await page.waitForTimeout(800);
    const errs = await page.$$eval('.tab-pane.active .shiny-output-error:not(.shiny-output-error-validation)',
                                   e => e.map(x => x.textContent));
    const imgs = await page.$$eval('.tab-pane.active .shiny-plot-output img', e => e.length);
    console.log(`${t.padEnd(22)} plots=${imgs} errors=${errs.length}`);
    bad += errs.length;
    await page.screenshot({ path: `/tmp/claude-0/-home-user-qsp/50d8e6ed-8b46-54e8-9a5d-4aad9c1813ae/scratchpad/eoe_tab_${t.replace(/\W+/g, '_')}.png` });
  }
  console.log(`tabs=${tabs.length} output errors=${bad} console errors=${consoleErr.length}` +
              ` server errors=${(serverErr.match(/Error/g) || []).length}`);
  consoleErr.forEach(e => console.log('console:', e));
  await browser.close(); app.kill();
  process.exit(bad || consoleErr.length ? 1 : 0);
})();
