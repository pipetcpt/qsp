// Drive the dyslipidemia Shiny dashboard in headless Chromium: open every
// tab, exercise the controls, and fail on any JS error, 500 or Shiny error
// message rendered into the page.
const { chromium } = require('playwright');

const URL = process.env.APP_URL || 'http://127.0.0.1:7788';
const SHOT = process.env.SHOT_DIR || '/tmp/shots';

(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox'] });
  const page = await browser.newPage({ viewport: { width: 1500, height: 1000 } });

  const jsErrors = [];
  const badResponses = [];
  page.on('pageerror', e => jsErrors.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') jsErrors.push('console: ' + m.text()); });
  page.on('response', r => { if (r.status() >= 400) badResponses.push(r.status() + ' ' + r.url()); });

  await page.goto(URL, { waitUntil: 'networkidle', timeout: 120000 });
  await page.waitForTimeout(4000);

  const tabs = await page.$$eval('.nav-link, a[data-bs-toggle="tab"]',
    els => els.map(e => e.textContent.trim()).filter(Boolean));
  console.log('tabs found: ' + JSON.stringify(tabs));

  const settle = async () => {
    await page.waitForTimeout(1200);
    for (let i = 0; i < 90; i++) {
      const busy = await page.$$eval('.recalculating, .shiny-busy',
        els => els.length).catch(() => 0);
      const anyBusy = await page.evaluate(
        () => document.documentElement.classList.contains('shiny-busy'));
      if (!busy && !anyBusy) break;
      await page.waitForTimeout(700);
    }
    await page.waitForTimeout(900);
  };

  const errorsOnPage = async () =>
    page.$$eval('.shiny-output-error, .shiny-output-error-validation',
      els => els.map(e => e.textContent.trim()).filter(t => t.length));

  let problems = 0;
  for (let i = 0; i < tabs.length; i++) {
    const t = tabs[i];
    await page.click(`text="${t}"`, { timeout: 30000 }).catch(() => {});
    await settle();
    const errs = await errorsOnPage();
    const real = errs.filter(e =>
      !/Select a |No drug |No small-molecule/.test(e));
    const plots = await page.$$eval('.shiny-plot-output img',
      els => els.filter(e => e.naturalWidth > 10).length).catch(() => 0);
    const tbls = await page.$$eval('table', els => els.length).catch(() => 0);
    console.log(`tab ${i + 1} "${t}": plots=${plots} tables=${tbls} errors=${real.length}`);
    real.forEach(e => { problems++; console.log('   ERROR: ' + e.slice(0, 200)); });
    await page.screenshot({ path: `${SHOT}/tab${i + 1}.png`, fullPage: true });
  }

  // Exercise the controls: turn every add-on drug on, switch statin, extend run
  console.log('--- exercising controls ---');
  const toggles = ['eze', 'bmp', 'fen', 'incl'];
  for (const id of toggles) {
    await page.check(`#${id}`, { timeout: 15000 }).catch(e => console.log('  skip ' + id));
  }
  await page.selectOption('#mab', 'evolocumab|140 mg Q2W').catch(() => {});
  await page.selectOption('#statin', 'rosuvastatin').catch(() => {});
  await settle();
  await page.selectOption('#risk_cat', 'very high').catch(() => {});
  await settle();

  for (let i = 0; i < tabs.length; i++) {
    await page.click(`text="${tabs[i]}"`, { timeout: 30000 }).catch(() => {});
    await settle();
    const errs = (await errorsOnPage()).filter(e =>
      !/Select a |No drug |No small-molecule/.test(e));
    console.log(`  all-drugs tab ${i + 1} "${tabs[i]}": errors=${errs.length}`);
    errs.forEach(e => { problems++; console.log('   ERROR: ' + e.slice(0, 200)); });
    await page.screenshot({ path: `${SHOT}/all_tab${i + 1}.png`, fullPage: true });
  }

  // No-drug case: everything off
  console.log('--- no drug at all ---');
  for (const id of toggles) await page.uncheck(`#${id}`).catch(() => {});
  await page.selectOption('#mab', 'none').catch(() => {});
  await page.selectOption('#statin', 'none').catch(() => {});
  await settle();
  for (let i = 0; i < tabs.length; i++) {
    await page.click(`text="${tabs[i]}"`, { timeout: 30000 }).catch(() => {});
    await settle();
    const errs = (await errorsOnPage()).filter(e =>
      !/Select a |No drug |No small-molecule/.test(e));
    console.log(`  no-drug tab ${i + 1} "${tabs[i]}": errors=${errs.length}`);
    errs.forEach(e => { problems++; console.log('   ERROR: ' + e.slice(0, 200)); });
  }

  console.log('\nJS errors: ' + jsErrors.length);
  jsErrors.slice(0, 10).forEach(e => console.log('  ' + e.slice(0, 200)));
  console.log('HTTP >=400: ' + badResponses.length);
  badResponses.slice(0, 10).forEach(e => console.log('  ' + e));
  console.log('RENDER PROBLEMS: ' + problems);
  await browser.close();
  process.exit(problems + jsErrors.length + badResponses.length > 0 ? 1 : 0);
})();
