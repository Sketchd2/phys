const { chromium } = require('playwright');
(async () => {
  const [wind, years, out] = process.argv.slice(2);
  const b = await chromium.launch(); const p = await b.newPage({ viewport: { width: 1000, height: 640 } });
  p.on('pageerror', e => console.log('ERR', e.message));
  await p.goto('file://' + process.cwd() + '/viewer/forest.html', { waitUntil: 'domcontentloaded' });
  await p.waitForTimeout(1500);
  await p.waitForTimeout(+years * 1000);
  await p.evaluate(({ wind }) => { const r = document.getElementById('rate'); r.value = 0; r.dispatchEvent(new Event('input')); const e = document.getElementById('wind'); e.value = wind; e.dispatchEvent(new Event('input')); }, { wind });
  for (let i = 0; i < 12; i++) { await p.waitForTimeout(700); await p.screenshot({ path: `${out}-${i}.png` });
    console.log(i, await p.evaluate(() => ['roTrees','roMass','roHeight','roAge','roBroken','roFalling','roImpact','roGust'].map(k => k + '=' + document.getElementById(k).textContent).join(' '))); }
  await b.close();
})();
