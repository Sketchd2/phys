const { chromium } = require('playwright');
(async () => {
  const [years, out] = process.argv.slice(2);
  const b = await chromium.launch(); const p = await b.newPage({ viewport: { width: 1000, height: 640 } });
  p.on('pageerror', e => console.log('ERR', e.message));
  await p.goto('file://' + process.cwd() + '/viewer/index.html', { waitUntil: 'domcontentloaded' });
  await p.waitForTimeout(1500);
  const say = async (n) => { await p.screenshot({ path: `${out}-${n}.png` }); console.log(n, await p.evaluate(() => ['roMass','roHeight','roAge','roMembers','roUtil','roBroken','roShed'].map(k => k + '=' + document.getElementById(k).textContent).join(' '))); };
  await say(0); await p.waitForTimeout(+years * 300); await say(1); await p.waitForTimeout(+years * 700); await say(2);
  await p.evaluate(() => { const r = document.getElementById('rate'); r.value = 0; r.dispatchEvent(new Event('input')); document.getElementById('strike').click(); });
  await p.waitForTimeout(700); await say(3); await p.waitForTimeout(3000); await say(4);
  await b.close();
})();
