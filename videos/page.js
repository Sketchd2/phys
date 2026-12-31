// Opens one of the viewer pages with its clock held by the film: every picture
// moves the page's own time on by exactly one frame, however long the picture
// takes to make, so a second of film is a second of the page's clock.
//
// The engine and the drawing are the page's own. Two things are opened up in the
// copy that is filmed: the camera, and what the camera frames (`window.__fix`),
// which the page otherwise refits to the tree on every frame, so that a tree
// growing would never look as if it grew.
const { chromium } = require('playwright');
const fs = require('fs');

function opened(html) {
  const swap = (a, b) => {
    if (html.split(a).length !== 2) throw new Error('the page has changed: ' + a);
    html = html.replace(a, () => b);
  };
  swap('const cam = {', 'const cam = window.__cam = {');
  swap('let wasm = null, mem = null, running = true', 'let wasm = null, mem = null, running = true; window.__engine = () => wasm; window.__read = () => Array.from(readouts()); let __n = 0');
  // What is drawn can be handed in: nothing, while the engine holds nothing, or the tree part folded.
  swap('function geometry() {', 'function geometry() { return window.__show || held(); }\n  window.__held = () => held(); window.__draw = () => draw();\n  function held() {');
  // Leaves are the engine's; the light on them is this film's: more on the higher ones.
  swap('const lit = 0.75 + 0.25 * Math.sin(o * 12.9898);', 'const lit = (0.8 + 0.2 * Math.sin(o * 12.9898)) * (0.8 + 0.55 * Math.max(0, Math.min(1, (data[o + 2] - 8) / 4)));');
  html = html.replace(/const centre = (\[.*?\]);\n(\s*)const extent = (.*?);\n/, (_, c, s, e) =>
    `const __f = window.__fix;\n${s}const centre = __f ? __f.centre : ${c};\n${s}const extent = __f ? __f.extent : ${e};\n${s}window.__auto = { centre, extent };\n`);
  if (!html.includes('__auto')) throw new Error('the page frames its picture another way now');
  return html;
}

exports.open = async function (file, { width, height, scale = 1, css = '' }) {
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width, height }, deviceScaleFactor: scale, colorScheme: 'dark' });
  page.on('pageerror', (e) => { console.error('page:', e.message); process.exitCode = 1; });
  await page.addInitScript(() => {
    let now = 0, queue = [];
    performance.now = () => now;
    window.requestAnimationFrame = (f) => { queue.push(f); return queue.length; };
    window.__tick = (ms) => { now += ms; const q = queue; queue = []; for (const f of q) f(now); };
  });
  const html = opened(fs.readFileSync(file, 'utf8')) + `<style>
    .app{display:block!important;height:100vh!important;min-height:0!important}
    .stage{position:fixed!important;inset:0!important;height:100vh!important}
    .stage canvas{width:100%!important;height:100%!important}
    .rail,.hint,.overlay,.status{display:none!important}
    ${css}</style>`;
  const at = file.replace(/.*\//, '/tmp/film-' + process.pid + '-');
  fs.writeFileSync(at, html);
  await page.goto('file://' + at, { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__engine && window.__engine());
  fs.unlinkSync(at);
  // The page may have measured its picture before the layout above was in place, and would then stretch it to fit.
  const size = await page.evaluate(() => { window.dispatchEvent(new Event('resize')); const v = document.getElementById('view'); return [v.width, v.height]; });
  if (size[0] !== Math.floor(width * scale) || size[1] !== Math.floor(height * scale)) throw new Error(`the page draws ${size}, not ${width * scale},${height * scale}`);
  return { browser, page };
};
