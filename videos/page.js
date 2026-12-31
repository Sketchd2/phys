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
  // What is drawn can be handed in: nothing, while the engine holds nothing, or what a stroke of lightning took off.
  swap('function geometry() {', 'function geometry() { if (window.__show) return window.__show; return window.__dress ? window.__dress(held()) : held(); }\n  window.__held = () => held(); window.__draw = () => draw();\n  function held() {');
  // A piece with less than nothing in its last number is a leaf, and the number how much light is on it. One with 2 or more is what a
  // stroke took off, and what is over 2 is how plainly it is shown.
  swap('ctx.strokeStyle = stressColour(data[o + 7], shade);', `const lit = -data[o + 7];
      ctx.strokeStyle = lit > 0 ? 'rgb(' + [150, 176, 84].map((v, q) => Math.round(v * (0.34 + 0.66 * lit) * (0.55 + 0.45 * shade) * (q === 0 ? 0.62 + 0.38 * lit : 1))) + ')' : data[o + 7] >= 2 ? 'rgba(255,90,69,' + (data[o + 7] - 2) + ')' : stressColour(data[o + 7], shade);`);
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
