// The pictures of the first video, a tree that comes back from a few bytes:
//
//     node videos/tree.js PAGE OUT [WIDTH HEIGHT SCALE] [--still SECOND,SECOND]
//
// PAGE is viewer/index.html. OUT gets a numbered picture for each frame and `said.json`, which holds what the page read at
// each of them, so that no caption's number is typed in by hand. Nothing in the pictures is put there by this file but
// where the camera is and which of the page's own buttons is pressed when.
const { open } = require('./page.js');
const fs = require('fs');
const F = 30;

const argv = process.argv.slice(2);
const at = argv.indexOf('--still');
const stills = at >= 0 ? argv.splice(at, 2)[1].split(',').map((s) => Math.round(s * F)) : null;
const [file, out, width = 640, height = 360, scale = 1] = argv;

const ease = (x) => { x = Math.max(0, Math.min(1, x)); return x * x * (3 - 2 * x); };
const mix = (a, b, x) => a + (b - a) * ease(x);
const tall = +height > +width;

// Seconds. The growing is 0.1 of a year a frame, 3 years a second.
const GROW = 10, END = 38;
const gone = [[13.5, 16], [27.5, 29.5]]; // nothing of the tree is held between these
const strikes = [20.5, 22.5, 24.5];

// Height of the middle of the picture, and half of how much is in it, in metres.
function camera(t) {
  const near = ease((t - 17.5) / 2.5) * (1 - ease((t - 32) / 3));
  const z = (tall ? -1.6 : -1.9) + (tall ? 0.6 : 1.7) * near, r = 5.9 - (tall ? 0.2 : 1.1) * near;
  return { fix: { centre: [0, 0, z], extent: r * (tall ? 1.6 : 1) }, cam: { az: 0.75 + 0.035 * t, el: 0.08, dist: 0.8 } };
}

(async () => {
  const { browser, page } = await open(file, { width: +width, height: +height, scale: +scale,
    css: ':root{--member:#c49a6c!important;--crit:#ff5a45!important}' }); // the page's brown is too dark on a phone
  fs.mkdirSync(out, { recursive: true });
  const said = [];
  for (let n = 0; n < END * F; n++) {
    const t = n / F, on = (s) => Math.round(s * F) === n;
    const what = gone.some((g) => on(g[0])) ? 'discard' : gone.some((g) => on(g[1])) ? 'back'
      : gone.some((g) => t > g[0] && t < g[1]) ? 'nothing' : strikes.some(on) ? 'strike' : null;
    const s = await page.evaluate(({ what, c, stop }) => {
      window.__fix = c.fix; Object.assign(window.__cam, c.cam);
      const copy = () => { const g = __held(); return { n: g.n, data: Float32Array.from(g.data) }; };
      const pixels = () => document.getElementById('view').toDataURL();
      let same = null, dropped = null;
      if (stop) document.getElementById('play').click();
      if (what === 'discard') {
        window.__was = copy();
        dropped = __engine().coarsen(); // what the page's button calls; the page would draw it again at once
        window.__left = __engine().detail_bytes();
        window.__show = { n: 0, data: new Float32Array(0) };
      }
      if (what === 'discard' || what === 'nothing') window.__draw();
      else {
        if (what === 'back') { window.__show = window.__was; window.__draw(); same = { pixels: pixels() }; }
        const before = what === 'strike' ? copy() : null;
        if (what === 'strike') document.getElementById('strike').click();
        window.__show = null;
        window.__tick(what === 'back' ? 0 : 1000 / 30);
        if (what === 'back') {
          const g = __held(), w = window.__was;
          same = { pixels: same.pixels === pixels(), numbers: g.n === w.n && w.data.every((v, i) => v === g.data[i]), of: w.data.length };
        }
        if (before) {
          // What the stroke took. The page lists the pieces in one order and leaves out what is gone, so the two lists
          // are walked together, piece by piece, by how long each is and which way it goes. The whole tree also
          // comes out a little smaller, by as much as its wood is less, so not by where they stand.
          const g = copy(), way = (d, i) => [0, 1, 2].map((k) => d[i * 8 + 3 + k] - d[i * 8 + k]);
          window.__lost = [];
          let j = 0;
          for (let i = 0; i < before.n; i++) {
            const u = way(before.data, i), v = j < g.n ? way(g.data, j) : [9, 9, 9];
            if (Math.hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]) < 0.02 * Math.hypot(...u)) j++;
            else window.__lost.push(...before.data.slice(i * 8, i * 8 + 7), 1);
          }
          if (j !== g.n) throw new Error('lost count: ' + j + ' of ' + g.n);
          window.__since = 0;
        }
        if (window.__lost && window.__since++ < 36) {
          const g = __held(), d = new Float32Array(g.n * 8 + window.__lost.length);
          d.set(g.data); d.set(window.__lost, g.n * 8);
          window.__show = { n: d.length / 8, data: d }; window.__draw(); window.__show = null;
        }
      }
      const r = __read();
      return { mass: r[0], height: r[1], members: r[3], state: r[4], broken: r[6], shed: r[7], what, dropped, same,
        lost: what === 'strike' ? window.__lost.length / 8 : null, detail: __engine().detail_bytes() };
    }, { what, c: camera(t), stop: n === GROW * F });
    said.push({ n, t, years: Math.min(n, GROW * F - 1) * 0.1, ...s });
    if (!stills || stills.includes(n)) await page.screenshot({ path: `${out}/${String(n).padStart(5, '0')}.png` });
  }
  fs.writeFileSync(`${out}/said.json`, JSON.stringify(said));
  for (const s of said.filter((s) => (s.what && s.what !== 'nothing') || s.n === GROW * F - 1)) console.log(JSON.stringify(s));
  await browser.close();
})();
