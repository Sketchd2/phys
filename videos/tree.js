// The pictures of the first video, a tree that comes back from a few bytes:
//
//     node videos/tree.js PAGE OUT [WIDTH HEIGHT SCALE] [--still SECOND,SECOND]
//
// PAGE is viewer/index.html. OUT gets a numbered picture for each frame and `said.json`, which holds what the page read at
// each of them, so that no caption's number is typed in by hand. This file puts in the pictures where the camera is,
// which of the page's own buttons is pressed when, and one thing that is not the engine's: the engine lets a tree's detail go in
// one step and draws it again in one, in a few thousandths of a second, and here that is slowed down, so that it can be seen. The
// order is the engine's own: it lays the pieces down trunk first and twigs last, each after the one it grows from. The light
// left where the tree stood is only there to mark the place.
//
// With --leaves the tree is given leaves, which the engine has none of yet: they are drawn on here, a few at the end of every last
// twig, and count for nothing in any number.
const { open } = require('./page.js');
const fs = require('fs');
const F = 30;

const argv = process.argv.slice(2);
const leaves = argv.includes('--leaves') && argv.splice(argv.indexOf('--leaves'), 1).length > 0;
const at = argv.indexOf('--still');
const stills = at >= 0 ? argv.splice(at, 2)[1].split(',').map((s) => Math.round(s * F)) : null;
const [file, out, width = 640, height = 360, scale = 1] = argv;

const ease = (x) => { x = Math.max(0, Math.min(1, x)); return x * x * (3 - 2 * x); };
const mix = (a, b, x) => a + (b - a) * ease(x);
const tall = +height > +width;

// Seconds. The growing is 0.1 of a year a frame, 3 years a second.
const GROW = 10, END = 41.5;
// The tree folds up between the first two, and there the engine lets it go; at the third the engine draws it again, and it unfolds
// until the fourth.
const away = [[13.3, 15.5, 17.4, 19.6], [28.9, 31.1, 32.6, 34.8]];
const gone = away.map((a) => [a[1], a[2]]); // nothing of the tree is held between these
const strikes = [21.9, 23.9, 25.9];
const on = (n, s) => Math.round(s * F) === n;

// How much of the tree is unfolded, 1 for all of it.
const unfolded = (t) => Math.min(...away.map(([a, b, c, d]) => (t < c ? 1 - ease((t - a) / (b - a)) : ease((t - c) / (d - c)))));

// Height of the middle of the picture, and half of how much is in it, in metres. The detail goes with distance, never with which way
// anybody is looking (the owner's), so the camera draws back, to 7 times as far, and does not turn.
function camera(t) {
  const near = ease((t - 19.6) / 2.2) * (1 - ease((t - 26.9) / 2)) + ease((t - 34.8) / 1.6);
  const far = Math.max(...away.map(([a, b, c, d]) => ease((t - a + 0.3) / (b - a + 0.5)) * (1 - ease((t - c + 0.2) / (d - c + 0.4)))));
  const z = (tall ? -1.6 : -1.9) + (tall ? 0.6 : 1.7) * near, r = 5.9 - (tall ? 0.2 : 1.1) * near;
  return { fix: { centre: [0, 0, z], extent: r * (tall ? 1.6 : 1) * (1 + 6 * far) }, cam: { az: 0.75 + 0.035 * t, el: 0.08, dist: 0.8 } };
}

// In the page: the pieces of a tree, part folded, and the light at its foot.
function helpers(leaves) {
  const ease = (x) => { x = Math.max(0, Math.min(1, x)); return x * x * (3 - 2 * x); };
  window.__folded = (g, k) => {
    const d = g.data, tip = new Map(), deep = [], key = (o) => [d[o], d[o + 1], d[o + 2]].map((x) => x.toFixed(3)).join();
    for (let i = 0; i < g.n; i++) {
      const up = tip.get(key(i * 8));
      if (up === undefined && i) throw new Error('a piece before the one it grows from');
      deep.push(i ? deep[up] + 1 : 0); tip.set(key(i * 8 + 3), i);
    }
    const front = k * (Math.max(...deep) + 1.6), out = [];
    for (let i = 0; i < g.n; i++) {
      const e = ease(front - deep[i]), o = i * 8;
      if (e > 0) out.push(d[o], d[o + 1], d[o + 2], ...[0, 1, 2].map((q) => d[o + q] + (d[o + 3 + q] - d[o + q]) * e), d[o + 6] * (0.35 + 0.65 * e), d[o + 7]);
    }
    const wood = { n: out.length / 8, data: Float32Array.from(out) };
    return { ...dress(wood, front - Math.max(...deep)), wood: wood.n };
  };
  // Leaves on the ends of the last twigs. Where each one points follows from its twig alone, so that a tree drawn again has them
  // where they were, and a stroke that takes one limb does not stir the rest.
  const dress = (g, open = 1) => {
    if (!leaves || open <= 0) return g;
    const d = g.data, out = [], key = (o) => [d[o], d[o + 1], d[o + 2]].map((x) => x.toFixed(3)).join(), bears = new Set();
    for (let i = 0; i < g.n; i++) bears.add(key(i * 8));
    let top = -1e9, low = 1e9;
    for (let i = 0; i < g.n; i++) if (!bears.has(key(i * 8 + 3))) { top = Math.max(top, d[i * 8 + 5]); low = Math.min(low, d[i * 8 + 5]); }
    const unit = (v) => { const l = Math.hypot(...v) || 1; return v.map((x) => x / l); };
    for (let i = 0; i < g.n; i++) {
      const o = i * 8; if (bears.has(key(o + 3))) continue;
      const a = [d[o], d[o + 1], d[o + 2]], way = [0, 1, 2].map((q) => d[o + 3 + q] - a[q]), L = Math.hypot(...way), u = unit(way);
      const p = unit([u[1], -u[0], 0.001]), q = [u[1] * p[2] - u[2] * p[1], u[2] * p[0] - u[0] * p[2], u[0] * p[1] - u[1] * p[0]];
      const turn = 9 * u[0] + 7 * u[1] + 5 * u[2], long = Math.min(0.2, 0.7 * L) * ease(open);
      for (let k = 0; k < 4; k++) {
        const f = turn + k * 2.4, at = 0.45 + 0.18 * k, v = unit([0, 1, 2].map((w) => u[w] + 0.9 * (Math.cos(f) * p[w] + Math.sin(f) * q[w])));
        const from = a.map((x, w) => x + way[w] * at), high = (d[o + 5] - low) / (top - low || 1);
        out.push(...from, ...from.map((x, w) => x + v[w] * long), long * 0.27, -Math.max(0.05, Math.min(1, 0.2 + 0.5 * high + 0.3 * v[2])));
      }
    }
    const data = new Float32Array(g.n * 8 + out.length); data.set(d.subarray(0, g.n * 8)); data.set(out, g.n * 8);
    return { n: data.length / 8, data };
  };
  window.__dress = dress;
  // What every stroke took, laid on the tree where it was, `plain` from 0 to 1. Each stroke leaves the whole tree a little smaller, so
  // what an earlier one took is brought to the size the tree is now, about its foot.
  window.__taken = [];
  window.__with = (g, some, plain) => {
    const foot = g.data.slice(0, 3);
    const parts = [g.data.subarray(0, g.n * 8)];
    for (const t of some) {
      const s = Math.hypot(...[0, 1, 2].map((q) => g.data[3 + q] - foot[q])) / t.trunk, d = Float32Array.from(t.data);
      for (let i = 0; i < d.length; i += 8) {
        for (const e of [0, 3]) for (let q = 0; q < 3; q++) d[i + e + q] = foot[q] + (d[i + e + q] - t.foot[q]) * s;
        d[i + 7] = 2 + plain;
      }
      parts.push(d);
    }
    const data = new Float32Array(parts.reduce((n, p) => n + p.length, 0)); let at = 0;
    for (const p of parts) { data.set(p, at); at += p.length; }
    return { n: data.length / 8, data };
  };
  window.__light = (foot, k, t) => {
    const much = 1 - ease(k * 3.2); if (much <= 0) return;
    const v = document.getElementById('view'), c = v.getContext('2d'), { centre, extent } = window.__fix, { az, el, dist } = window.__cam;
    const f = [-Math.cos(az) * Math.cos(el), -Math.sin(az) * Math.cos(el), -Math.sin(el)], r = [-Math.sin(az), Math.cos(az), 0];
    const u = [r[1] * f[2] - r[2] * f[1], r[2] * f[0] - r[0] * f[2], r[0] * f[1] - r[1] * f[0]];
    const p = foot.map((x, q) => x - centre[q] + f[q] * extent * 2.7 * dist), dot = (a) => a[0] * p[0] + a[1] * p[1] + a[2] * p[2];
    const s = v.height * 0.5 / (dot(f) * Math.tan(0.5)), x = v.width / 2 + dot(r) * s, y = v.height / 2 - dot(u) * s;
    const R = Math.min(v.width, v.height) * 0.075 * much * (1 + 0.06 * Math.sin(t * 5)), h = c.createRadialGradient(x, y, 0, x, y, R);
    h.addColorStop(0, `rgba(255,236,200,${much})`); h.addColorStop(0.16, `rgba(255,205,140,${0.9 * much})`); h.addColorStop(1, 'rgba(255,170,90,0)');
    c.fillStyle = h; c.fillRect(x - R, y - R, 2 * R, 2 * R);
  };
}

(async () => {
  const { browser, page } = await open(file, { width: +width, height: +height, scale: +scale,
    css: ':root{--member:#c49a6c!important;--crit:#ff5a45!important}' }); // the page's brown is too dark on a phone
  fs.mkdirSync(out, { recursive: true });
  await page.evaluate(helpers, leaves);
  const said = [];
  for (let n = 0; n < END * F; n++) {
    const t = n / F, k = unfolded(t);
    const what = gone.some((g) => on(n, g[0])) ? 'discard' : gone.some((g) => on(n, g[1])) ? 'back'
      : gone.some((g) => t > g[0] && t < g[1]) ? 'nothing' : strikes.some((s) => on(n, s)) ? 'strike' : null;
    const s = await page.evaluate(({ what, c, stop, k, t, again }) => {
      window.__fix = c.fix; Object.assign(window.__cam, c.cam);
      const copy = () => { const g = __held(); return { n: g.n, data: Float32Array.from(g.data) }; };
      const pixels = () => document.getElementById('view').toDataURL();
      let same = null, dropped = null, took = null;
      if (stop) document.getElementById('play').click();
      if (what === 'discard') {
        window.__was = copy();
        dropped = __engine().coarsen(); // what the page's button calls; the page would draw it again at once
        window.__left = __engine().detail_bytes();
        window.__show = { n: 0, data: new Float32Array(0) };
      }
      if (what === 'discard' || what === 'nothing') window.__draw();
      else {
        if (what === 'back') { window.__show = __dress(window.__was); window.__draw(); same = { pixels: pixels() }; }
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
          window.__since = 0; took = window.__lost.length / 8;
          // Its leaves go red with it.
          const w = before.data;
          __taken.push({ data: __dress({ n: took, data: Float32Array.from(window.__lost) }).data, foot: Array.from(w.slice(0, 3)), trunk: Math.hypot(w[3] - w[0], w[4] - w[1], w[5] - w[2]) });
        }
        if (window.__lost && window.__since++ < 42) {
          window.__show = __with(__dress(__held()), __taken.slice(-1), Math.min(1, (43 - window.__since) / 14)); window.__draw(); window.__show = null;
        } else if (again > 0) { window.__show = __with(__dress(__held()), __taken, again); window.__draw(); window.__show = null; }
      }
      // The checks above are over: what follows only draws what is held again, part folded.
      let share = what === 'discard' || what === 'nothing' ? 0 : 1;
      if (k < 1) {
        if (share) { const g = __held(); window.__show = __folded(g, k); share = window.__show.wood / g.n; window.__foot = Array.from(g.data.slice(0, 3)); window.__draw(); window.__show = null; }
        window.__light(window.__foot, k, t);
      }
      const r = __read();
      return { mass: r[0], height: r[1], members: r[3], state: r[4], broken: r[6], shed: r[7], what, dropped, same, k, share, leaves: (__dress(__held()).n - __held().n), 
        lost: took, detail: __engine().detail_bytes() };
    }, { what, c: camera(t), stop: n === GROW * F, k, t, again: ease((t - 34.8) / 0.4) * (1 - ease((t - 37) / 0.9)) });
    said.push({ n, t, years: Math.min(n, GROW * F - 1) * 0.1, ...s });
    if (!stills || stills.includes(n)) await page.screenshot({ path: `${out}/${String(n).padStart(5, '0')}.png` });
  }
  fs.writeFileSync(`${out}/said.json`, JSON.stringify(said));
  for (const s of said.filter((s) => (s.what && s.what !== 'nothing') || s.n === GROW * F - 1)) console.log(JSON.stringify(s));
  await browser.close();
})();
