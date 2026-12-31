// The same tree drawn five ways, for the owner to point at.   node videos/styles/styles.js GEOMETRY.json OUTDIR
const { chromium } = require('playwright');
const fs = require('fs');
const [geo, out] = process.argv.slice(2);
fs.mkdirSync(out, { recursive: true });

function paint(G, style, W, H) {
  const cv = document.createElement('canvas'); cv.width = W; cv.height = H; document.body.replaceChildren(cv);
  const c = cv.getContext('2d'); c.lineCap = 'round';
  const seg = (d, hit) => { const o = []; for (let i = 0; i < d.length; i += 8) o.push({ a: d.slice(i, i + 3), b: d.slice(i + 3, i + 6), r: d[i + 6], hit }); return o; };
  const S = [...seg(G.tree, 0), ...seg(G.lost[2], 1)];
  const foot = Math.min(...S.map((s) => Math.min(s.a[2], s.b[2])));
  // A camera at a person's height or a little over, looking slightly up.
  const az = 1.55, el = style.el ?? 0.05, D = 24, f = H * (style.zoom ?? 1.02), mid = [0, 0, foot + 5.2];
  const fw = [-Math.cos(az) * Math.cos(el), -Math.sin(az) * Math.cos(el), -Math.sin(el)], rt = [-Math.sin(az), Math.cos(az), 0];
  const up = [rt[1] * fw[2] - rt[2] * fw[1], rt[2] * fw[0] - rt[0] * fw[2], rt[0] * fw[1] - rt[1] * fw[0]];
  const eye = mid.map((m, k) => m - fw[k] * D), dot = (p, q) => p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
  const P = (p) => { const v = p.map((x, k) => x - eye[k]), z = dot(v, fw); return [W / 2 + dot(v, rt) / z * f, H * 0.47 - dot(v, up) / z * f, z]; };
  for (const s of S) { s.p = P(s.a); s.q = P(s.b); s.z = (s.p[2] + s.q[2]) / 2; s.w = 2 * s.r / s.z * f; }
  S.sort((x, y) => y.z - x.z);
  const line = (p, q, w, col) => { c.strokeStyle = col; c.lineWidth = w; c.beginPath(); c.moveTo(p[0], p[1]); c.lineTo(q[0], q[1]); c.stroke(); };
  const wash = (stops, y0 = 0, y1 = H) => { const g = c.createLinearGradient(0, y0, 0, y1); stops.forEach(([t, k]) => g.addColorStop(t, k)); c.fillStyle = g; c.fillRect(0, y0, W, y1 - y0); };
  const base = P([0, 0, foot]), horizon = style.name === 'dusk' ? base[1] - 8 : H * 0.47 - Math.tan(el) * f; // at dusk, the tree is on a rise and the sky is behind all of it
  const sun = [0.55, 0.35, 0.76];
  const shadow = (col, blur) => { c.save(); c.filter = `blur(${blur}px)`; for (const s of S) { if (s.hit && style.noHitShadow) continue;
    const g = (p) => { const h = p[2] - foot; return P([p[0] - sun[0] / sun[2] * h * -0.9, p[1] - sun[1] / sun[2] * h * 1.2, foot]); };
    line(g(s.a), g(s.b), Math.max(s.w, 1.2), col); } c.restore(); };
  // Bark as round things in a light from the upper left: each piece as three strokes, dark, middle and lit.
  const round = (s, dark, midc, lit) => { const dx = s.q[0] - s.p[0], dy = s.q[1] - s.p[1], l = Math.hypot(dx, dy) || 1, n = [-dy / l, dx / l], k = n[0] * -0.8 + n[1] * -0.6 > 0 ? 1 : -1;
    const o = (t) => [[s.p[0] + n[0] * k * t, s.p[1] + n[1] * k * t], [s.q[0] + n[0] * k * t, s.q[1] + n[1] * k * t]];
    line(s.p, s.q, Math.max(s.w, 0.9), dark); if (s.w > 1.6) { let [a, b] = o(s.w * 0.14); line(a, b, s.w * 0.62, midc); [a, b] = o(s.w * 0.24); line(a, b, s.w * 0.24, lit); } };
  const haze = (z) => Math.max(0, Math.min(1, (z - 18) / 12));
  const blend = (a, b, t) => `rgb(${a.map((v, k) => Math.round(v + (b[k] - v) * t))})`;

  if (style.name === 'now') {
    wash([[0, '#0e141d'], [1, '#161e2a']]);
    for (const s of S) line(s.p, s.q, Math.max(s.w, 0.9), s.hit ? '#ff5a45' : '#a98560');
  }
  if (style.name === 'day') {
    wash([[0, '#6fa9d6'], [0.45, '#b9d7e8'], [1, '#eaf0e8']], 0, horizon);
    wash([[0, '#cdd3b4'], [0.12, '#aab37f'], [1, '#6f7d4b']], horizon, H);
    shadow('rgba(40,52,25,.42)', 2.5);
    for (const s of S) { const t = haze(s.z) * 0.5; if (s.hit) round(s, '#b3261a', '#e0442f', '#ff8064');
      else round(s, blend([66, 48, 36], [150, 170, 180], t), blend([118, 90, 66], [170, 185, 190], t), blend([182, 148, 112], [200, 205, 200], t)); }
  }
  if (style.name === 'dusk') {
    wash([[0, '#1b2450'], [0.4, '#6d3f73'], [0.72, '#e0705a'], [0.92, '#ffc06a'], [1, '#ffe2a0']], 0, horizon);
    const g = c.createRadialGradient(W * 0.66, horizon - 20, 4, W * 0.66, horizon - 20, W * 0.75); g.addColorStop(0, 'rgba(255,240,190,.95)'); g.addColorStop(0.07, 'rgba(255,225,150,.6)'); g.addColorStop(1, 'rgba(255,190,110,0)');
    c.fillStyle = g; c.fillRect(0, 0, W, horizon);
    wash([[0, '#2a1a2b'], [1, '#120c18']], horizon, H);
    for (const s of S) { line(s.p, s.q, Math.max(s.w, 1), s.hit ? '#fff3c4' : '#160e1c'); }
  }
  if (style.name === 'ink') {
    c.fillStyle = '#f7f4ec'; c.fillRect(0, 0, W, H);
    c.strokeStyle = 'rgba(30,30,30,.07)'; c.lineWidth = 1; for (let y = 0; y < H; y += W / 18) line([0, y], [W, y], 1, 'rgba(40,60,90,.07)'); for (let x = 0; x < W; x += W / 18) line([x, 0], [x, H], 1, 'rgba(40,60,90,.07)');
    for (const s of S) { line(s.p, s.q, Math.max(s.w, 0.9), s.hit ? '#d62f1f' : '#23262b'); if (!s.hit && s.w > 5) line(s.p, s.q, s.w - 3, '#f7f4ec'); }
    line([W * 0.12, base[1]], [W * 0.88, base[1]], 2, '#23262b');
    const top = Math.min(...S.map((s) => Math.min(s.p[1], s.q[1]))), x = W * 0.055;
    line([x, base[1]], [x, top], 1.6, '#23262b'); line([x - 7, top], [x + 7, top], 1.6, '#23262b'); line([x - 7, base[1]], [x + 7, base[1]], 1.6, '#23262b');
    c.fillStyle = '#23262b'; c.font = '500 19px Inter'; c.save(); c.translate(x + 22, (top + base[1]) / 2 + 60); c.rotate(-Math.PI / 2); c.fillText('10.4 metres', 0, 0); c.restore();
  }
  if (style.name === 'glow') {
    c.fillStyle = '#030507'; c.fillRect(0, 0, W, H); c.globalCompositeOperation = 'lighter';
    for (const [blur, a] of [[9, 0.5], [0, 0.85]]) { c.save(); if (blur) c.filter = `blur(${blur}px)`; for (const s of S) {
      const t = Math.min(1, Math.log(s.r / 0.004) / Math.log(40)), col = s.hit ? `rgba(255,86,48,${a})` : `rgba(${Math.round(40 + 190 * t)},${Math.round(170 + 50 * t)},${Math.round(225 - 60 * t)},${a * (0.35 + 0.5 * t)})`;
      line(s.p, s.q, Math.max(Math.min(s.w * 0.5, 7), 0.9), col); } c.restore(); }
    c.globalCompositeOperation = 'source-over';
  }
  // The caption in the look's own colours, where a Short's would stand.
  const [ink, edge] = { ink: ['#23262b', '#f7f4ec'], day: ['#ffffff', 'rgba(25,35,20,.75)'] }[style.name] ?? ['#ffffff', 'rgba(0,0,0,.75)'];
  c.font = '600 32px Inter'; c.textAlign = 'center'; c.lineJoin = 'round'; c.lineWidth = 7; c.strokeStyle = edge; c.fillStyle = ink;
  ['Three bolts of lightning.', 'Red is what each one broke off.'].forEach((t, k) => { if (style.name === 'dusk') t = t.replace('Red', 'Bright'); c.strokeText(t, W / 2, H * 0.76 + k * 42); c.fillText(t, W / 2, H * 0.76 + k * 42); });
}

(async () => {
  const b = await chromium.launch(), G = JSON.parse(fs.readFileSync(geo));
  for (const [k, style] of [['A', { name: 'now' }], ['B', { name: 'day', el: 0.12 }], ['C', { name: 'dusk', el: 0.02 }], ['D', { name: 'ink' }], ['E', { name: 'glow' }]].values()) {
    const p = await b.newPage({ viewport: { width: 540, height: 960 }, deviceScaleFactor: 1 });
    p.on('pageerror', (e) => { console.error(k, e.message); process.exitCode = 1; });
    await p.setContent('<style>body{margin:0}canvas{display:block}</style>');
    await p.evaluate(`(${paint})(${JSON.stringify(G)}, ${JSON.stringify(style)}, 540, 960)`);
    await p.screenshot({ path: `${out}/${k}-${style.name}.png` }); await p.close();
  }
  await b.close();
})();
