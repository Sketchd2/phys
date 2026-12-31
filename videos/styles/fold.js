// Ways of showing a tree let go and drawn again, as clips to choose from.
//     node videos/styles/fold.js GEOMETRY.json BYTES.bin OUTDIR 1|2|3
// The engine does each in one step. What is slowed down here is in its own order: it lays the pieces down trunk first and
// twigs last, every piece after the one it grows from, and that is the order they come in, and the reverse the order they go.
const { chromium } = require('playwright');
const fs = require('fs');
const [geo, bin, out, way] = process.argv.slice(2);
const W = 360, H = 640, F = 30, END = 10;

function setup(G, bytes, way, W, H) {
  const cv = document.createElement('canvas'); cv.width = W; cv.height = H; document.body.replaceChildren(cv);
  const c = cv.getContext('2d'), S = [], tip = new Map(), key = (p) => p.map((x) => x.toFixed(3)).join();
  for (let i = 0; i < G.length; i += 8) { const a = G.slice(i, i + 3), b = G.slice(i + 3, i + 6), up = tip.get(key(a));
    S.push({ a, b, r: G[i + 6], d: up === undefined ? 0 : S[up].d + 1, up }); tip.set(key(b), S.length - 1); }
  const N = S.length, deep = Math.max(...S.map((s) => s.d)) + 1, foot = S[0].a;
  const ease = (x) => { x = Math.max(0, Math.min(1, x)); return x * x * (3 - 2 * x); }, lerp = (p, q, t) => p.map((x, k) => x + (q[k] - x) * t);
  const cols = 28, cw = 11.4, ch = 9.6, x0 = (W - cols * cw) / 2, y0 = 118;
  const cell = (j) => [x0 + (j % cols + 0.5) * cw, y0 + (Math.floor(j / cols) + 0.5) * ch];
  const T = { out: [2.4, way === 2 ? 4.6 : 4.4], back: [6, way === 2 ? 8.2 : 8] };
  window.frame = (t) => {
    // 1 is the whole tree and 0 is nothing drawn.
    const k = t < T.back[0] ? 1 - ease((t - T.out[0]) / (T.out[1] - T.out[0])) : ease((t - T.back[0]) / (T.back[1] - T.back[0]));
    const g = c.createLinearGradient(0, 0, 0, H); g.addColorStop(0, '#0c1119'); g.addColorStop(1, '#161e2a'); c.fillStyle = g; c.fillRect(0, 0, W, H);
    const far = way === 3 ? 1 - ease(t < T.back[0] ? 1 - (t - T.out[0] + 0.3) / 2.6 : (t - T.back[0] + 0.5) / 2.6) : 0;
    const az = 0.75 + 0.05 * t, el = 0.08, D = 26 * (1 + 7 * far), f = H * 1.02, mid = [0, 0, 0.2 - 0.4 * far];
    const fw = [-Math.cos(az) * Math.cos(el), -Math.sin(az) * Math.cos(el), -Math.sin(el)], rt = [-Math.sin(az), Math.cos(az), 0];
    const up = [rt[1] * fw[2] - rt[2] * fw[1], rt[2] * fw[0] - rt[0] * fw[2], rt[0] * fw[1] - rt[1] * fw[0]], eye = mid.map((m, i) => m - fw[i] * D);
    const dot = (p, q) => p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    const P = (p) => { const v = p.map((x, i) => x - eye[i]), z = dot(v, fw); return [W / 2 + dot(v, rt) / z * f, H * 0.4 - dot(v, up) / z * f, z]; };
    c.lineCap = 'round';
    const front = k * (deep + 0.6); let held = 0;
    const draw = (p, q, w, col) => { c.strokeStyle = col; c.lineWidth = w; c.beginPath(); c.moveTo(p[0], p[1]); c.lineTo(q[0], q[1]); c.stroke(); };
    if (way === 2) {
      // The bytes themselves, each lit once the last of the pieces that fold into it is there.
      const n = bytes.length, lit = new Float32Array(n);
      for (let i = 0; i < N; i++) { const s = S[i], u = i / N, m = ease((1 - k) * 1.9 - (1 - u) * 0.9), j = Math.floor(i * n / N); s.m = m; lit[j] = Math.max(lit[j], m > 0.97 ? 1 : 0); if (m < 0.5) held++; }
      c.font = '500 7.6px "DejaVu Sans Mono"'; c.textAlign = 'center'; c.textBaseline = 'middle';
      for (let j = 0; j < n; j++) if (lit[j]) { const [x, y] = cell(j); c.fillStyle = '#e9c79b'; c.fillText(bytes[j].toString(16).padStart(2, '0'), x, y); }
      for (let i = N - 1; i >= 0; i--) { const s = S[i]; if (s.m > 0.97) continue; const p = P(s.a), q = P(s.b), e = cell(Math.floor(i * n / N)), m = s.m;
        const l = Math.hypot(q[0] - p[0], q[1] - p[1]) || 1, h = 1 - m, cx = (p[0] + q[0]) / 2 * h + e[0] * m, cy = (p[1] + q[1]) / 2 * h + e[1] * m, half = [(q[0] - p[0]) / 2 * (h + m * 3 / l), (q[1] - p[1]) / 2 * (h + m * 3 / l)];
        draw([cx - half[0], cy - half[1]], [cx + half[0], cy + half[1]], Math.max(2 * s.r / p[2] * f * h, 0.8), '#c49a6c'); }
    } else {
      // Every piece draws back into the one it grows from, the last first, and what is left is the seed of it.
      const L = [];
      for (const s of S) { const e = ease(front - s.d); if (e <= 0) continue; held++; const p = P(s.a), q = P(lerp(s.a, s.b, e)), on = e < 1; L.push([p, q, Math.max(2 * s.r * (0.35 + 0.65 * e) / p[2] * f, far > 0.3 ? 0.6 : 0.8), on ? '#ffe0b0' : '#c49a6c', p[2]]); }
      L.sort((x, y) => y[4] - x[4]); for (const l of L) draw(...l);
      const seed = 1 - ease(k * 3.2); if (seed > 0) { const p = P(foot), R = 26 * seed * (1 + 0.06 * Math.sin(t * 5)); const h = c.createRadialGradient(p[0], p[1], 0, p[0], p[1], R); h.addColorStop(0, `rgba(255,236,200,${seed})`); h.addColorStop(0.16, `rgba(255,205,140,${0.9 * seed})`); h.addColorStop(1, 'rgba(255,170,90,0)'); c.fillStyle = h; c.fillRect(p[0] - R, p[1] - R, 2 * R, 2 * R); }
    }
    // What is held: the pieces there are at 248 bytes each, or what is kept without them.
    const share = held / N, B = k <= 0.001 ? bytes.length : Math.max(bytes.length, Math.round(share * 4000) * 248);
    c.textAlign = 'center'; c.textBaseline = 'alphabetic'; c.fillStyle = '#e8edf3'; c.font = '600 27px Inter'; c.fillText(B.toLocaleString('en'), W / 2, 62);
    c.fillStyle = '#93a1b1'; c.font = '500 12px Inter'; c.fillText('bytes held', W / 2, 80);
    const words = [[0.2, 2.3, ['Up close, every twig is there.', '4,000 pieces.']], [2.5, 4.3, ['Look away, and the engine', 'lets the detail go.']], [4.5, 5.9, ['It keeps only the recipe:', '932 bytes.']], [6.1, 9.8, ['Look back, and it draws', 'the tree again.']]];
    for (const [a, b, l] of words) { const o = Math.min(1, (t - a) / 0.2, (b - t) / 0.2); if (o <= 0) continue; c.globalAlpha = o; c.fillStyle = '#fff'; c.font = '600 20px Inter'; l.forEach((x, i) => c.fillText(x, W / 2, H * 0.75 + i * 27)); c.globalAlpha = 1; }
  };
}

(async () => {
  const b = await chromium.launch(), p = await b.newPage({ viewport: { width: W, height: H } });
  p.on('pageerror', (e) => { console.error(e.message); process.exitCode = 1; });
  await p.setContent('<style>body{margin:0}canvas{display:block}</style>');
  await p.evaluate(`(${setup})(${JSON.stringify(JSON.parse(fs.readFileSync(geo)).whole)}, ${JSON.stringify([...fs.readFileSync(bin)])}, ${way}, ${W}, ${H})`);
  fs.mkdirSync(`${out}/${way}`, { recursive: true });
  for (let n = 0; n < END * F; n++) { await p.evaluate((t) => frame(t), n / F); await p.screenshot({ path: `${out}/${way}/${String(n).padStart(4, '0')}.png` }); }
  await b.close();
})();
