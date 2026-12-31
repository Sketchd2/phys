// One moment of the tree film as numbers, for trying ways of drawing it: the tree after its three strikes, and what each
// one took.   node videos/styles/geometry.js PAGE OUT.json
const { open } = require('../page.js');
(async () => {
  const [page_, out] = process.argv.slice(2);
  const { browser, page } = await open(page_, { width: 64, height: 64 });
  const g = await page.evaluate(() => {
    const copy = () => Array.from(__held().data);
    for (let n = 0; n < 300; n++) __tick(1000 / 30);
    document.getElementById('play').click(); __tick(33);
    const r = [copy()];
    for (let k = 0; k < 3; k++) { document.getElementById('strike').click(); __tick(33); r.push(copy()); }
    const way = (d, i) => [0, 1, 2].map((k) => d[i * 8 + 3 + k] - d[i * 8 + k]);
    const lost = (a, b) => { const o = []; let j = 0; for (let i = 0; i < a.length / 8; i++) { const u = way(a, i), v = j < b.length / 8 ? way(b, j) : [9, 9, 9];
      if (Math.hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]) < 0.02 * Math.hypot(...u)) j++; else o.push(...a.slice(i * 8, i * 8 + 8)); } return o; };
    return { whole: r[0], tree: r[3], lost: [lost(r[0], r[1]), lost(r[1], r[2]), lost(r[2], r[3])] };
  });
  require('fs').writeFileSync(out, JSON.stringify(g));
  console.log(g.whole.length / 8, g.tree.length / 8, g.lost.map((l) => l.length / 8));
  await browser.close();
})();
