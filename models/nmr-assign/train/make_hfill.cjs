// SPDX-License-Identifier: MIT
// ¹H の評価の表の作り直し（2026-12-01 夜）。
//   node make_hfill.cjs   → <作業のフォルダ>/nmrshiftdb2_{train,valid}_hfill.jsonl と集計
//   作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。入力は convert_nmrnetpp_sa.py の nmrshiftdb2_{train,valid}.jsonl。
//
// 加工版（NMRNet++ の配布物）の ¹H は、元の nmrshiftdb2 で「炭素に付けた値」を、その炭素の H の 1 つだけに載せている。
// 例：CH₃ に値が 1 つ → 3 つの H のうち 1 つにだけ値（2,819 か所、valid）。CH₂ に値が 1 つ → 2 つの H のうち 1 つ（2,913 か所）。
// これまでの評価は「値のある H の数」を信号の積分にしていたので、CH₃ の信号の積分が 1H になり、積分の点で正しい案が罰を受けていた。
// 直し方（値を作らない範囲だけ）：
//   ① 炭素ごと：その炭素の H に付いた値が 1 種類なら、その炭素の H 全部に同じ値を付ける（2 種類なら、そのまま＝ジアステレオトピックの CH₂ など）。
//   ② 等価な組ごと（結合のつながりだけで決めた組）：組の中で値が 1 種類なら、組の H 全部に同じ値を付ける（対称な CH₃ の片方だけ登録、など）。
//      2 種類以上なら、そのまま（値の無い H は「値なし」のまま）。
// ¹³C の件はそのまま写す。付けた H の数は件ごとに filled に残す。
const fs = require('fs'), path = require('path');
const G = require('../js/molgroups.js');
const DATA = process.env.NMR_WORK ? path.resolve(process.env.NMR_WORK) : path.join(__dirname, 'work');
const st = { rec1H: 0, carbonFill: 0, groupFill: 0, atomsFilled: 0, recChanged: 0, partialLeft: 0, groupsWithValue: 0 };
for (const split of ['train', 'valid']) {
  const out = [];
  for (const line of fs.readFileSync(path.join(DATA, `nmrshiftdb2_${split}.jsonl`), 'utf8').trim().split(/\r?\n/)) {
    const r = JSON.parse(line);
    if (r.nucleus !== '1H') { out.push(line); continue; }
    st.rec1H++;
    const nb = r.atoms.map(() => []);
    r.bonds.forEach(([a, b]) => { nb[a].push(b); nb[b].push(a); });
    const sh = {}; Object.keys(r.shifts).forEach(k => sh[Number(k)] = r.shifts[k]);
    let filled = 0;
    // ① 炭素（重原子）ごと
    r.atoms.forEach((el, i) => {
      if (el === 'H') return;
      const hs = nb[i].filter(j => r.atoms[j] === 'H'); if (hs.length < 2) return;
      const vals = [...new Set(hs.filter(j => sh[j] !== undefined).map(j => sh[j].toFixed(4)))];
      if (vals.length !== 1) return;
      const v = Number(vals[0]); let n = 0;
      hs.forEach(j => { if (sh[j] === undefined) { sh[j] = v; n++; } });
      if (n) { st.carbonFill++; filled += n; }
    });
    // ② 等価な組ごと
    const mol = G.analyzeGraph(r.atoms, r.bonds);
    mol.groups.filter(g => g.nucleus === '1H').forEach(g => {
      const ids = g.atoms.map(a => a - 1), lab = ids.filter(j => sh[j] !== undefined);
      if (!lab.length) return;
      st.groupsWithValue++;
      const vals = [...new Set(lab.map(j => sh[j].toFixed(4)))];
      if (vals.length === 1) {
        let n = 0; ids.forEach(j => { if (sh[j] === undefined) { sh[j] = Number(vals[0]); n++; } });
        if (n) { st.groupFill++; filled += n; }
      } else if (lab.length < ids.length) st.partialLeft++;
    });
    if (filled) st.recChanged++;
    st.atomsFilled += filled;
    const shifts = {}; Object.keys(sh).map(Number).sort((a, b) => a - b).forEach(k => shifts[k] = sh[k]);
    out.push(JSON.stringify(Object.assign({}, r, { shifts, filled })));
  }
  fs.writeFileSync(path.join(DATA, `nmrshiftdb2_${split}_hfill.jsonl`), out.join('\n') + '\n');
}
console.log('¹H の件 ' + st.rec1H + '（値を足した件 ' + st.recChanged + '）／炭素ごとに足した所 ' + st.carbonFill + '／組ごとに足した所 ' + st.groupFill + '／足した H ' + st.atomsFilled);
console.log('値のある ¹H の組 ' + st.groupsWithValue + '、そのうち値が 2 種類以上で値の無い H が残る組 ' + st.partialLeft);
