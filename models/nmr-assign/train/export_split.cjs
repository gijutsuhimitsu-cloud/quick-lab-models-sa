// SPDX-License-Identifier: MIT
// 評価の分け方（exp_joint3.cjs と同じ 1,061 構造）を、生徒の学習の道具（python）に渡すために書き出す（2026-12-02）。
//   node export_split.cjs   →  <作業のフォルダ>/split_eval1061.json
//   作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。入力は make_hfill.cjs の nmrshiftdb2_{train,valid}_hfill.jsonl。
// test：評価の構造と同じ環境の集まり（半径 5 の符号の集まり）を持つ件。学習・幅の校正に使わない。
// rest：それ以外の件と、その構造の印（同じ印の件は、学習／途中の確かめ／幅の校正の同じ側に入れる）。
// paired_test：評価に使う構造ごとの ¹³C と ¹H の件の id（exp の道具が使う先頭の件）。
const fs = require('fs'), path = require('path');
const E = require('../js/envpred.js');
const DATA = process.env.NMR_WORK ? path.resolve(process.env.NMR_WORK) : path.join(__dirname, 'work');
const zOf = s => ({ H: 1, C: 6 })[s] || 99 + s.charCodeAt(0) * 7 + (s.charCodeAt(1) || 0);
const load = n => fs.readFileSync(path.join(DATA, n), 'utf8').trim().split(/\r?\n/).map(l => {
  const r = JSON.parse(l), atoms = r.atoms.map(s => ({ z: zOf(s), nbr: [] }));
  r.bonds.forEach(b => { atoms[b[0]].nbr.push(b[1]); atoms[b[1]].nbr.push(b[0]); });
  return { id: r.id, nucleus: r.nucleus, atoms, skey: r.atoms.join('') + '|' + JSON.stringify(r.bonds) };
});
const all = load('nmrshiftdb2_train_hfill.jsonl').concat(load('nmrshiftdb2_valid_hfill.jsonl'));
const molHash = r => E.hash(E.codes(r.atoms, 5)[5].slice().sort().join(','));
const by = {}; all.forEach(r => (by[r.skey] = by[r.skey] || []).push(r));
const paired = Object.keys(by).sort().filter(k => by[k].some(x => x.nucleus === '13C') && by[k].some(x => x.nucleus === '1H'));
const test = paired.filter((_, i) => i % 5 === 0), testHash = new Set(test.map(k => molHash(by[k][0])));
const out = { made: new Date().toISOString(), test_ids: [], rest: [], paired_test: test.map(k => ({ c: by[k].filter(x => x.nucleus === '13C')[0].id, h: by[k].filter(x => x.nucleus === '1H')[0].id })) };
all.forEach(r => { const h = molHash(r); if (testHash.has(h)) out.test_ids.push(r.id); else out.rest.push([r.id, String(h)]); });
fs.writeFileSync(path.join(DATA, 'split_eval1061.json'), JSON.stringify(out));
console.log('全部 ' + all.length + '、test の側 ' + out.test_ids.length + '、rest ' + out.rest.length + '、評価の構造 ' + test.length);
