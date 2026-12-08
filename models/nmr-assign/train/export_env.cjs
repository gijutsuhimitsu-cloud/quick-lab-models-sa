// SPDX-License-Identifier: MIT
// 基準の予測器（lib/envpred.js）の表を、ブラウザ用に書き出す（2026-12-02）。
//   node export_env.cjs [名前（既定 env_base_v1）] [深い半径で残す最小の件数（既定 1。weights/env_base_v1.json は 2）]   →  <作業のフォルダ>/models/<名前>.json
//   作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。
// 学習と校正の件は、評価の道具（exp_joint3.cjs）と同じ：評価の 1,061 構造と同じ原子の並びの件を除いた残りを 9：1。
// 画面では、生徒（js/student.js）が扱えない元素（Br・I・Si・B など）の近くの原子にだけ使う。
// 軽くするため、半径 3 以上の符号は、件数が MINN 未満なら捨てる（浅い半径へ下がるだけで、値は出る）。
const fs = require('fs'), path = require('path'), crypto = require('crypto');
const E = require('../js/envpred.js');
const NAME = process.argv[2] || 'env_base_v1', MINN = +process.argv[3] || 1;
const DATA = process.env.NMR_WORK ? path.resolve(process.env.NMR_WORK) : path.join(__dirname, 'work'), OUT = path.join(DATA, 'models');
const zOf = s => ({ H: 1, C: 6 })[s] || 99 + s.charCodeAt(0) * 7 + (s.charCodeAt(1) || 0);   // 評価の道具と同じ番号（H・C のほかは元素ごとに違えばよい）
const load = n => fs.readFileSync(path.join(DATA, n), 'utf8').trim().split(/\r?\n/).map(l => {
  const r = JSON.parse(l), atoms = r.atoms.map(s => ({ z: zOf(s), nbr: [] }));
  r.bonds.forEach(b => { atoms[b[0]].nbr.push(b[1]); atoms[b[1]].nbr.push(b[0]); });
  return { id: r.id, nucleus: r.nucleus, atoms, shifts: r.shifts, skey: r.atoms.join('') + '|' + JSON.stringify(r.bonds) };
});
const all = load('nmrshiftdb2_train_hfill.jsonl').concat(load('nmrshiftdb2_valid_hfill.jsonl'));
const molHash = r => E.hash(E.codes(r.atoms, 5)[5].slice().sort().join(','));
const by = {}; all.forEach(r => (by[r.skey] = by[r.skey] || []).push(r));
const paired = Object.keys(by).sort().filter(k => by[k].some(x => x.nucleus === '13C') && by[k].some(x => x.nucleus === '1H'));
const test = paired.filter((_, i) => i % 5 === 0), testHash = new Set(test.map(k => molHash(by[k][0])));
const rest = all.filter(r => !testHash.has(molHash(r)));
const model = E.train(rest.filter((_, i) => i % 10 !== 0)); E.calibrate(model, rest.filter((_, i) => i % 10 === 0));
let kept = 0, dropped = 0;
Object.keys(model.table).forEach(n => model.table[n].forEach((t, r) => Object.keys(t).forEach(c => { if (r >= 3 && t[c][1] < MINN) { delete t[c]; dropped++; } else kept++; })));
if (MINN > 1) E.calibrate(model, rest.filter((_, i) => i % 10 === 0));   // 捨てた後の表で、幅を測り直す
model.name = NAME; model.lineage = 'sa'; model.zOf = 'H=1, C=6, ほか = 99 + 1 文字目の符号 × 7 + 2 文字目の符号';
model.trained = { records: rest.length, train: rest.filter((_, i) => i % 10 !== 0).length, calib: rest.filter((_, i) => i % 10 === 0).length, minN: MINN, date: '2026-12-02' };
const text = JSON.stringify(model);
fs.mkdirSync(OUT, { recursive: true });
fs.writeFileSync(path.join(OUT, NAME + '.json'), text);
console.log(NAME + '：符号 ' + kept + '（捨てた ' + dropped + '）、' + (Buffer.byteLength(text) / 1e6).toFixed(2) + ' MB、sha256 ' + crypto.createHash('sha256').update(text).digest('hex').slice(0, 16));
