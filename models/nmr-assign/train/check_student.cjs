// SPDX-License-Identifier: MIT
// js/student.js（ブラウザ用の計算）が、学習側（student_train.py・colab_student.py）の予測と同じ値を出すかの確かめ（2026-12-02）。
//   node check_student.cjs [重みの名前（既定 student_rank_v3）] [学習の名前（既定 s4_192x8d_lit30_e300）]
// 重みは <作業のフォルダ>/models/<名前>.{json,bin}（student_export.py の出力）、無ければ ../weights/ から読む。
// 作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。
// <作業のフォルダ>/student/<学習の名前>/pred.jsonl の全部の件（評価・途中の確かめ・校正）について、同じ構造を JS で予測して、原子ごとの差の最大を出す。時間も測る。
const fs = require('fs'), path = require('path');
const S = require('../js/student.js');
const NAME = process.argv[2] || 'student_rank_v3', RUN = process.argv[3] || 's4_192x8d_lit30_e300';
const DATA = process.env.NMR_WORK ? path.resolve(process.env.NMR_WORK) : path.join(__dirname, 'work');
const M = [path.join(DATA, 'models'), path.join(__dirname, '../weights')].find(d => fs.existsSync(path.join(d, NAME + '.json')));
if (!M) { console.log('重みが見つからない：' + NAME + '（<作業のフォルダ>/models と ../weights を見た）'); process.exit(1); }
console.log('重み ' + path.join(M, NAME) + '.{json,bin}、学習の予測 ' + path.join(DATA, 'student', RUN, 'pred.jsonl'));
const model = S.load(JSON.parse(fs.readFileSync(path.join(M, NAME + '.json'), 'utf8')), fs.readFileSync(path.join(M, NAME + '.bin')));
const table = {};
['nmrshiftdb2_train_hfill.jsonl', 'nmrshiftdb2_valid_hfill.jsonl'].forEach(f => fs.readFileSync(path.join(DATA, f), 'utf8').trim().split(/\r?\n/).forEach(l => { const r = JSON.parse(l); table[r.id] = r; }));
let n = 0, atoms = 0, worst = 0, sum = 0, ms = [], bad = [];
fs.readFileSync(path.join(DATA, 'student', RUN, 'pred.jsonl'), 'utf8').trim().split(/\r?\n/).forEach(l => {
  const o = JSON.parse(l), r = table[o.id], t0 = process.hrtime.bigint();
  const p = S.predict(model, r.atoms, r.bonds);
  ms.push(Number(process.hrtime.bigint() - t0) / 1e6);
  const el = o.nucleus === '13C' ? 'C' : 'H';
  let cnt = 0;
  r.atoms.forEach((a, i) => { if (a !== el) return; cnt++; const want = o.pred[i]; if (want === undefined) { bad.push(o.id + ':' + i); return; } const d = Math.abs(p.ppm[i] - want); sum += d; atoms++; if (d > worst) worst = d; });
  if (cnt !== Object.keys(o.pred).length) bad.push(o.id + ' 原子の数');
  n++;
});
ms.sort((a, b) => a - b);
console.log('件 ' + n + '、原子 ' + atoms + '、差の最大 ' + worst.toExponential(2) + ' ppm、平均 ' + (sum / atoms).toExponential(2) + ' ppm、食い違い ' + bad.length + (bad.length ? ' ' + bad.slice(0, 3).join(' ') : ''));
console.log('1 分子の予測の時間：中央 ' + ms[ms.length >> 1].toFixed(2) + ' ms、95 % 点 ' + ms[Math.floor(ms.length * 0.95)].toFixed(2) + ' ms、最大 ' + ms[ms.length - 1].toFixed(1) + ' ms');
process.exit(worst < 2e-3 && !bad.length ? 0 : 1);
