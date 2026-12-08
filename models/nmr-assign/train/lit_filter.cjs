// SPDX-License-Identifier: MIT
// ShiftDB-Lit の教師つきの件（lit_teacher_build.py の出力）から、評価の 1,061 構造と同じ環境の集まりを持つ件を外す（2026-12-08）。
//   node lit_filter.cjs <lit_C.jsonl> [<lit_H.jsonl> …]   →  <作業のフォルダ>/lit_keep_ids.json
//   作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。split_eval1061.json と *_hfill.jsonl を読む。
// 環境の印は export_split.cjs と同じ（半径 5 の符号の集まりのハッシュ）。同じ印の件は、評価の構造と生徒から見て同じ入力になるので学習に使わない。
// あわせて、NMRShiftDB2 の学習・確かめ・校正の側（rest）と同じ印の件も数える（外さない。数だけ記録）。
const fs = require('fs'), path = require('path');
const E = require('../js/envpred.js');
const DATA = process.env.NMR_WORK ? path.resolve(process.env.NMR_WORK) : path.join(__dirname, 'work');
const zOf = s => ({ H: 1, C: 6 })[s] || 99 + s.charCodeAt(0) * 7 + (s.charCodeAt(1) || 0);
const toRec = r => { const atoms = r.atoms.map(s => ({ z: zOf(s), nbr: [] })); r.bonds.forEach(b => { atoms[b[0]].nbr.push(b[1]); atoms[b[1]].nbr.push(b[0]); }); return atoms; };
const molHash = atoms => String(E.hash(E.codes(atoms, 5)[5].slice().sort().join(',')));
const split = JSON.parse(fs.readFileSync(path.join(DATA, 'split_eval1061.json'), 'utf8'));
// 評価の側の印：test_ids の件の印を、元の表から作り直す
const testIds = new Set(split.test_ids), testHash = new Set(), restHash = new Set(split.rest.map(x => x[1]));
for (const n of ['nmrshiftdb2_train_hfill.jsonl', 'nmrshiftdb2_valid_hfill.jsonl']) {
  for (const l of fs.readFileSync(path.join(DATA, n), 'utf8').split(/\r?\n/)) {
    if (!l) continue; const r = JSON.parse(l);
    if (testIds.has(r.id)) testHash.add(molHash(toRec(r)));
  }
}
const keep = [], stat = {};
for (const f of process.argv.slice(2)) {
  const s = stat[path.basename(f)] = { all: 0, drop_test: 0, same_as_rest: 0, keep: 0 };
  for (const l of fs.readFileSync(f, 'utf8').split(/\r?\n/)) {
    if (!l) continue; const r = JSON.parse(l); s.all++;
    const h = molHash(toRec(r));
    if (testHash.has(h)) { s.drop_test++; continue; }
    if (restHash.has(h)) s.same_as_rest++;
    keep.push(r.id); s.keep++;
  }
}
fs.writeFileSync(path.join(DATA, 'lit_keep_ids.json'), JSON.stringify({ made: new Date().toISOString(), test_hashes: testHash.size, stat, keep }));
console.log('評価の側の印 ' + testHash.size + '、' + JSON.stringify(stat));
