// SPDX-License-Identifier: MIT
// js/student.js のテスト。node tests/test_student.cjs
// 特徴の表の決まりと、学習側（python）の予測との一致（tests/student_check_cases.json の件。全部の件での確かめは train/check_student.cjs）。
const fs = require('fs'), path = require('path');
const S = require('../js/student.js');
let fail = 0;
const ok = (name, cond, info) => { if (!cond) fail++; console.log((cond ? 'ok   ' : 'NG   ') + name + (cond ? '' : '  ' + (info || ''))); };
const M = path.join(__dirname, '../weights');
const man = JSON.parse(fs.readFileSync(path.join(M, 'student_rank_v3.json'), 'utf8')), model = S.load(man, fs.readFileSync(path.join(M, 'student_rank_v3.bin')));
ok('重みの数が目次と合う', Object.keys(model.W).reduce((a, k) => a + model.W[k].length, 0) === man.params);

// 酢酸エチル CH3–C(=O)–O–CH2–CH3（結合次数は使わない）。原子：0 C、1 C、2 O（カルボニル）、3 O、4 C、5 C、6–8 H（C0）、9–10 H（C4）、11–13 H（C5）
const sym = ['C', 'C', 'O', 'O', 'C', 'C', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H'];
const bonds = [[0, 1], [1, 2], [1, 3], [3, 4], [4, 5], [0, 6], [0, 7], [0, 8], [4, 9], [4, 10], [5, 11], [5, 12], [5, 13]];
const ft = S.features(model, sym, bonds), row = i => Array.from(ft.x.subarray(i * S.F, (i + 1) * S.F));
const one = (r, from, len) => r.slice(from, from + len).indexOf(1);
ok('特徴：元素（C は 1 番目、O は 2 番目、H は 0 番目）', one(row(0), 0, 8) === 1 && one(row(2), 0, 8) === 2 && one(row(6), 0, 8) === 0);
ok('特徴：結合の数・付いた H の数・重い隣の数（メチルの C：4・3・1）', one(row(0), 8, 6) === 4 && one(row(0), 14, 5) === 3 && one(row(0), 19, 5) === 1, JSON.stringify(row(0)));
ok('特徴：カルボニルの C は結合 3 本・隣の O が 2 つ', one(row(1), 8, 6) === 3 && Math.abs(row(1)[35] - 2 / 3) < 1e-6);
ok('特徴：環でない原子は環の印が 0', row(1)[24] === 0 && row(1).slice(25, 31).every(v => v === 0) && one(row(1), 31, 4) === 0);
// ベンゼン：6 員環
const bz = { sym: ['C', 'C', 'C', 'C', 'C', 'C', 'H', 'H', 'H', 'H', 'H', 'H'], bonds: [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0], [0, 6], [1, 7], [2, 8], [3, 9], [4, 10], [5, 11]] };
const fb = S.features(model, bz.sym, bz.bonds), rb = Array.from(fb.x.subarray(0, S.F));
ok('特徴：ベンゼンの C は 6 員環・環の結合 2 本', rb[24] === 1 && one(rb, 25, 6) === 3 && one(rb, 31, 4) === 1, JSON.stringify(rb.slice(24, 35)));
const pb = S.predict(model, bz.sym, bz.bonds);
ok('ベンゼン：6 つの C・6 つの H がそれぞれ同じ値で、芳香族の範囲（¹³C 120〜135、¹H 6.8〜7.8）', pb.ppm.slice(0, 6).every(v => Math.abs(v - pb.ppm[0]) < 1e-3 && v > 120 && v < 135) && pb.ppm.slice(6).every(v => Math.abs(v - pb.ppm[6]) < 1e-4 && v > 6.8 && v < 7.8), pb.ppm.map(v => v.toFixed(2)).join(' '));
const pe = S.predict(model, sym, bonds);
ok('酢酸エチル：カルボニルの C が 165〜178、OCH₂ の C が 55〜66、OCH₂ の H が 3.8〜4.4', pe.ppm[1] > 165 && pe.ppm[1] < 178 && pe.ppm[4] > 55 && pe.ppm[4] < 66 && pe.ppm[9] > 3.8 && pe.ppm[9] < 4.4, pe.ppm.map(v => v == null ? '-' : v.toFixed(2)).join(' '));
ok('O には予測を出さない。種類の印（C に付く H は hC）と幅が付く', pe.ppm[2] === null && pe.cls[0] === 'c' && pe.cls[6] === 'hC' && pe.scale[0] === man.scale.c && pe.scale[6] === man.scale.hC);
const pu = S.predict(model, ['C', 'Br', 'H', 'H', 'H'], [[0, 1], [0, 2], [0, 3], [0, 4]]);
ok('扱えない元素（Br）は unknown に番号を返す', pu.unknown.length === 1 && pu.unknown[0] === 1);
const pw = S.predict(model, ['O', 'H', 'H'], [[0, 1], [0, 2]]);
ok('C に付かない H は hX', pw.cls[1] === 'hX' && pw.scale[1] === man.scale.hX);
// 学習側の予測との一致
const cases = JSON.parse(fs.readFileSync(path.join(__dirname, 'student_check_cases.json'), 'utf8'));
let worst = 0; cases.forEach(c => { const p = S.predict(model, c.atoms, c.bonds); Object.keys(c.pred).forEach(i => { worst = Math.max(worst, Math.abs(p.ppm[+i] - c.pred[i])); }); });
ok('学習側（python）の予測と一致（' + cases.length + ' 件、差の最大 ' + worst.toExponential(2) + ' ppm）', worst < 2e-3);
console.log(fail ? '\n失敗 ' + fail + ' 件' : '\n全部合った');
process.exit(fail ? 1 : 0);
