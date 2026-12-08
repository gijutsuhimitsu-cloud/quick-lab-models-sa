// SPDX-License-Identifier: MIT
// 呼び出し口（js/nmr_assign.js）のテスト：SMILES・MOL を読む、予測、1D・HSQC の帰属、扱えない元素での基準の予測器。node tests/test_entry.cjs
// 酢酸エチルの値は Gottlieb ほか J. Org. Chem. 1997, 62, 7512（CDCl₃）。1-ブロモブタンの値は判定に使わない（形だけ見る）。
'use strict';
const path = require('path');
const RD = path.resolve(__dirname, '..', '..', '..', 'vendor', 'rdkit');
const NA = require('../js/nmr_assign.js');
let fail = 0;
const ok = (name, cond, info) => { if (!cond) fail++; console.log((cond ? 'ok   ' : 'NG   ') + name + (cond ? '' : '  ' + (info === undefined ? '' : typeof info === 'string' ? info : JSON.stringify(info)))); };

(async () => {
  const R = await require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) });
  const M = NA.loadNode();
  const ea = { c13: '13C NMR (100 MHz, CDCl3) δ 171.36, 60.49, 21.04, 14.19', h1: '4.12 (q, J = 7.1 Hz, 2H), 2.05 (s, 3H), 1.26 (t, J = 7.1 Hz, 3H)' };
  const truth = { C1: ['C14.19'], C2: ['C60.49'], C4: ['C171.36'], C5: ['C21.04'], H1: ['H1.26'], H2: ['H4.12'], H5: ['H2.05'] };

  const p = M.predict(R, 'CCOC(C)=O');
  ok('予測：酢酸エチルは 7 組（C 4・H 3）、全部が生徒', p.groups.length === 7 && p.groups.every(g => g.by === 'student' && isFinite(g.pred) && g.scale > 0) && !p.needEnv, p.groups.map(g => [g.id, g.by]));

  let r = M.assign(R, 'CCOC(C)=O', ea);
  const top = Object.assign({}, ...r.blocks.map(b => b.solutions[0].a));
  ok('1D：¹³C と ¹H の 2 つの問題で、1 位が正しい帰属', r.blocks.map(b => b.id).join() === '13C,1H' && JSON.stringify(top) === JSON.stringify(Object.assign({}, ...['C1', 'C2', 'C4', 'C5', 'H1', 'H2', 'H5'].map(k => ({ [k]: truth[k] })))), top);
  ok('1D：全部の組が有力の印を持つ', r.blocks.every(b => Object.keys(b.marks).length === Object.keys(b.solutions[0].a).length), r.blocks.map(b => b.marks));

  r = M.assign(R, 'CCOC(C)=O', Object.assign({ hsqc: '60.49 4.12\n21.04 2.05\n14.19 1.26' }, ea));
  ok('HSQC：1 つの問題にまとまり、1 位が正しい帰属', r.blocks.length === 1 && r.blocks[0].id === 'joint' && Object.keys(truth).every(k => r.blocks[0].solutions[0].a[k].join() === truth[k].join()), r.blocks[0] && r.blocks[0].solutions[0].a);

  const u = { fixed: { C1: ['C21.04'] } };
  r = M.assign(R, 'CCOC(C)=O', { c13: ea.c13 }, { user: u, margins: false });
  ok('固定：利用者の固定が効く（余裕は計算しない）', r.blocks[0].solutions.every(s => s.a.C1.join() === 'C21.04') && r.blocks[0].margin === null);

  const mb = R.get_mol('CCOC(C)=O'), molblock = mb.get_molblock(); mb.delete();
  ok('MOL の中身も読める（SMILES と同じ組）', JSON.stringify(M.predict(R, molblock).groups.map(g => g.id)) === JSON.stringify(p.groups.map(g => g.id)));

  const pb = M.predict(R, 'BrCCCCCCCCC');
  const by = id => pb.groups.filter(g => g.id === id)[0].by;
  ok('扱えない元素（Br）：近くは基準の予測器、遠くは生徒', pb.unknownSymbols.join() === 'Br' && !pb.needEnv && by('C2') === 'env' && by('C10') === 'student', pb.groups.map(g => [g.id, g.by]));

  let threw = 0;
  for (const bad of ['', 'not a smiles', 'O', '*CC']) { try { M.predict(R, bad); } catch (e) { threw++; } }
  ok('読めない構造・炭素の無い構造・略号は Error', threw === 4, threw);

  console.log(fail ? '\n失敗 ' + fail + ' 件' : '\n全部合った');
  process.exit(fail ? 1 : 0);
})();
