// SPDX-License-Identifier: MIT
// いちばん短い使い方（Node 18 以上）: node examples/node_example.cjs [SMILES] ["13C の信号"] ["1H の信号"] ["HSQC"]
// 既定は酢酸エチル。信号の値は Gottlieb ほか J. Org. Chem. 1997, 62, 7512（CDCl3）。
'use strict';
const path = require('path');
const RD = path.resolve(__dirname, '..', '..', '..', 'vendor', 'rdkit');

(async () => {
  const RDKit = await require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) });
  const M = require('../js/nmr_assign.js').loadNode();
  const smiles = process.argv[2] || 'CCOC(C)=O';
  const peaks = { c13: process.argv[3] ?? '171.36, 60.49, 21.04, 14.19', h1: process.argv[4] ?? '4.12 (q, 2H), 2.05 (s, 3H), 1.26 (t, 3H)', hsqc: process.argv[5] || '' };

  // 1) 予測だけ
  const p = M.predict(RDKit, smiles);
  console.log(p.smiles, '/ 予測器', M.predictor, p.unknownSymbols.length ? '/ 基準の予測器も使った元素 ' + p.unknownSymbols.join('・') : '');
  console.log('組\t核\t種類\t原子\t予測 ppm\t幅');
  for (const g of p.groups) console.log([g.id, g.nucleus, g.kind || '', g.atoms.join(','), g.pred.toFixed(2), '±' + g.scale.toFixed(2)].join('\t'));

  // 2) 帰属の案
  const r = M.assign(RDKit, smiles, peaks);
  for (const n of r.notes) console.log('注意:', n);
  for (const b of r.blocks) {
    console.log('\n[' + b.title + ']');
    for (const s of b.solutions.slice(0, 3)) {
      console.log(s.rank + ' 位  点 ' + s.cost.toFixed(2) + '  ' + Object.entries(s.a).map(([g, ids]) => g + '→' + (ids.length ? ids.join('+') : '観測されない')).join('  '));
    }
    console.log('有力（余裕 ' + M.DEFAULTS.markT + ' 以上）:', Object.keys(b.marks).join(' ') || 'なし');
  }
})();
