// SPDX-License-Identifier: MIT
// 構造 → 原子の組 の検算。期待値は、構造の対称性から手で数えた組の数と H の数（予測値・実測値は使っていない）。
// 使い方：node tests/test_molgroups.cjs [RDKit_minimal.js のあるフォルダ]
const path = require('path');
const G = require('../js/molgroups.js');
const dir = process.argv[2] || path.join(__dirname, '../../../vendor/rdkit');
let fail = 0;
const eq = (name, got, want) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) fail++; console.log((ok ? 'ok   ' : 'NG   ') + name + (ok ? '' : '  got=' + JSON.stringify(got) + '  want=' + JSON.stringify(want))); };

require(path.join(dir, 'RDKit_minimal.js'))({ locateFile: f => path.join(dir, f) }).then(R => {
  const an = s => G.analyze(R, s);
  const C = r => r.groups.filter(g => g.nucleus === '13C');
  const H = r => r.groups.filter(g => g.nucleus === '1H');
  const counts = gs => gs.map(g => g.count);
  const find = (r, id) => r.groups.filter(g => g.id === id)[0];

  // 酢酸エチル CCOC(C)=O：C 4 組、H 3 組（3・2・3）。CH3（エチル）は t、CH2 は q、アセチルの CH3 は s
  let r = an('CCOC(C)=O');
  eq('酢酸エチル C の組', counts(C(r)), [1, 1, 1, 1]);
  eq('酢酸エチル H の組', counts(H(r)), [3, 2, 3]);
  eq('酢酸エチル 多重度', H(r).map(g => g.mult), ['t', 'q', 's']);
  eq('酢酸エチル CH2 は分かれうる', find(r, 'H2').splitShares, [1, 1]);
  eq('酢酸エチル CH3 は分かれない', find(r, 'H1').splitShares, null);
  eq('酢酸エチル C の H 数', C(r).map(g => g.nH), [3, 2, 0, 3]);
  eq('原子の番号は入力の並び', C(r).map(g => g.atoms[0]), [1, 2, 4, 5]);

  // トルエン Cc1ccccc1：C 5 組（CH3・ipso・o×2・m×2・p）、H 4 組（3・2・2・1）
  r = an('Cc1ccccc1');
  eq('トルエン C の組', counts(C(r)), [1, 1, 2, 2, 1]);
  eq('トルエン H の組', counts(H(r)), [3, 2, 2, 1]);
  eq('トルエン オルトの C は分かれない', find(r, 'C3').splitShares, null);

  // p-キシレン：C 3 組（CH3×2・ipso×2・CH×4）、H 2 組（6・4）
  r = an('Cc1ccc(C)cc1');
  eq('p-キシレン C の組', counts(C(r)), [2, 2, 4]);
  eq('p-キシレン H の組', counts(H(r)), [6, 4]);

  // 2-プロパノール CC(C)O：CH3 は 2 個で 1 組（分かれうる）、CH は七重線、OH は交換する H
  r = an('CC(C)O');
  eq('2-プロパノール C の組', counts(C(r)), [2, 1]);
  eq('2-プロパノール CH3 の C は分かれうる', find(r, 'C1').splitShares, [1, 1]);
  eq('2-プロパノール H の組', counts(H(r)), [6, 1, 1]);
  eq('2-プロパノール CH3 の H は分かれうる（3＋3）', find(r, 'H1').splitShares, [3, 3]);
  eq('2-プロパノール 多重度', H(r).map(g => g.mult), ['d', 'sept', 'br']);
  eq('2-プロパノール OH', H(r)[2].exchangeable, true);

  // イブプロフェン：C 13 個が 10 組、H は COOH を含めて 8 組
  r = an('CC(C)Cc1ccc(cc1)C(C)C(=O)O');
  eq('イブプロフェン C の組の数', C(r).length, 10);
  eq('イブプロフェン C の総数', counts(C(r)).reduce((a, b) => a + b, 0), 13);
  eq('イブプロフェン H の組', counts(H(r)), [6, 1, 2, 2, 2, 1, 3, 1]);
  eq('イブプロフェン H の総数', counts(H(r)).reduce((a, b) => a + b, 0), 18);

  // ベンゼン・シクロヘキサン：1 組ずつ。シクロヘキサンの H は 6＋6 に分かれうる
  r = an('c1ccccc1');
  eq('ベンゼン', [counts(C(r)), counts(H(r))], [[6], [6]]);
  r = an('C1CCCCC1');
  eq('シクロヘキサン', [counts(C(r)), counts(H(r)), H(r)[0].splitShares], [[6], [12], [6, 6]]);

  // tert-ブチルメチルエーテル：CH3×3 は 1 組で、分かれない
  r = an('COC(C)(C)C');
  eq('MTBE C の組', counts(C(r)), [1, 1, 3]);
  eq('MTBE tBu の C は分かれない', find(r, 'C4').splitShares, null);
  eq('MTBE H の組', counts(H(r)), [3, 9]);

  // molfile でも読める（番号は molfile の並び）
  const m0 = R.get_mol('OCC'), mb = m0.get_molblock(); m0.delete();
  r = an(mb);
  eq('シクロヘキサン C は分かれない', C(an('C1CCCCC1'))[0].splitShares, null);
  eq('2-メチル-2-ブテン gem-ジメチルは分かれうる', find(an('CC=C(C)C'), 'C4').splitShares, [1, 1]);
  eq('molfile（エタノール、O が 1 番）', C(r).map(g => g.id), ['C2', 'C3']);

  console.log(fail ? '\n失敗 ' + fail + ' 件' : '\n全部合った');
  process.exit(fail ? 1 : 0);
}).catch(e => { console.log('エラー', e); process.exit(2); });
