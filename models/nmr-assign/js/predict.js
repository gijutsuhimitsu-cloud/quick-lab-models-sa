// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：構造 → 原子の組ごとの予測値と幅。予測器の切り替えと、組の値の作りをここ 1 か所にまとめる（2026-12-02）。
// ブラウザでは window.NMRPredict（先に NMRStudent・NMREnv を読む）、node では require。
//
// 決まり：
//   ・既定の予測器は生徒（lib/student.js）。原子ごとの値と、種類（¹³C／C に付く ¹H／それ以外の ¹H）ごとの幅。
//   ・生徒が扱えない元素（Br・I・Si・B など。学習の表に無い）がある時は、その原子から結合 6 本以内の原子だけ、基準の予測器（lib/envpred.js）の値と幅に替える。
//     6 本は生徒の層の数（その外の原子の計算には、扱えない原子の値が入らない）。基準の予測器は、表に無い並びなら浅い半径へ下がり、幅が広くなる。
//   ・組の値は、組の原子の値の平均。幅は、組の原子の幅のいちばん広い物（評価の道具 dev/exp_joint3.cjs の build と同じ。等価な原子は同じ値になる）。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(require('./student.js'), require('./envpred.js')); else root.NMRPredict = f(root.NMRStudent, root.NMREnv); })(this, function (S, E) {
  'use strict';
  var SYM = { 1: 'H', 3: 'Li', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 11: 'Na', 12: 'Mg', 13: 'Al', 14: 'Si', 15: 'P', 16: 'S', 17: 'Cl', 19: 'K', 26: 'Fe', 29: 'Cu', 30: 'Zn', 32: 'Ge', 33: 'As', 34: 'Se', 35: 'Br', 46: 'Pd', 50: 'Sn', 52: 'Te', 53: 'I', 78: 'Pt', 80: 'Hg' };
  var REACH = 6;
  // 基準の予測器の表を作った時の元素の番号（dev/export_env.cjs と同じ）
  function envZ(s) { return s === 'H' ? 1 : s === 'C' ? 6 : 99 + s.charCodeAt(0) * 7 + (s.charCodeAt(1) || 0); }

  // mol：lib/molgroups.js の analyze・analyzeGraph の返す値。返す値：{symbols, bonds}（0 始まり、H を含む）
  function graph(mol) {
    return { symbols: mol.atoms.map(function (a) { return SYM[a.z] || ('Z' + a.z); }), bonds: mol.bonds.map(function (b) { return [b.a - 1, b.b - 1]; }) };
  }

  // models：{student: NMRStudent.load の返す値, env: models/env_base_v1.json の中身（無くてもよい）}
  // 返す値：{ groups: [組 ＋ pred・scale・by（'student'｜'env'）], atoms: [原子ごとの {ppm, scale, by}｜null], unknown: [扱えない元素の原子の番号（1 始まり）],
  //           unknownSymbols: [その元素], nearUnknown: 基準の予測器に替えた原子の数, needEnv: 基準の予測器が要るのに渡されていない }
  function predict(models, mol) {
    var g = graph(mol), n = g.symbols.length, sp = S.predict(models.student, g.symbols, g.bonds);
    var atoms = g.symbols.map(function (s, i) { return sp.ppm[i] == null ? null : { ppm: sp.ppm[i], scale: sp.scale[i], by: 'student' }; });
    var near = 0, needEnv = false, seen = {};
    if (sp.unknown.length) {
      var nbr = g.symbols.map(function () { return []; }); g.bonds.forEach(function (b) { nbr[b[0]].push(b[1]); nbr[b[1]].push(b[0]); });
      var dist = new Array(n).fill(-1), q = sp.unknown.slice(); q.forEach(function (i) { dist[i] = 0; });
      while (q.length) { var u = q.shift(); if (dist[u] >= REACH) continue; nbr[u].forEach(function (v) { if (dist[v] < 0) { dist[v] = dist[u] + 1; q.push(v); } }); }
      if (!models.env) needEnv = true;
      else {
        var ea = g.symbols.map(function (s, i) { return { z: envZ(s), nbr: nbr[i] }; });
        var pc = E.predict(models.env, '13C', ea), ph = E.predict(models.env, '1H', ea);
        for (var i = 0; i < n; i++) {
          if (dist[i] < 0 || !atoms[i]) continue;
          var nuc = g.symbols[i] === 'C' ? '13C' : '1H', p = (nuc === '13C' ? pc : ph)[i];
          if (p) { atoms[i] = { ppm: p.ppm, scale: E.scaleOf(models.env, nuc, p), by: 'env', r: p.r, n: p.n }; near++; }
        }
      }
    }
    var groups = mol.groups.map(function (gr) {
      var v = gr.atoms.map(function (a) { return atoms[a - 1]; }).filter(Boolean), o = {}, k;
      for (k in gr) o[k] = gr[k];
      if (!v.length) { o.pred = NaN; o.scale = 0; o.by = null; return o; }
      o.pred = v.reduce(function (s, x) { return s + x.ppm; }, 0) / v.length;
      o.scale = Math.max.apply(null, v.map(function (x) { return x.scale; }));
      o.by = v.some(function (x) { return x.by === 'env'; }) ? 'env' : 'student';
      return o;
    });
    sp.unknown.forEach(function (i) { seen[g.symbols[i]] = 1; });
    return { groups: groups, atoms: atoms, unknown: sp.unknown.map(function (i) { return i + 1; }), unknownSymbols: Object.keys(seen), nearUnknown: near, needEnv: needEnv };
  }

  return { predict: predict, graph: graph, envZ: envZ, SYM: SYM, REACH: REACH };
});
