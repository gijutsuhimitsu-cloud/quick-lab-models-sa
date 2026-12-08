// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：呼び出し口。構造（SMILES・MOL）→ 原子の組ごとの予測値、構造＋実測の信号 → 帰属の案。
// 部品（molgroups・student・envpred・predict・peaks・assign・hsqc・core）をつなぐだけで、計算はそれぞれの部品の中。
// ブラウザでは window.NMRAssignModel（先に部品の js を全部読む）、node では require。
//
// 使い方（node）：
//   const M = require('./js/nmr_assign.js').loadNode();            // weights/ を読む
//   const p = M.predict(RDKit, 'CCOC(C)=O');                         // p.groups：[{id, nucleus, kind, count, atoms, pred, scale, by}]
//   const r = M.assign(RDKit, 'CCOC(C)=O', { c13: '171.4, 60.5, 21.0, 14.2', h1: '4.12 (q, 2H), 2.05 (s, 3H), 1.26 (t, 3H)' });
//   r.blocks[0].solutions[0].a                                       // {組の id: [信号の id]}。1 位の案
// 基準の予測器（weights/env_base_v1.json、4.6 MB）は、生徒が扱えない元素（Br・I・Si・B など）がある時だけ使う。
// node では要る時に読む。ブラウザでは、予測の返す値の needEnv が true なら await M.loadEnv() のあとでもう一度呼ぶ。
(function (root, f) {
  if (typeof module === 'object' && module.exports) module.exports = f(require('./molgroups.js'), require('./student.js'), require('./predict.js'), require('./peaks.js'), require('./core.js'));
  else root.NMRAssignModel = f(root.NMRGroups, root.NMRStudent, root.NMRPredict, root.NMRPeaks, root.NMRCore);
})(this, function (G, S, PR, P, C) {
  'use strict';
  var VERSION = '0.1.0';
  var STUDENT = 'student_rank_v3', ENV = 'env_base_v1';

  // 構造を読む。SMILES か MOL（V2000 の中身）。読めなければ Error。
  function readStructure(RDKit, structure) {
    var raw = String(structure || '').replace(/\r/g, ''), t = raw.trim();
    if (!t) throw new Error('構造が空');
    var isMol = /M {2}END/.test(raw), input = isMol ? raw.split('$$$$')[0] : t.split(/\s+/)[0];
    var tries = isMol ? [input, '\n' + input, '\n\n' + input] : [input], mol = null, err = null;
    for (var i = 0; i < tries.length && !mol; i++) { try { mol = G.analyze(RDKit, tries[i]); } catch (e) { err = e; } }
    if (!mol) throw new Error('構造を読めない（SMILES か MOL の中身を渡す）' + (err ? '：' + err.message : ''));
    if (mol.atoms.some(function (a) { return !a.z; })) throw new Error('略号（Ph・Boc など）や、何の原子か分からない印（*・R）がある');
    if (!mol.groups.some(function (g) { return g.nucleus === '13C'; })) throw new Error('炭素が無い構造は扱えない');
    return mol;
  }

  // student：NMRStudent.load の返す値。getEnv：基準の予測器の表を返す関数（無ければ null）
  function make(student, getEnv, loadEnv) {
    var api = { VERSION: VERSION, predictor: student.name, scale: student.scale, DEFAULTS: C.DEFAULTS };

    // 返す値：{ smiles, atoms, bonds, groups: [組 ＋ pred・scale・by], unknownSymbols, needEnv }
    //   組の id は、核の印＋組のいちばん小さい原子の番号（C4・H2 など。番号は入力の重原子の並び＋後ろに H、1 始まり）
    api.predict = function (RDKit, structure) {
      var mol = readStructure(RDKit, structure), p = PR.predict({ student: student, env: null }, mol);
      if (p.unknown.length) { var env = getEnv(); if (env) p = PR.predict({ student: student, env: env }, mol); }
      return { smiles: mol.smiles, atoms: mol.atoms, bonds: mol.bonds, groups: p.groups, atomPred: p.atoms, unknownSymbols: p.unknownSymbols, nearUnknown: p.nearUnknown, needEnv: p.needEnv };
    };

    // peaks：{ c13, h1, hsqc }（貼り付けた文字。どれか 1 つ以上）か、{ signals: {c, h, x} }（NMRPeaks の読み取り結果）
    // options：{ user（固定・除外・溶媒の印。NMRCore.emptyUser の形）, k（残す案の数）, margins（余裕を計算するか。既定 true）, ...NMRCore.DEFAULTS }
    // 返す値：{ prediction, signals, notes, blocks: [{ id, title, solutions: [{rank, cost, a, x}], stats, margin, marks }] }
    //   a：{組の id: [信号の id]}（[] は観測されない）。x：HSQC の交差ピークの使い道。
    //   margin：組ごとの余裕（1 位の案と、その組だけ別にした時のいちばん良い案の点の差）。marks：余裕が markT（4）以上の組。
    //   点（cost）は順位を付けるための値で、確率ではない。
    api.assign = function (RDKit, structure, peaks, options) {
      var O = options || {}, pred = api.predict(RDKit, structure);
      if (pred.needEnv) throw new Error('基準の予測器（' + ENV + '）が要る：ブラウザでは先に await loadEnv()');
      var sig, notes = [];
      if (peaks && peaks.signals) sig = peaks.signals;
      else {
        var c = P.parseC(peaks && peaks.c13 || ''), h = P.parseH(peaks && peaks.h1 || ''), x = P.parseX(peaks && peaks.hsqc || '');
        sig = { c: c.signals, h: h.signals, x: x.signals }; notes = c.notes.concat(h.notes, x.notes);
      }
      var bb = C.buildBlocks(pred.groups, sig, C.emptyUser(O.user), O);
      var blocks = bb.blocks.map(function (b) {
        var r = C.solveBlock(b, O), best = r.solutions[0] || null, m = null;
        if (O.margins !== false && best) m = C.marginBlock(b, best, r.stats.truncated, O);
        return { id: b.id, title: b.title, stats: r.stats, margin: m, marks: C.marks(best, m, O.markT != null ? O.markT : C.DEFAULTS.markT),
          solutions: r.solutions.map(function (s, i) { return { rank: i + 1, cost: s.cost, shiftCost: s.shiftCost, signalCost: s.signalCost, a: s.a, x: s.x }; }) };
      });
      return { prediction: pred, signals: sig, notes: notes.concat(bb.notes), blocks: blocks };
    };

    api.loadEnv = loadEnv;
    return api;
  }

  // node：weights/ を読む。dir を渡すと別の場所から。name で別の重み（例 student_rank_v3）。
  function loadNode(dir, name) {
    var fs = require('fs'), path = require('path'), W = dir || path.join(__dirname, '..', 'weights'), nm = name || STUDENT, env;
    var student = S.load(JSON.parse(fs.readFileSync(path.join(W, nm + '.json'), 'utf8')), fs.readFileSync(path.join(W, nm + '.bin')));
    var getEnv = function () { if (env === undefined) env = JSON.parse(fs.readFileSync(path.join(W, ENV + '.json'), 'utf8')); return env; };
    return make(student, getEnv, function () { return Promise.resolve(getEnv()); });
  }

  // ブラウザ：base（weights/ の URL、末尾の / つき）から読む。Promise。
  function load(base, name) {
    var b = base || 'weights/', nm = name || STUDENT, env = null;
    return Promise.all([fetch(b + nm + '.json').then(function (r) { if (!r.ok) throw new Error(nm + '.json ' + r.status); return r.json(); }),
      fetch(b + nm + '.bin').then(function (r) { if (!r.ok) throw new Error(nm + '.bin ' + r.status); return r.arrayBuffer(); })])
      .then(function (v) {
        return make(S.load(v[0], v[1]), function () { return env; }, function () {
          if (env) return Promise.resolve(env);
          return fetch(b + ENV + '.json').then(function (r) { if (!r.ok) throw new Error(ENV + '.json ' + r.status); return r.json(); }).then(function (j) { env = j; return j; });
        });
      });
  }

  return { VERSION: VERSION, loadNode: loadNode, load: load, readStructure: readStructure, make: make };
});
