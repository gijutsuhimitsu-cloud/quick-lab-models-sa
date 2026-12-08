// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：画面と探索の間（問題の組み立て・探索の実行・案の見比べ・記録）。画面（DOM）を持たない（2026-12-02）。
// ブラウザでは window.NMRCore（先に NMRAssign・NMRHsqc を読む）、Worker では importScripts、node では require。
//
// 問題の分け方：
//   ・HSQC の交差ピークと、¹³C・¹H の両方の信号がある時：全部を 1 つの問題（id 'joint'）にする。lib/hsqc.js の「先につながない」形。
//   ・それ以外：¹³C の問題（id '13C'）と ¹H の問題（id '1H'）を別々に解く（1D だけでは、どの H がどの C に付くかは分からない）。
// 利用者の操作（user）：
//   fixed    {組の id: [信号の id]}（[] は「観測されない」に固定）
//   excluded [[組の id, 信号の id]]
//   ignore   {信号の id: 'solvent'｜'impurity'}（不純物・溶媒の印）
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(require('./assign.js'), require('./hsqc.js')); else root.NMRCore = f(root.NMRAssign, root.NMRHsqc); })(this, function (A, HS) {
  'use strict';
  var VERSION = '0.1.0';
  var DEF = {
    k: 30, maxNodes: 2e6, maxMs: 4000,          // 全体の案の探索
    jointMaxOptions: 20,                        // HSQC つきの問題で、1 つの組に残す選択肢の数（評価の道具 dev/exp_joint3.cjs と同じ。1D は lib/assign.js の 14）
    markT: 4,                                   // 印（有力）を付ける余裕の線。生徒・基準の予測器で、誤り約 1 %（docs/codex_panel_20261202/判定_20261202.md の 9・11 節）
    marginCap: 8, marginMs: 250, marginNodes: 3e5, marginBudgetMs: 8000
  };
  function opt(o) { var r = {}, k; for (k in DEF) r[k] = DEF[k]; for (k in (o || {})) r[k] = o[k]; return r; }
  function key(v) { return (v || []).slice().sort().join('+'); }
  function sameSet(a, b) { return key(a) === key(b); }

  function withIgnore(list, ignore) {
    return list.map(function (s) { var o = {}, k; for (k in s) o[k] = s[k]; if (ignore && ignore[s.id]) o.ignore = true; return o; });
  }

  // groups：lib/predict.js の組（pred・scale つき）。sig：{c: [...], h: [...], x: [...]}（lib/peaks.js）。
  // 返す値：{ blocks: [{id, title, groups, signals, constraints, cIds, hIds, unitOf, hasX}], notes: [画面に出す断り] }
  function buildBlocks(groups, sig, user, options) {
    user = user || {};
    var fixed = user.fixed || {}, excluded = user.excluded || [], notes = [];
    var cG = groups.filter(function (g) { return g.nucleus === '13C'; }), hG = groups.filter(function (g) { return g.nucleus === '1H'; });
    var cS = withIgnore(sig.c || [], user.ignore), hS = withIgnore(sig.h || [], user.ignore), xS = sig.x || [];
    var blocks = [];
    var plain = function (id, title, gs, ss) {
      var fx = {}; gs.forEach(function (g) { if (fixed[g.id]) fx[g.id] = fixed[g.id]; });
      var inG = {}; gs.forEach(function (g) { inG[g.id] = 1; });
      return { id: id, title: title, groups: gs, signals: ss, constraints: { fixed: fx, excluded: excluded.filter(function (p) { return inG[p[0]]; }) },
        cIds: id === '13C' ? gs.map(function (g) { return g.id; }) : [], hIds: id === '1H' ? gs.map(function (g) { return g.id; }) : [], unitOf: {}, hasX: false };
    };
    if (xS.length && !(cS.length && hS.length)) notes.push('HSQC を使うには、¹³C と ¹H の両方の信号が要る。今は 1 次元の信号だけで計算している');
    if (xS.length && cS.length && hS.length) {
      var P = A._opt(options && options.assign), H = HS.DEFAULTS;
      var b = HS.build(cG, hG, cS, hS, xS, options && options.hsqc);
      var isC = {}, isH = {}, hOf = b.unitOf, uOf = {}, hById = {}, gById = {};
      cS.forEach(function (s) { isC[s.id] = s; }); hS.forEach(function (s) { isH[s.id] = s; });
      Object.keys(hOf).forEach(function (u) { uOf[hOf[u]] = u; });
      hG.forEach(function (g) { hById[g.id] = g; }); cG.forEach(function (g) { gById[g.id] = g; });
      var fx = {}, ex = [];
      excluded.forEach(function (p) { ex.push([uOf[p[0]] || p[0], p[1]]); });
      var out = b.groups.map(function (g) {
        if (!g.optionList) { if (fixed[g.id]) fx[g.id] = fixed[g.id]; return g; }
        var fc = fixed[g.id], fh = fixed[hOf[g.id]];
        if (!fc && !fh) return g;
        if ((fc && !fc.length) || (fh && !fh.length)) { fx[g.id] = []; return g; }   // どちらかを「観測されない」に固定：単位ごと観測されない
        var list = g.optionList.filter(function (o) {
          var ids = o.put.map(function (p) { return p[0]; });
          return (!fc || sameSet(ids.filter(function (i) { return isC[i]; }), fc)) && (!fh || sameSet(ids.filter(function (i) { return isH[i]; }), fh));
        });
        if (!list.length) {   // 固定に合う選択肢が無い（交差ピークの支えが無く、支えなしの上位にも無い）：支えなしの選択肢を作る
          var gc = gById[g.id], gh = hById[hOf[g.id]], miss = (options && options.hsqc && options.hsqc.missPen != null) ? options.hsqc.missPen : H.missPen;
          var sc = function (gg, s) { return A.shiftCost(gg.pred, s.ppm, gg.scale, P.nu); };
          (fc ? fc.map(function (i) { return isC[i]; }) : cS).forEach(function (c) {
            if (!c) return;
            if (fh) {
              var hs = fh.map(function (i) { return isH[i]; }); if (hs.some(function (x) { return !x; })) return;
              var cost = sc(gc, c) + A._typeCost(gc, c, P) + miss + (hs.length > 1 ? P.splitPen : 0);
              hs.forEach(function (h) { cost += sc(gh, h); });
              list.push({ cost: cost, put: [[c.id, 1]].concat(hs.map(function (h) { return [h.id, gh.count / hs.length]; })) });
            } else hS.forEach(function (h) { list.push({ cost: sc(gc, c) + A._typeCost(gc, c, P) + sc(gh, h) + miss, put: [[c.id, 1], [h.id, gh.count]] }); });
          });
        }
        var o2 = {}, k; for (k in g) o2[k] = g[k]; o2.optionList = list; o2.mustObserve = true; return o2;
      });
      blocks.push({ id: 'joint', title: '¹³C・¹H・HSQC をまとめて', groups: out, signals: b.signals, constraints: { fixed: fx, excluded: ex },
        cIds: cG.map(function (g) { return g.id; }), hIds: hG.map(function (g) { return g.id; }), unitOf: hOf, hasX: true,
        _c: Object.keys(isC), _h: Object.keys(isH) });
    } else {
      if (cS.length && cG.length) blocks.push(plain('13C', '¹³C', cG, cS));
      if (hS.length && hG.length) blocks.push(plain('1H', '¹H', hG, hS));
    }
    return { blocks: blocks, notes: notes };
  }

  // 案の map（探索の組の id → 信号の id）を、表示の組（炭素の組・H の組）ごとの対応に直す。交差ピーク（証拠）は x に分ける。
  function viewOf(block, map) {
    var out = { a: {}, x: {} };
    if (!block.hasX) { Object.keys(map).forEach(function (g) { out.a[g] = map[g]; }); return out; }
    var isC = {}, isH = {}; block._c.forEach(function (i) { isC[i] = 1; }); block._h.forEach(function (i) { isH[i] = 1; });
    Object.keys(map).forEach(function (g) {
      var ids = map[g], hId = block.unitOf[g];
      if (hId) {
        out.a[g] = ids.filter(function (i) { return isC[i]; }); out.a[hId] = ids.filter(function (i) { return isH[i]; });
        out.x[g] = ids.filter(function (i) { return !isC[i] && !isH[i]; });
      } else out.a[g] = ids;
    });
    return out;
  }

  // 全体の案の探索。返す値：{ id, solutions: [{cost, shiftCost, signalCost, map, a, x}], stats }
  function solveBlock(block, options) {
    var O = opt(options), so = { k: O.k, maxNodes: O.maxNodes, maxMs: O.maxMs }, k;
    if (block.hasX) so.maxOptions = O.jointMaxOptions;
    for (k in (O.assign || {})) so[k] = O.assign[k];
    var res = A.solve(block.groups, block.signals, block.constraints, so);
    return { id: block.id, stats: res.stats, solutions: res.solutions.map(function (s) { var v = viewOf(block, s.map); return { cost: s.cost, shiftCost: s.shiftCost, signalCost: s.signalCost, map: s.map, a: v.a, x: v.x }; }) };
  }

  // 組ごとの余裕（1 位の案の点と、その組だけ別の帰属にした時のいちばん良い案の点の差）。lib/assign.js の margins と同じ計算で、時間の上限つき。
  // 返す値：{ id, margin: {表示の組の id: 差（marginCap 以上は Infinity）}, unsure: [差が分からなかった表示の組], ms }
  function marginBlock(block, best, truncated, options) {
    var O = opt(options), t0 = Date.now(), out = { id: block.id, margin: {}, unsure: [], ms: 0 };
    if (!best) return out;
    var show = function (g) { return block.unitOf[g] ? [g, block.unitOf[g]] : [g]; };
    var so = { k: 1, maxNodes: O.marginNodes, maxMs: O.marginMs, costCap: best.cost + O.marginCap }, k;
    if (block.hasX) so.maxOptions = O.jointMaxOptions;
    for (k in (O.assign || {})) so[k] = O.assign[k];
    Object.keys(best.map).forEach(function (g) {
      if (truncated || Date.now() - t0 > O.marginBudgetMs) { show(g).forEach(function (d) { out.unsure.push(d); }); return; }
      var c = { fixed: block.constraints.fixed, excluded: block.constraints.excluded, forbid: {} }; c.forbid[g] = best.map[g];
      var r = A.solve(block.groups, block.signals, c, so);
      if (r.stats.truncated) { show(g).forEach(function (d) { out.unsure.push(d); }); return; }
      var m = r.solutions.length ? r.solutions[0].cost - best.cost : Infinity;
      show(g).forEach(function (d) { out.margin[d] = m; });
    });
    out.ms = Date.now() - t0;
    return out;
  }

  // 印（有力）を付ける組：余裕が線以上で、信号が入っていて、探索が打ち切られていない物。「観測されない」とした組には付けない。
  function marks(solution, marginResult, T) {
    var out = {};
    if (!solution || !marginResult) return out;
    Object.keys(marginResult.margin).forEach(function (g) { if (marginResult.margin[g] >= T && (solution.a[g] || []).length && marginResult.unsure.indexOf(g) < 0) out[g] = true; });
    return out;
  }

  // 2 つの案の違い：対応が違う表示の組の一覧
  function diff(a, b) {
    var out = [];
    Object.keys(a.a).forEach(function (g) { if (key(a.a[g]) !== key(b.a[g])) out.push(g); });
    return out;
  }
  // その組の、案によって変わる対応の一覧（点の良い順）：[{signals, firstRank, bestCost, n}]
  function alternatives(solutions, g) {
    var seen = {}, order = [];
    solutions.forEach(function (s, r) { var k = key(s.a[g]); if (!(k in seen)) { seen[k] = { signals: s.a[g] || [], firstRank: r + 1, bestCost: s.cost, n: 0 }; order.push(seen[k]); } seen[k].n++; });
    return order;
  }
  // その信号に入りうる組（案の中で見つかった物、順位の良い順）
  function candidatesOf(solutions, sid) {
    var seen = {};
    solutions.forEach(function (s, r) { Object.keys(s.a).forEach(function (g) { if (s.a[g].indexOf(sid) >= 0 && !(g in seen)) seen[g] = { group: g, firstRank: r + 1 }; }); });
    return Object.keys(seen).map(function (g) { return seen[g]; }).sort(function (x, y) { return x.firstRank - y.firstRank; });
  }
  // 案の中で、どの組も入っていない信号
  function unusedSignals(block, solution) {
    var used = {};
    Object.keys(solution.a).forEach(function (g) { solution.a[g].forEach(function (i) { used[i] = 1; }); });
    Object.keys(solution.x || {}).forEach(function (g) { solution.x[g].forEach(function (i) { used[i] = 1; }); });
    return block.signals.filter(function (s) { return !used[s.id]; }).map(function (s) { return s.id; });
  }

  // ---- 記録 ----
  // 記録の形（JSON）。選んだ案（chosen）は「選択」で、「実験で確かめた」（confirmed）とは別に持つ。予測値・点・余裕も、その時の値を残す。
  function makeRecord(state) {
    return {
      format: 'nmr-assign-record', version: 1, app: VERSION, saved: state.saved || new Date().toISOString(),
      predictor: state.predictor || null,
      molecule: { input: state.input.structure, smiles: state.smiles || null },
      conditions: { solvent: state.input.solvent || null, note: state.input.note || '' },
      input: { c13: state.input.c13 || '', h1: state.input.h1 || '', hsqc: state.input.hsqc || '' },
      user: state.user,
      result: state.result || null
    };
  }
  function readRecord(text) {
    var r; try { r = typeof text === 'string' ? JSON.parse(text) : text; } catch (e) { throw new Error('JSON として読めない'); }
    if (!r || r.format !== 'nmr-assign-record') throw new Error('この画面の記録ではない');
    if (r.version !== 1) throw new Error('記録の版（' + r.version + '）が、この画面で読める版（1）と違う');
    var u = r.user || {};
    return {
      input: { structure: (r.molecule && r.molecule.input) || '', c13: (r.input && r.input.c13) || '', h1: (r.input && r.input.h1) || '', hsqc: (r.input && r.input.hsqc) || '',
        solvent: (r.conditions && r.conditions.solvent) || '', note: (r.conditions && r.conditions.note) || '' },
      user: emptyUser(u), saved: r.saved || null, result: r.result || null
    };
  }
  function emptyUser(u) {
    u = u || {};
    return { fixed: u.fixed || {}, excluded: u.excluded || [], ignore: u.ignore || {}, hold: u.hold || {}, confirmed: u.confirmed || {}, notes: u.notes || {}, chosen: u.chosen || {} };
  }
  function csvCell(v) { var s = v == null ? '' : String(v); return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s; }
  // rows：[[…], …] → CSV の文字（先頭に BOM。表計算ソフトで日本語が化けないように）
  function toCsv(rows) { return '﻿' + rows.map(function (r) { return r.map(csvCell).join(','); }).join('\r\n') + '\r\n'; }

  return { VERSION: VERSION, DEFAULTS: DEF, buildBlocks: buildBlocks, solveBlock: solveBlock, marginBlock: marginBlock, marks: marks, viewOf: viewOf,
    diff: diff, alternatives: alternatives, candidatesOf: candidatesOf, unusedSignals: unusedSignals, makeRecord: makeRecord, readRecord: readRecord, emptyUser: emptyUser, toCsv: toCsv, key: key };
});
