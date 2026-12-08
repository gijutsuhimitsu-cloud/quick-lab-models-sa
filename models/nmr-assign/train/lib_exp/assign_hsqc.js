// SPDX-License-Identifier: MIT
// 評価の道具（exp_joint3.cjs）専用の写し：js/assign.js の前の版に、missPen・hsqcSplit・optional・emptyPen（信号ごと）・optionList・nuclei・optWindow を足した物。推論（js/）では使わない。
// NMR 帰属：原子の組と実測の信号から、全体として矛盾しない帰属の案を、点の良い順に複数出す。画面を持たない。
// ブラウザでは window.NMRAssign、node では require。予測器は別（組ごとの pred と scale を受け取るだけ）。
// 点（cost）は順位を付けるための値で、確率ではない。小さいほど良い。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(); else root.NMRAssign = f(); })(this, function () {
  'use strict';
  var DEF = {
    k: 30,            // 残す案の数
    nu: 3,            // 予測との差の点の裾の重さ（小さいほど、大きく外れた予測に寛容）
    maxOptions: 14,   // 1 つの組について残す選択肢の数（多い時は点の良い順に切る。切った数は stats に出す）
    multPen: 2,       // 多重度が合わない時
    typePen: 8,       // 炭素に付いた H の数（DEPT など）が合わない時
    splitPen: 0.5,    // CH2 などを 2 本の信号に分けた時
    unobsPen: 6,      // 信号が無い（観測されない）とした時
    unobsExchPen: 1.5,// 交換する H が観測されない時
    overlapPen: 1.5,  // 積分の無い信号に、2 つ目以降の組を重ねた時（1 組ごと）
    intPen: 3,        // 積分（H の数）と、割り当てた H の数の差 1 個ごと
    emptyPen: 5,      // どの組も割り当てなかった信号（不純物・溶媒の印が無い時）
    impurityUsePen: 4,// 不純物・溶媒の印を付けた信号に割り当てた時
    maxNodes: 300000, // 探索の上限。超えたら stats.truncated = true
    maxMs: 4000
  };
  function opt(o) { var r = {}, k; for (k in DEF) r[k] = DEF[k]; for (k in (o || {})) r[k] = o[k]; return r; }

  // 予測との差の点：裾の重い形（Student の t 分布の負の対数の形）。z = 差 ÷ 幅
  function shiftCost(pred, ppm, scale, nu) { var z = (ppm - pred) / scale; return (nu + 1) / 2 * Math.log(1 + z * z / nu); }
  function multCost(g, s, O) {
    if (!s.mult || !g.mult) return 0;
    var loose = { m: 1, br: 1 };
    if (loose[s.mult] || loose[g.mult]) return 0;
    return s.mult === g.mult ? 0 : O.multPen;
  }
  // 炭素に付いた H の数（DEPT・APT・HSQC から分かる時だけ）：信号の cH と、組の nH が違えば大きく減点
  // cHallowed（配列）は、ありうる H の数の集まり。DEPT-135 の位相なら、正＝[1, 3]、負＝[2]、DEPT に出ない＝[0]
  function typeCost(g, s, O) {
    if (g.nH == null) return 0;
    if (s.cHallowed) return s.cHallowed.indexOf(g.nH) < 0 ? O.typePen : 0;
    return s.cH != null && s.cH !== g.nH ? O.typePen : 0;
  }

  // 組ごとの選択肢：どの信号に入るか（1 本、分かれる組は 2 本）、または観測されない
  function options(g, signals, O, fixed, excluded) {
    var out = [], fx = fixed[g.id], ex = excluded[g.id] || {};
    var usable = signals.filter(function (s) { return (g.nuclei ? g.nuclei.indexOf(s.nucleus) >= 0 : s.nucleus === g.nucleus) && !ex[s.id]; });
    // 2 つ目の軸（HSQC の交差ピーク：組は pred2・scale2、信号は ppm2）があれば、その差の点も足す
    // 試し（2026-12-02）：交差ピークの単位（pred2 あり）が、交差ピークの無い信号（ppm2 なし）に入る時は missPen
    var second = function (s) { return g.pred2 == null ? 0 : s.ppm2 != null ? shiftCost(g.pred2, s.ppm2, g.scale2, O.nu) : (O.missPen || 0); };
    var one = function (s) { return shiftCost(g.pred, s.ppm, g.scale, O.nu) + multCost(g, s, O) + typeCost(g, s, O) + second(s); };
    if (g.optionList) { out = g.optionList.filter(function (o) { return !o.put.some(function (p) { return ex[p[0]]; }); }); usable = []; }   // 試し：選択肢を外から渡す（CH の単位＝炭素の信号＋H の信号＋交差ピーク）
    usable.forEach(function (s) { out.push({ cost: one(s), put: [[s.id, g.count]] }); });
    if (g.splitShares && !g.optionList) for (var i = 0; i < usable.length; i++) for (var j = i + 1; j < usable.length; j++) {
      var a = usable[i], b = usable[j];
      if (g.pred2 != null && O.hsqcSplit) {   // 試し：CH2 の 2 つの交差ピーク。炭素は同じ値のはず、H は 2 本とも点を付ける
        if (a.ppm2 == null || b.ppm2 == null) continue;
        var dc = (a.ppm - b.ppm) / O.hsqcSplit;
        out.push({ cost: shiftCost(g.pred, (a.ppm + b.ppm) / 2, g.scale, O.nu) + dc * dc / 2 + shiftCost(g.pred2, a.ppm2, g.scale2, O.nu) + shiftCost(g.pred2, b.ppm2, g.scale2, O.nu) + O.splitPen + typeCost(g, a, O) + typeCost(g, b, O),
          put: [[a.id, g.splitShares[0]], [b.id, g.splitShares[1]]] });
        continue;
      }
      out.push({ cost: shiftCost(g.pred, a.ppm, g.scale, O.nu) + shiftCost(g.pred, b.ppm, g.scale, O.nu) + O.splitPen + typeCost(g, a, O) + typeCost(g, b, O),
        put: [[a.id, g.splitShares[0]], [b.id, g.splitShares[1]]] });
    }
    out.push({ cost: g.exchangeable ? O.unobsExchPen : O.unobsPen, put: [] });
    if (fx !== undefined) {   // 固定：信号の id の配列（[] は「観測されない」に固定）
      var key = fx.slice().sort().join(',');
      out = out.filter(function (o) { return o.put.map(function (p) { return p[0]; }).sort().join(',') === key; });
    }
    out.sort(function (x, y) { return x.cost - y.cost; });
    if (O.optWindow && out.length) { var lim = out[0].cost + O.optWindow; out = out.filter(function (o) { return o.cost <= lim; }); }   // 試し：1 位から離れすぎた選択肢は捨てる
    var cut = 0;
    if (out.length > O.maxOptions) {
      var un = out.filter(function (o) { return !o.put.length; })[0];
      cut = out.length - O.maxOptions; out = out.slice(0, O.maxOptions);
      if (un && out.indexOf(un) < 0) { out[out.length - 1] = un; out.sort(function (x, y) { return x.cost - y.cost; }); }
    }
    return { list: out, cut: cut };
  }

  // 信号の側の点。partial = true の時は、これ以上割り当てても減らない分だけ（下限）を返す
  function signalCost(sig, load, O, partial) {
    var c = 0;
    for (var i = 0; i < sig.length; i++) {
      var s = sig[i], L = load[i];
      if (s.ignore) { if (L.n) c += O.impurityUsePen * L.n; continue; }
      if (s.nH != null) {
        var d = L.h - s.nH;
        if (d > 0) c += O.intPen * d; else if (!partial && d < 0) c += O.intPen * -d;
      } else {
        if (L.n > 1) c += O.overlapPen * (L.n - 1);
        if (!partial && L.n === 0 && !s.optional) c += (s.emptyPen != null ? s.emptyPen : O.emptyPen);   // 試し：optional の信号は、空でも減点しない
      }
    }
    return c;
  }

  // groups: [{id, nucleus, count, pred, scale, mult?, exchangeable?, splitShares?}]
  // signals: [{id, nucleus, ppm, nH?, mult?, ignore?}]   ignore = 不純物・溶媒の印
  // constraints: {fixed: {組の id: [信号の id]}, excluded: [[組の id, 信号の id]]}
  function solve(groups, signals, constraints, options_) {
    var O = opt(options_), t0 = Date.now();
    var fixed = (constraints && constraints.fixed) || {}, excluded = {};
    ((constraints && constraints.excluded) || []).forEach(function (p) { (excluded[p[0]] = excluded[p[0]] || {})[p[1]] = 1; });
    var gs = groups.filter(function (g) { return isFinite(g.pred) && g.scale > 0; });
    var skipped = groups.filter(function (g) { return gs.indexOf(g) < 0; }).map(function (g) { return g.id; });
    var sidx = {}; signals.forEach(function (s, i) { sidx[s.id] = i; });
    var cutTotal = 0, infeasible = [];
    var items = gs.map(function (g) { var o = options(g, signals, O, fixed, excluded); cutTotal += o.cut; if (!o.list.length) infeasible.push(g.id); return { g: g, opts: o.list }; });
    if (infeasible.length) return { solutions: [], stats: { nodes: 0, truncated: false, cutOptions: cutTotal, infeasible: infeasible, skipped: skipped, ms: 0 } };
    // 迷いの少ない組（1 位と 2 位の差が大きい組）から決める
    items.sort(function (a, b) {
      var ra = a.opts.length > 1 ? a.opts[1].cost - a.opts[0].cost : 1e9, rb = b.opts.length > 1 ? b.opts[1].cost - b.opts[0].cost : 1e9;
      return rb - ra;
    });
    var n = items.length, rest = new Array(n + 1); rest[n] = 0;
    for (var i = n - 1; i >= 0; i--) rest[i] = rest[i + 1] + items[i].opts[0].cost;
    var load = signals.map(function () { return { h: 0, n: 0 }; });
    // 試し（2026-12-02）：空の信号の下限。lastUse[s] = その信号を選択肢に持つ最後の組の深さ。cap[d] = 深さ d 以降の組が埋められる信号の数の上限
    var lastUse = signals.map(function () { return -1; }), cap = new Array(n + 1); cap[n] = 0;
    for (var d0 = 0; d0 < n; d0++) items[d0].opts.forEach(function (o) { o.put.forEach(function (p) { lastUse[sidx[p[0]]] = d0; }); });
    for (d0 = n - 1; d0 >= 0; d0--) cap[d0] = cap[d0 + 1] + (items[d0].g.splitShares ? 2 : 1);
    var emptyBound = function (d) {   // 深さ d まで決めた時点（次に決めるのは items[d]）
      if (!O.emptyBound) return 0;
      var dead = 0, live = 0, extra = 0;
      for (var i = 0; i < signals.length; i++) {
        var s = signals[i]; if (s.ignore || s.optional) continue;
        if (s.nH != null) { if (lastUse[i] < d && load[i].h < s.nH) extra += O.intPen * (s.nH - load[i].h); continue; }   // もう誰も入らない信号の、足りない積分
        if (load[i].n) continue;
        if (s.emptyPen != null) { if (lastUse[i] < d) extra += s.emptyPen; continue; }
        if (lastUse[i] < d) dead++; else live++;
      }
      return (dead + Math.max(0, live - (O.capBound === false ? 1e9 : cap[d]))) * O.emptyPen + extra;
    };
    var pick = new Array(n), pool = [], nodes = 0, truncated = false;
    var worst = function () { return pool.length < O.k ? Infinity : pool[pool.length - 1].cost; };

    function rec(d, cost) {
      if (truncated) return;
      if (++nodes > O.maxNodes || ((nodes & 1023) === 0 && Date.now() - t0 > O.maxMs)) { truncated = true; return; }
      if (d === n) {
        var sc = signalCost(signals, load, O, false), total = cost + sc;
        if (total < worst()) {
          var got = {}, map = {}; for (var q = 0; q < n; q++) got[items[q].g.id] = pick[q].put.map(function (p) { return p[0]; });
          gs.forEach(function (g) { map[g.id] = got[g.id]; });   // 入力の組の並びで返す
          pool.push({ cost: total, shiftCost: cost, signalCost: sc, map: map });
          pool.sort(function (a, b) { return a.cost - b.cost; });
          if (pool.length > O.k) pool.pop();
        }
        return;
      }
      var opts = items[d].opts;
      for (var j = 0; j < opts.length; j++) {
        var o = opts[j], c = cost + o.cost;
        if (c + rest[d + 1] >= worst()) break;                 // 選択肢は点の順なので、ここから先は全部だめ
        for (var p = 0; p < o.put.length; p++) { var L = load[sidx[o.put[p][0]]]; L.h += o.put[p][1]; L.n++; }
        if (c + rest[d + 1] + signalCost(signals, load, O, true) + emptyBound(d + 1) < worst()) { pick[d] = o; rec(d + 1, c); }
        for (p = 0; p < o.put.length; p++) { L = load[sidx[o.put[p][0]]]; L.h -= o.put[p][1]; L.n--; }
        if (truncated) return;
      }
    }
    rec(0, 0);
    return { solutions: pool, stats: { nodes: nodes, truncated: truncated, cutOptions: cutTotal, infeasible: [], skipped: skipped, ms: Date.now() - t0 } };
  }

  // 案の集まりのまとめ：どの案でも同じ所（stable）と、案によって変わる所（varying）。
  // window：1 位からの点の差がこの値以内の案だけを見る（省くと全部）
  function summarize(solutions, window) {
    if (!solutions.length) return { stable: {}, varying: {}, used: 0 };
    var best = solutions[0].cost, use = solutions.filter(function (s) { return window == null || s.cost - best <= window; });
    var stable = {}, varying = {};
    Object.keys(use[0].map).forEach(function (g) {
      var seen = {}, order = [];
      use.forEach(function (s, r) { var key = s.map[g].slice().sort().join('+') || '観測されない'; if (!(key in seen)) { seen[key] = { signals: s.map[g], firstRank: r + 1, bestCost: s.cost, n: 0 }; order.push(key); } seen[key].n++; });
      if (order.length === 1) stable[g] = seen[order[0]].signals; else varying[g] = order.map(function (k) { return seen[k]; });
    });
    return { stable: stable, varying: varying, used: use.length };
  }

  // 信号ごとの局所の候補：その信号に入った組と、入った案の中でいちばん良い順位
  function localCandidates(solutions, signalId) {
    var seen = {};
    solutions.forEach(function (s, r) {
      Object.keys(s.map).forEach(function (g) { if (s.map[g].indexOf(signalId) >= 0 && !(g in seen)) seen[g] = { group: g, firstRank: r + 1, bestCost: s.cost }; });
    });
    return Object.keys(seen).map(function (g) { return seen[g]; }).sort(function (a, b) { return a.firstRank - b.firstRank; });
  }

  return { solve: solve, summarize: summarize, localCandidates: localCandidates, shiftCost: shiftCost, DEFAULTS: DEF, _options: options, _opt: opt };
});
