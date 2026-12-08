// SPDX-License-Identifier: MIT
// © 技術の秘密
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
    var usable = signals.filter(function (s) { return s.nucleus === g.nucleus && !ex[s.id]; });
    // 2 つ目の軸（HSQC の交差ピーク：組は pred2・scale2、信号は ppm2）があれば、その差の点も足す
    var second = function (s) { return g.pred2 != null && s.ppm2 != null ? shiftCost(g.pred2, s.ppm2, g.scale2, O.nu) : 0; };
    var one = function (s) { return shiftCost(g.pred, s.ppm, g.scale, O.nu) + multCost(g, s, O) + typeCost(g, s, O) + second(s); };
    if (g.optionList) { out = g.optionList.filter(function (o) { return !o.put.some(function (p) { return ex[p[0]]; }); }); usable = []; }   // 選択肢を外から渡す組
    usable.forEach(function (s) { out.push({ cost: one(s), put: [[s.id, g.count]] }); });
    if (g.splitShares && !g.optionList) for (var i = 0; i < usable.length; i++) for (var j = i + 1; j < usable.length; j++) {
      var a = usable[i], b = usable[j];
      out.push({ cost: shiftCost(g.pred, a.ppm, g.scale, O.nu) + shiftCost(g.pred, b.ppm, g.scale, O.nu) + O.splitPen + typeCost(g, a, O) + typeCost(g, b, O),
        put: [[a.id, g.splitShares[0]], [b.id, g.splitShares[1]]] });
    }
    if (!g.mustObserve) out.push({ cost: g.exchangeable ? O.unobsExchPen : O.unobsPen, put: [] });   // mustObserve：使う側が選択肢を絞った組（画面で一部を固定した HSQC の単位）。「観測されない」を足さない
    if (fx !== undefined) {   // 固定：信号の id の配列（[] は「観測されない」に固定）
      var key = fx.slice().sort().join(',');
      out = out.filter(function (o) { return o.put.map(function (p) { return p[0]; }).sort().join(',') === key; });
    }
    out.sort(function (x, y) { return x.cost - y.cost; });
    var cut = 0;
    if (out.length > O.maxOptions) {
      var un = out.filter(function (o) { return !o.put.length; })[0];
      cut = out.length - O.maxOptions; out = out.slice(0, O.maxOptions);
      if (un && out.indexOf(un) < 0) { out[out.length - 1] = un; out.sort(function (x, y) { return x.cost - y.cost; }); }
    }
    return { list: out, cut: cut };
  }

  // groups: [{id, nucleus, count, pred, scale, mult?, exchangeable?, splitShares?, optionList?}]
  //   optionList：選択肢を外から渡す時（[{cost, put: [[信号の id, 載せる量], …]}]）。HSQC の単位（lib/hsqc.js）が使う。「観測されない」は自動で足す。
  // signals: [{id, nucleus, ppm, nH?, mult?, ignore?, optional?, emptyPen?, evidence?}]
  //   ignore = 不純物・溶媒の印。optional = 空でも減点しない。emptyPen = 空の時の点（省くと options の emptyPen）。
  //   evidence = 証拠の信号（HSQC の交差ピーク）。帰属の中身には数えない：証拠だけが違う案は同じ帰属として、点の良い 1 つだけを残す。
  // constraints: {fixed: {組の id: [信号の id]}, excluded: [[組の id, 信号の id]], forbid: {組の id: [信号の id]}}
  //   forbid = その組が、ちょうどこの信号の集まり（証拠の信号は除いて比べる。[] は「観測されない」）に入る選択肢だけを禁じる。
  // options: DEF のほか、costCap（この点以上の案は要らない。margins が使う）
  //
  // 探し方（2026-12-02 に作り直し。点の定義は前と同じで、最後まで回れば前の探索と同じ上位 k 案になる）：
  //   1. 残りの組の下限を、今の信号の埋まり具合で毎回作り直す（選択肢の点＋今そこへ足すと増える積分の超過・重なりの点、の最小）。
  //      信号の側の点は荷に対して凸なので、残りの組それぞれの「今の荷での増分」の和は、実際の増分の下限になる。
  //   2. 次に決める組は、その時点の 1 位と 2 位の差が大きい組。
  //   3. もう誰も入れない信号の空・足りない積分、残りの組の数や H の数では埋めきれない分を、先に数える。
  function solve(groups, signals, constraints, options_) {
    var O = opt(options_), t0 = Date.now();
    var fixed = (constraints && constraints.fixed) || {}, excluded = {}, forbid = (constraints && constraints.forbid) || {};
    ((constraints && constraints.excluded) || []).forEach(function (p) { (excluded[p[0]] = excluded[p[0]] || {})[p[1]] = 1; });
    var gs = groups.filter(function (g) { return isFinite(g.pred) && g.scale > 0; });
    var skipped = groups.filter(function (g) { return gs.indexOf(g) < 0; }).map(function (g) { return g.id; });
    var S = signals.length, sidx = {}; signals.forEach(function (s, i) { sidx[s.id] = i; });
    var sEvid = signals.map(function (s) { return !!s.evidence; }), hasEvid = sEvid.some(Boolean);
    var keyOf = function (ids) { return ids.filter(function (id) { return !sEvid[sidx[id]]; }).sort().join('+'); };
    var cutTotal = 0, infeasible = [];
    var items = gs.map(function (g) {
      var o = options(g, signals, O, fixed, excluded); cutTotal += o.cut;
      if (forbid[g.id]) { var fk = keyOf(forbid[g.id]); o.list = o.list.filter(function (x) { return keyOf(x.put.map(function (p) { return p[0]; })) !== fk; }); }
      if (!o.list.length) infeasible.push(g.id);
      var maxH = 0, maxSlots = 0;
      var opts = o.list.map(function (x) {
        var idx = x.put.map(function (p) { return sidx[p[0]]; }), amt = x.put.map(function (p) { return p[1]; }), h = 0, slots = 0;
        for (var q = 0; q < idx.length; q++) { if (signals[idx[q]].nH != null) h += amt[q]; else slots++; }
        if (h > maxH) maxH = h; if (slots > maxSlots) maxSlots = slots;
        return { cost: x.cost, put: x.put, idx: idx, amt: amt };
      });
      return { g: g, opts: opts, maxH: maxH, maxSlots: maxSlots };
    });
    if (infeasible.length) return { solutions: [], stats: { nodes: 0, truncated: false, cutOptions: cutTotal, infeasible: infeasible, skipped: skipped, ms: 0 } };
    var n = items.length, loadH = new Float64Array(S), loadN = new Int32Array(S), done = new Uint8Array(n), pick = new Array(n);
    var sNH = signals.map(function (s) { return s.nH != null ? s.nH : -1; }), sIgn = signals.map(function (s) { return !!s.ignore; });
    var sEmpty = signals.map(function (s) { return s.optional ? 0 : (s.emptyPen != null ? s.emptyPen : O.emptyPen); });
    var pool = [], byKey = {}, nodes = 0, truncated = false, reach = new Int32Array(S), stamp = 0;
    var cap = O.costCap != null ? O.costCap : Infinity;
    var worst = function () { return pool.length < O.k ? cap : pool[pool.length - 1].cost; };
    function marg(o) {   // 選択肢を今の荷に足した時に増える、信号の側の点
      var c = 0;
      for (var q = 0; q < o.idx.length; q++) {
        var i = o.idx[q];
        if (sIgn[i]) { c += O.impurityUsePen; continue; }
        if (sNH[i] >= 0) { var before = loadH[i] - sNH[i], after = before + o.amt[q]; c += O.intPen * ((after > 0 ? after : 0) - (before > 0 ? before : 0)); }
        else if (loadN[i] >= 1) c += O.overlapPen;
      }
      return c;
    }
    function overNow() {   // 今の荷での、超過と重なりの点（これ以上割り当てても減らない分）
      var c = 0;
      for (var i = 0; i < S; i++) {
        if (sIgn[i]) { c += O.impurityUsePen * loadN[i]; continue; }
        if (sNH[i] >= 0) { if (loadH[i] > sNH[i]) c += O.intPen * (loadH[i] - sNH[i]); }
        else if (loadN[i] > 1) c += O.overlapPen * (loadN[i] - 1);
      }
      return c;
    }
    function signalCost() {   // 全部決めた時の、信号の側の点
      var c = 0;
      for (var i = 0; i < S; i++) {
        if (sIgn[i]) { c += O.impurityUsePen * loadN[i]; continue; }
        if (sNH[i] >= 0) c += O.intPen * Math.abs(loadH[i] - sNH[i]);
        else { if (loadN[i] > 1) c += O.overlapPen * (loadN[i] - 1); if (loadN[i] === 0) c += sEmpty[i]; }
      }
      return c;
    }
    function rec(left, cost) {
      if (truncated) return;
      if (++nodes > O.maxNodes || ((nodes & 255) === 0 && Date.now() - t0 > O.maxMs)) { truncated = true; return; }
      var i, j, q;
      if (left === 0) {
        var sc = signalCost(), total = cost + sc;
        if (total < worst()) {
          var got = {}, map = {}; for (q = 0; q < n; q++) got[items[q].g.id] = pick[q].put.map(function (p) { return p[0]; });
          gs.forEach(function (g) { map[g.id] = got[g.id]; });   // 入力の組の並びで返す
          var key = null;
          if (hasEvid) {
            key = gs.map(function (g) { return keyOf(map[g.id]); }).join('|');
            var old = byKey[key];
            if (old) { if (old.cost <= total) return; pool.splice(pool.indexOf(old), 1); }
          }
          var ent = { cost: total, shiftCost: cost, signalCost: sc, map: map };
          if (hasEvid) { ent.key = key; byKey[key] = ent; }
          pool.push(ent);
          pool.sort(function (a, b) { return a.cost - b.cost; });
          if (pool.length > O.k) { var out = pool.pop(); if (hasEvid) delete byKey[out.key]; }
        }
        return;
      }
      stamp++;
      var lb = 0, best = -1, bestRegret = -1, bestM1 = 0, supplyH = 0, supplySlots = 0;
      for (i = 0; i < n; i++) {
        if (done[i]) continue;
        var it = items[i], m1 = Infinity, m2 = Infinity;
        for (j = 0; j < it.opts.length; j++) {
          var o = it.opts[j]; if (o.cost >= m2) break;   // 選択肢は点の順。増分は 0 以上なので、ここから先は 2 位を更新しない
          var v = o.cost + marg(o); if (v < m1) { m2 = m1; m1 = v; } else if (v < m2) m2 = v;
        }
        for (j = 0; j < it.opts.length; j++) { var ix = it.opts[j].idx; for (q = 0; q < ix.length; q++) reach[ix[q]] = stamp; }
        lb += m1; supplyH += it.maxH; supplySlots += it.maxSlots;
        var regret = m2 - m1; if (regret > bestRegret) { bestRegret = regret; best = i; bestM1 = m1; }
      }
      var base = cost + overNow();
      if (base + lb >= worst()) return;
      var dead = 0, liveSlots = 0, liveDef = 0, minEmpty = Infinity;
      for (i = 0; i < S; i++) {
        if (sIgn[i]) continue;
        if (sNH[i] >= 0) { var d = sNH[i] - loadH[i]; if (d > 0) { if (reach[i] !== stamp) dead += O.intPen * d; else liveDef += d; } }
        else if (loadN[i] === 0 && sEmpty[i] > 0) { if (reach[i] !== stamp) dead += sEmpty[i]; else { liveSlots++; if (sEmpty[i] < minEmpty) minEmpty = sEmpty[i]; } }
      }
      if (liveDef > supplyH) dead += O.intPen * (liveDef - supplyH);
      if (liveSlots > supplySlots) dead += minEmpty * (liveSlots - supplySlots);
      if (base + lb + dead >= worst()) return;
      var order = items[best].opts.map(function (o) { return { o: o, v: o.cost + marg(o) }; }).sort(function (a, b) { return a.v - b.v; });
      done[best] = 1;
      for (var k = 0; k < order.length; k++) {
        if (base + lb - bestM1 + order[k].v + dead >= worst()) break;
        var oo = order[k].o, p;
        for (p = 0; p < oo.idx.length; p++) { if (sNH[oo.idx[p]] >= 0) loadH[oo.idx[p]] += oo.amt[p]; loadN[oo.idx[p]]++; }
        pick[best] = oo; rec(left - 1, cost + oo.cost);
        for (p = 0; p < oo.idx.length; p++) { if (sNH[oo.idx[p]] >= 0) loadH[oo.idx[p]] -= oo.amt[p]; loadN[oo.idx[p]]--; }
        if (truncated) break;
      }
      done[best] = 0;
    }
    rec(n, 0);
    pool.forEach(function (e) { delete e.key; });
    return { solutions: pool, stats: { nodes: nodes, truncated: truncated, cutOptions: cutTotal, infeasible: [], skipped: skipped, ms: Date.now() - t0 } };
  }

  // 組ごとの余裕：1 位の案の点と、「その組だけ別の帰属にした時のいちばん良い案」の点の差。大きいほど、その組の帰属は動きにくい。
  // 返す値：{ best: 1 位の案（無ければ null）, margin: {組の id: 差（cap 以上なら Infinity）}, unsure: [探索が打ち切られて差が分からない組], truncated }
  // 「観測されない」とした組も差は出すが、印を付けるかどうかは使う側で決める（信号が無い事の確かさは、帰属の確かさとは別。2026-12-02）。
  function margins(groups, signals, constraints, options_) {
    var cap = (options_ && options_.cap) || 8, o1 = {}, k;
    for (k in (options_ || {})) if (k !== 'cap') o1[k] = options_[k];
    o1.k = 1;
    var first = solve(groups, signals, constraints, o1), out = { best: null, margin: {}, unsure: [], truncated: first.stats.truncated };
    if (!first.solutions.length) return out;
    var best = first.solutions[0]; out.best = best;
    if (first.stats.truncated) { Object.keys(best.map).forEach(function (g) { out.unsure.push(g); out.margin[g] = 0; }); return out; }   // 1 位が確かでない時は、差を出さない
    var c2 = { fixed: (constraints && constraints.fixed) || {}, excluded: (constraints && constraints.excluded) || [], forbid: {} };
    o1.costCap = best.cost + cap;
    Object.keys(best.map).forEach(function (g) {
      c2.forbid = {}; c2.forbid[g] = best.map[g];
      var r = solve(groups, signals, c2, o1);
      if (r.stats.truncated || first.stats.truncated) { out.unsure.push(g); out.margin[g] = r.solutions.length ? r.solutions[0].cost - best.cost : 0; return; }
      out.margin[g] = r.solutions.length ? r.solutions[0].cost - best.cost : Infinity;
    });
    return out;
  }

  // DEPT-135 の入力を、信号の cHallowed にする。'up'（上向き）= CH・CH₃、'down'（下向き）= CH₂、'quaternary'（利用者が H の無い炭素と決めた）= C。
  // 'none'（DEPT に見えなかった）や未入力は null：型の条件を付けない（見えない理由は感度や重なりもあるので、H の無い炭素とは決めない。Codex の E04）。
  function deptAllowed(phase) { return phase === 'up' ? [1, 3] : phase === 'down' ? [2] : phase === 'quaternary' ? [0] : null; }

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

  return { solve: solve, margins: margins, deptAllowed: deptAllowed, summarize: summarize, localCandidates: localCandidates, shiftCost: shiftCost, DEFAULTS: DEF, _options: options, _opt: opt, _typeCost: typeCost };
});
