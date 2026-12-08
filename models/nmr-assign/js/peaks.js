// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：信号の一覧の読み取り（貼った文字 → 信号の表）。画面を持たない（2026-12-02）。
// ブラウザでは window.NMRPeaks、node では require。
//
// 読める書き方：
//   ¹³C：171.4, 60.5 (CH2), 21.0 (CH3), 14.2　／　1 行に 1 本　／　60.5 +　60.5 -（DEPT-135 の向き）
//        型の印：C・CH・CH2・CH3（s・d・t・q も同じ意味）、＋・up・上＝ CH か CH₃、−・down・下＝ CH₂。印が無ければ、型の条件を付けない。
//   ¹H ：4.12 (q, J = 7.1 Hz, 2H), 2.05 (s, 3H)　／　7.35–7.25 (m, 5H)（範囲は中心を使う）　／　4.12 2H q
//        H の数は「2H」の形だけ（数字だけだと、次の信号と見分けられない）。多重度は s・d・t・q・quint・sext・sept だけを使い、ほか（dd・m など）は条件にしない。
//   HSQC：1 行に 1 つの交差ピーク。数字 2 つ（大きい方を ¹³C と読む）。後ろに ＋／−（位相つき HSQC の向き。＋＝ CH・CH₃、−＝ CH₂）か CH・CH2・CH3。
// 信号の id は、核の印＋ ppm の文字（C171.4・H4.12・X60.5_4.12）。同じ値が 2 つあれば後ろに b・c…。ほかの信号を足しても id が変わらないので、固定や除外がそのまま残る。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(); else root.NMRPeaks = f(); })(this, function () {
  'use strict';
  var SIMPLE = { s: 's', d: 'd', t: 't', q: 'q', quint: 'quint', quintet: 'quint', p: 'quint', pent: 'quint', sext: 'sext', sextet: 'sext', sxt: 'sext', sept: 'sept', septet: 'sept', hept: 'sept', heptet: 'sept' };
  function norm(t) {
    return String(t || '').replace(/[０-９．，（）＋]/g, function (c) { return String.fromCharCode(c.charCodeAt(0) - 0xFEE0); })
      .replace(/[−－‐‑]/g, '-').replace(/[、，]/g, ',').replace(/[；]/g, ';').replace(/δ|ppm/gi, ' ');
  }
  var NUM = /^[-+]?\d+(?:\.\d+)?$/;
  function tokens(line) {
    var out = [], re = /\(([^)]*)\)|[^\s,;()]+/g, m;
    while ((m = re.exec(line))) out.push(m[1] !== undefined ? { paren: m[1] } : { word: m[0] });
    return out;
  }
  function ids(list, prefix, keyOf) {
    var seen = {};
    list.forEach(function (s) { var k = prefix + keyOf(s), n = seen[k] = (seen[k] || 0) + 1; s.id = n === 1 ? k : k + String.fromCharCode(96 + n); });
    return list;
  }
  function cType(w) {
    var s = w.replace(/\s+/g, '').replace(/₂/g, '2').replace(/₃/g, '3');
    if (/^(C|Cq|s)$/.test(s)) return { cHallowed: [0], tag: 'C' };
    if (/^(CH|d)$/.test(s)) return { cHallowed: [1], tag: 'CH' };
    if (/^(CH2|t)$/.test(s)) return { cHallowed: [2], tag: 'CH₂' };
    if (/^(CH3|q)$/.test(s)) return { cHallowed: [3], tag: 'CH₃' };
    if (/^(\+|up|上|正)$/i.test(s)) return { cHallowed: [1, 3], tag: '上向き', dept: 'up' };
    if (/^(-|down|下|負)$/i.test(s)) return { cHallowed: [2], tag: '下向き', dept: 'down' };
    return null;
  }

  function parseC(text) {
    var sig = [], notes = [], cur = null;
    norm(text).split(/\n/).forEach(function (line) {
      tokens(line).forEach(function (t) {
        var w = t.paren !== undefined ? t.paren.trim() : t.word;
        if (t.word && NUM.test(w)) { var v = parseFloat(w); if (v < -50 || v > 260) { notes.push(w + ' は ¹³C の範囲（−50〜260 ppm）の外なので読み飛ばした'); cur = null; return; } cur = { nucleus: '13C', ppm: v, text: w }; sig.push(cur); return; }
        if (!cur) return;   // 最初の信号より前の文字（「13C NMR (100 MHz, CDCl3)」など）は読み飛ばす
        var ty = null; w.split(',').some(function (p) { ty = cType(p.trim()); return !!ty; });
        if (ty) { cur.cHallowed = ty.cHallowed; cur.tag = ty.tag; if (ty.dept) cur.dept = ty.dept; }
      });
    });
    return { signals: ids(sig, 'C', function (s) { return String(s.ppm); }), notes: notes };
  }

  function hNote(cur, part) {
    var p = part.trim(), m;
    if ((m = /^(\d+(?:\.\d+)?)\s*H$/i.exec(p))) { cur.nH = Math.round(parseFloat(m[1])); return; }
    if (/^J\b|Hz$/i.test(p) || /=/.test(p)) { cur.j = (cur.j ? cur.j + ', ' : '') + p; return; }
    var k = p.toLowerCase().replace(/\./g, '').replace(/\s+/g, ' ');
    if (/^br\b|^broad/.test(k) || /\bbr$/.test(k)) { cur.mult = 'br'; cur.multText = p; return; }
    if (SIMPLE[k]) { cur.mult = SIMPLE[k]; cur.multText = p; return; }
    if (/^[sdtqm]{1,4}$/.test(k) || /^(m|mult|multiplet|app [a-z]+)$/.test(k)) { cur.mult = 'm'; cur.multText = p; }
  }
  function parseH(text) {
    var sig = [], notes = [], cur = null;
    var t = norm(text).replace(/(\d+(?:\.\d+)?)\s*[–—~〜]\s*(\d+(?:\.\d+)?)/g, '$1..$2').replace(/(\d)-(\d)/g, '$1..$2');
    t.split(/\n/).forEach(function (line) {
      tokens(line).forEach(function (tk) {
        if (tk.word) {
          var w = tk.word, r = /^([-+]?\d+(?:\.\d+)?)\.\.([-+]?\d+(?:\.\d+)?)$/.exec(w), v = null, lo, hi;
          if (r) { lo = Math.min(+r[1], +r[2]); hi = Math.max(+r[1], +r[2]); v = (lo + hi) / 2; }
          else if (NUM.test(w)) v = parseFloat(w);
          if (v !== null) {
            if (v < -5 || v > 20) { notes.push(w + ' は ¹H の範囲（−5〜20 ppm）の外なので読み飛ばした'); cur = null; return; }
            cur = { nucleus: '1H', ppm: Math.round(v * 10000) / 10000, text: r ? hi + '–' + lo : w }; if (r) cur.range = [lo, hi]; sig.push(cur); return;
          }
          if (cur) hNote(cur, w);
          return;
        }
        if (cur) tk.paren.split(',').forEach(function (p) { hNote(cur, p); });
      });
    });
    var withH = sig.filter(function (s) { return s.nH != null; }).length;
    if (withH && withH < sig.length) notes.push('H の数が付いていない信号が ' + (sig.length - withH) + ' 本ある。その信号は、積分の条件なしで扱う');
    return { signals: ids(sig, 'H', function (s) { return String(s.ppm); }), notes: notes };
  }

  function parseX(text) {
    var pk = [], notes = [];
    norm(text).split(/[\n;]/).forEach(function (line) {
      var s = line.trim(); if (!s) return;
      var phase = null, tag = '';
      if (/CH\s*[2₂]/i.test(s) || /(^|[\s,(])(-|down|下|負)(?=[\s,)]|$)/i.test(s)) { phase = 'down'; tag = 'CH₂'; }
      else if (/CH\s*[3₃]?(?![0-9a-z])/i.test(s) || /(^|[\s,(])(\+|up|上|正)(?=[\s,)]|$)/i.test(s)) { phase = 'up'; tag = 'CH・CH₃'; }
      var nums = (s.replace(/CH\s*[23₂₃]?/gi, ' ').match(/[-+]?\d+(?:\.\d+)?/g) || []).map(parseFloat).filter(function (v) { return isFinite(v); });
      // 「+」「-」が数字に付いて読まれた時（「60.5 4.12 -」は付かないが「-4.12」は負の値）：数字が 2 つでなければ読めない行
      if (nums.length !== 2) { notes.push('「' + s + '」は数字が 2 つではないので読み飛ばした'); return; }
      var c = Math.max(nums[0], nums[1]), h = Math.min(nums[0], nums[1]);
      if (h > 20 || c < -50 || c > 260) { notes.push('「' + s + '」は範囲の外なので読み飛ばした'); return; }
      var p = { nucleus: 'HSQC', c: c, h: h }; if (phase) { p.phase = phase; p.tag = tag; } pk.push(p);
    });
    return { signals: ids(pk, 'X', function (p) { return p.c + '_' + p.h; }), notes: notes };
  }

  // 重溶媒に残る信号（ppm）。¹³C・¹H の順。目安の表（Fulmer ほか Organometallics 2010, 29, 2176 の値）。印を付けるかどうかは使う人が決める。
  var SOLVENTS = [
    { id: 'CDCl3', name: 'CDCl₃', c: [77.16], h: [7.26] },
    { id: 'DMSO-d6', name: 'DMSO-d₆', c: [39.52], h: [2.50] },
    { id: 'CD3OD', name: 'CD₃OD', c: [49.00], h: [3.31] },
    { id: 'acetone-d6', name: 'アセトン-d₆', c: [29.84, 206.26], h: [2.05] },
    { id: 'C6D6', name: 'C₆D₆', c: [128.06], h: [7.16] },
    { id: 'CD3CN', name: 'CD₃CN', c: [1.32, 118.26], h: [1.94] },
    { id: 'D2O', name: 'D₂O', c: [], h: [4.79] }
  ];
  // 溶媒の残りの信号に近い信号（¹³C ±0.3、¹H ±0.03 ppm）
  function solventHits(solventId, cSignals, hSignals) {
    var sv = SOLVENTS.filter(function (s) { return s.id === solventId; })[0], out = [];
    if (!sv) return out;
    (cSignals || []).forEach(function (s) { if (sv.c.some(function (v) { return Math.abs(v - s.ppm) <= 0.3; })) out.push(s.id); });
    (hSignals || []).forEach(function (s) { if (sv.h.some(function (v) { return Math.abs(v - s.ppm) <= 0.03; })) out.push(s.id); });
    return out;
  }
  return { parseC: parseC, parseH: parseH, parseX: parseX, SOLVENTS: SOLVENTS, solventHits: solventHits };
});
