// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：基準の予測器。原子のまわりの並び（元素と、結合している原子の数）を半径ごとの符号にして、
// 学習の表から同じ符号の原子の値（中央値）を引く。深い半径の符号が表に無ければ、浅い半径へ下がる。HOSE コードと同じ考え方。
// 結合の次数・芳香族の印・立体は使わない（H を全部足した構造なら、結合している原子の数で混成が決まる）。
// ブラウザでは window.NMREnv、node では require。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(); else root.NMREnv = f(); })(this, function () {
  'use strict';
  var RMAX = { '13C': 5, '1H': 6 };   // H は自分 → 親 と 1 つ余分に進むので、1 深くする
  function h32(s, seed) { var h = seed >>> 0; for (var i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619) >>> 0; } return h; }
  function hash(s) { return h32(s, 2166136261).toString(36) + h32(s, 3339675911).toString(36); }

  // atoms: [{z, nbr: [番号, …]}]（0 始まり）。返り値 codes[r][i] = 原子 i の半径 r の符号
  function codes(atoms, rmax) {
    var cur = atoms.map(function (a) { return a.z + '.' + a.nbr.length; }), out = [cur.map(hash)];
    for (var r = 1; r <= rmax; r++) {
      var prev = out[r - 1];
      out.push(atoms.map(function (a, i) { return hash(prev[i] + '(' + a.nbr.map(function (n) { return prev[n]; }).sort().join(',') + ')'); }));
    }
    return out;
  }
  function median(v) { var s = v.slice().sort(function (a, b) { return a - b; }), n = s.length; return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2; }

  // 学習：records = [{nucleus, atoms: [{z, nbr}], shifts: {原子の番号: 値}}]
  function train(records) {
    var raw = { '13C': [], '1H': [] }, r, k;
    for (k in raw) for (r = 0; r <= RMAX[k]; r++) raw[k].push({});
    records.forEach(function (rec) {
      var R = RMAX[rec.nucleus], c = codes(rec.atoms, R), t = raw[rec.nucleus];
      Object.keys(rec.shifts).forEach(function (i) { for (var r = 0; r <= R; r++) (t[r][c[r][i]] = t[r][c[r][i]] || []).push(rec.shifts[i]); });
    });
    var table = {};
    for (k in raw) table[k] = raw[k].map(function (m) { var o = {}; Object.keys(m).forEach(function (c) { o[c] = [Math.round(median(m[c]) * 1000) / 1000, m[c].length]; }); return o; });
    return { version: 'env-0.1', rmax: RMAX, table: table, scale: null };
  }
  // 予測：{ppm, r（使えた半径）, n（その符号の学習の件数）, bucket} か null
  function bucket(r, n) { return r + ':' + (n >= 5 ? 5 : n >= 2 ? 2 : 1); }
  // model.shrinkK を置くと、深い半径の値を、件数が少ない時だけ浅い半径の値へ寄せる：
  //   est(r) = (n_r × 中央値_r + K × est(r−1)) ÷ (n_r + K)。K が無ければ、表にあるいちばん深い半径の中央値をそのまま使う。
  function predictAtom(model, nucleus, c, i) {
    var t = model.table[nucleus], R = model.rmax[nucleus], K = model.shrinkK, r, e;
    if (!(K > 0)) { for (r = R; r >= 0; r--) { e = t[r][c[r][i]]; if (e) return { ppm: e[0], r: r, n: e[1], bucket: bucket(r, e[1]) }; } return null; }
    var est = null, deep = null;
    for (r = 0; r <= R; r++) { e = t[r][c[r][i]]; if (!e) break; est = est === null ? e[0] : (e[1] * e[0] + K * est) / (e[1] + K); deep = { r: r, n: e[1] }; }
    return est === null ? null : { ppm: est, r: deep.r, n: deep.n, bucket: bucket(deep.r, deep.n) };
  }
  function predict(model, nucleus, atoms) {
    var c = codes(atoms, model.rmax[nucleus]);
    return atoms.map(function (a, i) { return a.z === (nucleus === '1H' ? 1 : 6) ? predictAtom(model, nucleus, c, i) : null; });
  }
  // 幅（scale）：校正用の件での外れの絶対値の 68 % 点を、半径と学習の件数の段ごとに持つ
  function calibrate(model, records) {
    var res = {};
    records.forEach(function (rec) {
      var p = predict(model, rec.nucleus, rec.atoms);
      Object.keys(rec.shifts).forEach(function (i) { if (!p[i]) return; var k = rec.nucleus + '|' + p[i].bucket; (res[k] = res[k] || []).push(Math.abs(p[i].ppm - rec.shifts[i])); });
    });
    var scale = {};
    Object.keys(res).forEach(function (k) { var s = res[k].sort(function (a, b) { return a - b; }); scale[k] = { q68: s[Math.min(s.length - 1, Math.floor(s.length * 0.68))], n: s.length }; });
    model.scale = scale; return scale;
  }
  function scaleOf(model, nucleus, p) {
    var floor = nucleus === '1H' ? 0.05 : 0.5, fallback = nucleus === '1H' ? 0.6 : 6;
    var s = model.scale && model.scale[nucleus + '|' + p.bucket];
    return Math.max(floor, s && s.n >= 20 ? s.q68 : fallback);
  }
  return { codes: codes, train: train, predict: predict, calibrate: calibrate, scaleOf: scaleOf, hash: hash, RMAX: RMAX };
});
