// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：化学シフトの予測器（生徒）。2D のグラフの小さいモデルを、ブラウザの中で計算する（2026-12-02）。
// ブラウザでは window.NMRStudent、node では require。重みは models/student_*.json（目次）と .bin（float32）。
//
// 学習は tools/student_train.py（NMRShiftDB2 の実測と、NMRNet++ の fold の外の予測から）。計算はここと同じ：
//   入力：原子ごとの特徴 38 個（元素、結合の数、付いた H の数、重い原子の隣の数、環か、いちばん小さい環の大きさ、環の結合の数、隣の O・N・ハロゲンの数）
//   h = relu(x·W_in + b_in)
//   6 層：h ← (h + relu(h·W_s + (隣の原子の h の和)·W_n + b)) ÷ √2
//   ¹³C：C の原子に relu(h·W1 + b1)·w2 + b2、¹H：H の原子に同じ形の別の重み。出力 × 幅 ＋ 中心 = ppm
// 結合次数・電荷・立体は使わない（学習の表に無い）。入力は、元素の並びと結合の対（0 始まり）だけ。H は明示で入れる。
// 扱える元素は H・C・O・N・S・Cl・F・P。ほかの元素（Br・I・Si・B など）がある分子は unknown に番号を返すので、使う側で基準の予測器（envpred）に切り替える。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(); else root.NMRStudent = f(); })(this, function () {
  'use strict';
  var F = 38, R2 = Math.SQRT2;

  // manifest：models/*.json の中身、buffer：.bin の ArrayBuffer（node の Buffer も可）
  function load(manifest, buffer) {
    var ab = buffer.buffer ? buffer.buffer.slice(buffer.byteOffset, buffer.byteOffset + buffer.byteLength) : buffer;
    if (ab.byteLength !== manifest.bytes) throw new Error('重みの大きさが目次と違う：' + ab.byteLength + ' / ' + manifest.bytes);
    if (manifest.features !== F) throw new Error('特徴の数が違う');
    var all = new Float32Array(ab), W = {};
    manifest.toc.forEach(function (t) { var n = t.shape.reduce(function (a, b) { return a * b; }, 1); W[t.name] = all.subarray(t.offset, t.offset + n); });
    return { name: manifest.name, elements: manifest.elements, L: manifest.layers, D: manifest.hidden, HD: manifest.head, norm: manifest.norm, scale: manifest.scale, W: W };
  }

  // 特徴の表（tools/student_train.py の features と同じ）。返す値：{x: Float32Array(n × 38), nbr, unknown: [扱えない元素の原子の番号]}
  function features(model, symbols, bonds) {
    var n = symbols.length, nbr = [], i, j, k;
    for (i = 0; i < n; i++) nbr.push([]);
    bonds.forEach(function (b) { nbr[b[0]].push(b[1]); nbr[b[1]].push(b[0]); });
    var ring = new Int32Array(n), ringb = new Int32Array(n);
    bonds.forEach(function (bd) {
      var a = bd[0], b = bd[1];
      if (nbr[a].length < 2 || nbr[b].length < 2) return;
      // a–b を使わずに a から b へ行く最短の道（深さ 8 まで）＝この結合を通るいちばん小さい環
      var dist = new Int32Array(n).fill(-1), q = [a], found = 0; dist[a] = 0;
      while (q.length && !found) {
        var nq = [];
        for (var qi = 0; qi < q.length && !found; qi++) {
          var u = q[qi];
          for (var vi = 0; vi < nbr[u].length; vi++) {
            var v = nbr[u][vi];
            if (u === a && v === b) continue;
            if (v === b) { found = dist[u] + 2; break; }
            if (dist[v] < 0 && dist[u] < 7) { dist[v] = dist[u] + 1; nq.push(v); }
          }
        }
        q = nq;
      }
      if (found) [a, b].forEach(function (x) { ringb[x]++; ring[x] = ring[x] === 0 ? found : Math.min(ring[x], found); });
    });
    var x = new Float32Array(n * F), unknown = [];
    for (i = 0; i < n; i++) {
      var o = i * F, e = model.elements.indexOf(symbols[i]);
      if (e < 0) unknown.push(i); else x[o + e] = 1;
      var d = nbr[i].length, nh = 0, nO = 0, nN = 0, nX = 0;
      for (j = 0; j < d; j++) { k = symbols[nbr[i][j]]; if (k === 'H') nh++; else if (k === 'O') nO++; else if (k === 'N') nN++; else if (k === 'F' || k === 'Cl') nX++; }
      x[o + 8 + Math.min(d, 5)] = 1;
      x[o + 14 + Math.min(nh, 4)] = 1;
      x[o + 19 + Math.min(d - nh, 4)] = 1;
      if (ring[i]) { x[o + 24] = 1; x[o + 25 + Math.min(ring[i], 8) - 3] = 1; }
      x[o + 31 + (ringb[i] === 0 ? 0 : ringb[i] === 2 ? 1 : ringb[i] === 3 ? 2 : 3)] = 1;
      x[o + 35] = Math.min(3, nO) / 3; x[o + 36] = Math.min(3, nN) / 3; x[o + 37] = Math.min(3, nX) / 3;
    }
    return { x: x, nbr: nbr, unknown: unknown };
  }

  // out[r, :] = a[r, :]·W（W は din × dout、行が入力）＋ b。add があれば、add[r, :]·W2 も足す
  function affine(a, n, din, W, b, dout, add, W2) {
    var out = new Float32Array(n * dout), r, i, j, v, base, wo;
    for (r = 0; r < n; r++) {
      base = r * dout;
      if (b) for (j = 0; j < dout; j++) out[base + j] = b[j];
      for (i = 0; i < din; i++) {
        v = a[r * din + i];
        if (v !== 0) { wo = i * dout; for (j = 0; j < dout; j++) out[base + j] += v * W[wo + j]; }
        if (add) { v = add[r * din + i]; if (v !== 0) { wo = i * dout; for (j = 0; j < dout; j++) out[base + j] += v * W2[wo + j]; } }
      }
    }
    return out;
  }

  // symbols：元素の並び（H を含む）、bonds：[[i, j], …]（0 始まり）。
  // 返す値：{ ppm: [原子ごと。C は ¹³C、H は ¹H の予測、ほかは null], cls: ['c'｜'hC'｜'hX'｜null], scale: [その原子の予測の幅], unknown: [扱えない元素の原子] }
  function predict(model, symbols, bonds) {
    var ft = features(model, symbols, bonds), n = symbols.length, D = model.D, W = model.W, i, j, l;
    var h = affine(ft.x, n, F, W.W_in, W.b_in, D);
    for (i = 0; i < h.length; i++) if (h[i] < 0) h[i] = 0;
    for (l = 0; l < model.L; l++) {
      var ah = new Float32Array(n * D);
      for (i = 0; i < n; i++) { var nb = ft.nbr[i], bo = i * D; for (j = 0; j < nb.length; j++) { var so = nb[j] * D; for (var c = 0; c < D; c++) ah[bo + c] += h[so + c]; } }
      var z = affine(h, n, D, W['Ws' + l], W['b' + l], D, ah, W['Wn' + l]);
      for (i = 0; i < h.length; i++) h[i] = (h[i] + (z[i] > 0 ? z[i] : 0)) / R2;
    }
    var ppm = new Array(n).fill(null), cls = new Array(n).fill(null), scale = new Array(n).fill(null);
    for (i = 0; i < n; i++) {
      var k = symbols[i] === 'C' ? 0 : symbols[i] === 'H' ? 1 : -1;
      if (k < 0) continue;
      var u = affine(h.subarray(i * D, (i + 1) * D), 1, D, W['W1_' + k], W['b1_' + k], model.HD), w2 = W['w2_' + k], s = W['b2_' + k][0];
      for (j = 0; j < model.HD; j++) if (u[j] > 0) s += u[j] * w2[j];
      var nm = model.norm[k === 0 ? '13C' : '1H'];
      ppm[i] = s * nm[1] + nm[0];
      cls[i] = k === 0 ? 'c' : (ft.nbr[i].length && symbols[ft.nbr[i][0]] === 'C' ? 'hC' : 'hX');
      scale[i] = model.scale[cls[i]];
    }
    return { ppm: ppm, cls: cls, scale: scale, unknown: ft.unknown };
  }

  return { load: load, features: features, predict: predict, F: F };
});
