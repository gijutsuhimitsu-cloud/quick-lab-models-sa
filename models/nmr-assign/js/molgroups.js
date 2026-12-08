// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：構造 → 原子の組（等価な原子をまとめた単位）。画面を持たない。
// ブラウザでは window.NMRGroups、node では require。RDKit.js（MinimalLib）の実体 R を渡して使う。
// 原子の番号：入力（SMILES・molfile）の重原子の並びをそのまま保ち、H は後ろに足す。表示は index + 1。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(); else root.NMRGroups = f(); })(this, function () {
  'use strict';
  var MULT = ['s', 'd', 't', 'q', 'quint', 'sext', 'sept'];

  // RDKit の JSON（commonchem 形式）から、H を足した原子と結合の表を作る
  function readMol(R, input) {
    var mol = R.get_mol(input);
    if (!mol || !mol.is_valid()) { if (mol) mol.delete(); throw new Error('構造を読めない'); }
    var smiles = mol.get_smiles();
    mol.add_hs_in_place();
    var j = JSON.parse(mol.get_json());
    mol.delete();
    var m = j.molecules[0], dA = j.defaults.atom, dB = j.defaults.bond;
    var pick = function (o, k, d) { return o[k] === undefined ? d[k] : o[k]; };
    var atoms = m.atoms.map(function (a, i) {
      return { i: i, z: pick(a, 'z', dA), chg: pick(a, 'chg', dA), iso: pick(a, 'isotope', dA) || 0, arom: false, nbr: [] };
    });
    var bonds = m.bonds.map(function (b) { return { a: b.atoms[0], b: b.atoms[1], bo: pick(b, 'bo', dB) }; });
    var ext = (m.extensions || []).filter(function (e) { return e.name === 'rdkitRepresentation'; })[0];
    if (ext) {
      (ext.aromaticAtoms || []).forEach(function (i) { atoms[i].arom = true; });
      (ext.aromaticBonds || []).forEach(function (k) { bonds[k].bo = 1.5; });   // ケクレ構造の単・二重の違いで対称性を壊さない
    }
    bonds.forEach(function (b) { atoms[b.a].nbr.push({ to: b.b, bo: b.bo }); atoms[b.b].nbr.push({ to: b.a, bo: b.bo }); });
    return { smiles: smiles, atoms: atoms, bonds: bonds };
  }

  // 結合のつながりだけで決まる等価の組（色の細分化を、組の数が増えなくなるまで繰り返す）。
  // 立体は見ていない：CH2 の 2 つの H や gem-ジメチルは同じ組に入る。分かれうる組には splitShares を付ける。
  function classes(atoms) {
    var col = atoms.map(function (a) { return [a.z, a.chg, a.iso, a.arom ? 1 : 0, a.nbr.length].join('|'); });
    var n = 0;
    for (var it = 0; it < atoms.length + 2; it++) {
      var ids = {}, next = col.map(function (c) { if (!(c in ids)) ids[c] = Object.keys(ids).length; return ids[c]; });
      var k = Object.keys(ids).length;
      if (k === n) { col = next; break; }
      n = k;
      col = atoms.map(function (a, i) {
        return next[i] + '(' + a.nbr.map(function (b) { return b.bo + ':' + next[b.to]; }).sort().join(',') + ')';
      });
    }
    return col;   // 原子ごとの組の番号
  }

  // 結合の表だけから作る（RDKit を使わない道）。symbols: 元素記号の配列、bonds: [[a, b], …]（0 始まり）。結合の次数は見ない
  var Z = { H: 1, Li: 3, B: 5, C: 6, N: 7, O: 8, F: 9, Na: 11, Mg: 12, Al: 13, Si: 14, P: 15, S: 16, Cl: 17, K: 19, Fe: 26, Cu: 29, Zn: 30, Ge: 32, As: 33, Se: 34, Br: 35, Pd: 46, Sn: 50, Te: 52, I: 53, Pt: 78, Hg: 80 };
  function graphMol(symbols, bonds) {
    var atoms = symbols.map(function (s, i) { if (!Z[s]) throw new Error('表に無い元素: ' + s); return { i: i, z: Z[s], chg: 0, iso: 0, arom: false, nbr: [] }; });
    var bs = bonds.map(function (b) { atoms[b[0]].nbr.push({ to: b[1], bo: 1 }); atoms[b[1]].nbr.push({ to: b[0], bo: 1 }); return { a: b[0], b: b[1], bo: 1 }; });
    return { smiles: null, atoms: atoms, bonds: bs };
  }
  function analyze(R, input) { return build(readMol(R, input)); }
  function analyzeGraph(symbols, bonds) { return build(graphMol(symbols, bonds)); }

  function build(mol) {
    var A = mol.atoms, cls = classes(A);
    var isH = function (i) { return A[i].z === 1; };
    var heavyNbr = function (i) { return A[i].nbr.filter(function (b) { return !isH(b.to); }).map(function (b) { return b.to; }); };
    var hOn = function (i) { return A[i].nbr.filter(function (b) { return isH(b.to); }).map(function (b) { return b.to; }); };
    var exch = function (h) { var p = A[h].nbr[0] && A[A[h].nbr[0].to]; return !!p && (p.z === 7 || p.z === 8 || p.z === 16); };

    // 同じ原子に付いた 2 つの等価な枝（CH2 の H、gem-ジメチルなど）は、立体によっては別の信号になる
    // 環の中で同じ原子の両隣にある 2 つ（ベンゼン環のオルト位など）は、環の対称で等価なので数えない
    function linkedWithout(a, b, hub) {
      var seen = {}, q = [a]; seen[a] = seen[hub] = 1;
      while (q.length) {
        var x = q.pop();
        if (x === b) return true;
        A[x].nbr.forEach(function (n) { if (!seen[n.to]) { seen[n.to] = 1; q.push(n.to); } });
      }
      return false;
    }
    function gemPair(members) {
      if (members.length % 2) return false;
      var byHub = {};
      members.forEach(function (i) { A[i].nbr.forEach(function (b) { (byHub[b.to] = byHub[b.to] || []).push(i); }); });
      return Object.keys(byHub).some(function (hub) {
        var p = byHub[hub];
        return p.length === 2 && !linkedWithout(p[0], p[1], Number(hub));
      });
    }

    var groups = [], byClass = {};
    A.forEach(function (a) { (byClass[cls[a.i]] = byClass[cls[a.i]] || []).push(a.i); });
    Object.keys(byClass).forEach(function (c) {
      var mem = byClass[c], z = A[mem[0]].z;
      if (z === 6) {
        var nH = hOn(mem[0]).length;
        groups.push({ id: 'C' + (mem[0] + 1), nucleus: '13C', atoms: mem, count: mem.length, nH: nH, arom: A[mem[0]].arom,
          splitShares: mem.length >= 2 && gemPair(mem) ? [mem.length / 2, mem.length / 2] : null });
      } else if (z === 1) {
        var parents = [], seen = {};
        mem.forEach(function (h) { var p = A[h].nbr[0].to; if (!seen[p]) { seen[p] = 1; parents.push(p); } });
        var p0 = parents[0], perParent = mem.length / parents.length, ex = exch(mem[0]);
        // 隣の炭素に付いた H の数（3 結合のカップリングの一次近似）。交換する H とヘテロ原子越しは数えない
        var parts = [], total = 0;
        if (!ex) heavyNbr(p0).forEach(function (q) {
          if (A[q].z !== 6) return;
          var k = hOn(q).length;
          if (k) { parts.push({ atom: q + 1, n: k }); total += k; }
        });
        var split = null;
        if (!ex && A[p0].z === 6) {
          if (perParent === 2) split = [mem.length / 2, mem.length / 2];                       // CH2 の 2 つの H
          else if (parents.length >= 2 && gemPair(parents)) split = [mem.length / 2, mem.length / 2]; // gem-ジメチルなど
        }
        groups.push({ id: 'H' + (p0 + 1), nucleus: '1H', atoms: mem, count: mem.length, parents: parents.map(function (p) { return p + 1; }),
          on: A[p0].z === 6 ? 'C' : A[p0].z === 7 ? 'N' : A[p0].z === 8 ? 'O' : A[p0].z === 16 ? 'S' : 'X',
          kind: A[p0].z === 6 ? ['', 'CH', 'CH2', 'CH3'][perParent] || 'CHn' : 'XH', arom: A[p0].arom,
          exchangeable: ex, nbrH: { total: total, parts: parts }, mult: ex ? 'br' : (MULT[total] || 'm'), splitShares: split });
      }
    });
    groups.forEach(function (g) { g.atoms = g.atoms.map(function (i) { return i + 1; }); });
    groups.sort(function (a, b) { return a.nucleus === b.nucleus ? a.atoms[0] - b.atoms[0] : a.nucleus < b.nucleus ? 1 : -1; });
    return { smiles: mol.smiles, nAtoms: A.length, nHeavy: A.filter(function (a) { return a.z !== 1; }).length,
      atoms: A.map(function (a) { return { id: a.i + 1, z: a.z, arom: a.arom, cls: cls[a.i] }; }),
      bonds: mol.bonds.map(function (b) { return { a: b.a + 1, b: b.b + 1, bo: b.bo }; }), groups: groups };
  }

  return { analyze: analyze, analyzeGraph: analyzeGraph, MULT: MULT };
});
