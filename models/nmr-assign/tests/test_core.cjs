// SPDX-License-Identifier: MIT
// 部品（js/peaks.js・predict.js・core.js）のテスト。node tests/test_core.cjs
// 酢酸エチルの実測の値は Gottlieb ほか J. Org. Chem. 1997, 62, 7512（CDCl₃）：¹H 4.12 (q)・2.05 (s)・1.26 (t)、¹³C 171.36・60.49・21.04・14.19。
const fs = require('fs'), path = require('path');
const P = require('../js/peaks.js'), G = require('../js/molgroups.js'), S = require('../js/student.js'), PR = require('../js/predict.js'), C = require('../js/core.js');
let fail = 0;
const ok = (name, cond, info) => { if (!cond) fail++; console.log((cond ? 'ok   ' : 'NG   ') + name + (cond ? '' : '  ' + (info === undefined ? '' : typeof info === 'string' ? info : JSON.stringify(info)))); };
const M = path.join(__dirname, '../weights');
const student = S.load(JSON.parse(fs.readFileSync(path.join(M, 'student_rank_v3.json'), 'utf8')), fs.readFileSync(path.join(M, 'student_rank_v3.bin')));
const env = JSON.parse(fs.readFileSync(path.join(M, 'env_base_v1.json'), 'utf8'));

// ---- 信号の読み取り ----
let c = P.parseC('13C NMR (100 MHz, CDCl3) δ 171.36, 60.49 (CH2), 21.04 (CH3), 14.19 +');
ok('¹³C：論文の書き方（前置きを読み飛ばす）', c.signals.map(s => s.ppm).join() === '171.36,60.49,21.04,14.19', c.signals);
ok('¹³C：型の印（CH2・CH3・＋）', JSON.stringify(c.signals.map(s => s.cHallowed || null)) === '[null,[2],[3],[1,3]]', c.signals);
ok('¹³C：id は核の印＋値', c.signals[0].id === 'C171.36' && c.signals[3].id === 'C14.19');
c = P.parseC('30.1\n30.1\n−1.2 -\n999');
ok('¹³C：同じ値は id に b、負の値、下向き、範囲の外', c.signals.map(s => s.id).join() === 'C30.1,C30.1b,C-1.2' && c.signals[2].dept === 'down' && c.notes.length === 1, c);
let h = P.parseH('1H NMR (400 MHz, CDCl3) δ 4.12 (q, J = 7.1 Hz, 2H), 2.05 (s, 3H), 1.26 (t, J = 7.1 Hz, 3H)');
ok('¹H：論文の書き方（値・多重度・H の数）', JSON.stringify(h.signals.map(s => [s.ppm, s.mult, s.nH])) === '[[4.12,"q",2],[2.05,"s",3],[1.26,"t",3]]', h.signals);
h = P.parseH('7.35–7.25 (m, 5H), 3.70 (dd, J = 8.0, 4.2 Hz, 1H), 2.10 (br s, 1H)\n1.20 3H d');
ok('¹H：範囲は中心、dd は m、br s は br、括弧なしの書き方', JSON.stringify(h.signals.map(s => [s.ppm, s.mult, s.nH])) === '[[7.3,"m",5],[3.7,"m",1],[2.1,"br",1],[1.2,"d",3]]', h.signals);
ok('¹H：J の中の数字を信号にしない', h.signals.length === 4);
h = P.parseH('4.12 (2H), 2.05');
ok('¹H：H の数が一部だけ無い時の断り', h.notes.length === 1 && h.signals[1].nH === undefined, h);
let x = P.parseX('60.49 4.12 -\n2.05, 21.04 (CH3)\n1.26 14.19\nabc 1\n');
ok('HSQC：大きい方が ¹³C、向き、読めない行', JSON.stringify(x.signals.map(p => [p.c, p.h, p.phase || null])) === '[[60.49,4.12,"down"],[21.04,2.05,"up"],[14.19,1.26,null]]' && x.notes.length === 1, x);
ok('溶媒の残りの信号', P.solventHits('CDCl3', [{ id: 'a', ppm: 77.0 }, { id: 'b', ppm: 60 }], [{ id: 'c', ppm: 7.26 }]).join() === 'a,c');

// ---- 予測と組 ----
// 酢酸エチル CH3–CH2–O–C(=O)–CH3：原子 1 C（CH3）、2 C（CH2）、3 O、4 C（C=O）、5 C（CH3）、6 O
const ea = G.analyzeGraph(['C', 'C', 'O', 'C', 'C', 'O', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H'], [[0, 1], [1, 2], [2, 3], [3, 4], [3, 5], [0, 6], [0, 7], [0, 8], [1, 9], [1, 10], [4, 11], [4, 12], [4, 13]]);
const pe = PR.predict({ student }, ea), gid = id => pe.groups.filter(g => g.id === id)[0];
ok('予測：組ごとの値と幅（酢酸エチル）', pe.groups.length === 7 && gid('C4').pred > 165 && gid('C4').pred < 178 && gid('H2').pred > 3.8 && gid('H2').pred < 4.4 && gid('C1').scale === student.scale.c && gid('H1').scale === student.scale.hC, pe.groups.map(g => [g.id, +g.pred.toFixed(2)]));
ok('予測：扱える元素だけなら生徒', pe.unknown.length === 0 && pe.groups.every(g => g.by === 'student') && !pe.needEnv);
// 1-ブロモブタン Br–CH2–CH2–CH2–CH3 に、遠い枝を足した物：Br から 6 本以内は基準、外は生徒
const sym = ['Br', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C'], bd = []; for (let i = 0; i < 9; i++) bd.push([i, i + 1]);
let hn = sym.length; const addH = (i, k) => { for (let j = 0; j < k; j++) { sym.push('H'); bd.push([i, hn++]); } };
for (let i = 1; i <= 8; i++) addH(i, 2); addH(9, 3);
const bb = G.analyzeGraph(sym, bd);
const p0 = PR.predict({ student }, bb), p1 = PR.predict({ student, env }, bb), g1 = id => p1.groups.filter(g => g.id === id)[0];
ok('予測：扱えない元素があって基準の表が無ければ needEnv', p0.needEnv && p0.unknown.join() === '1' && p0.unknownSymbols.join() === 'Br');
ok('予測：Br から結合 6 本以内は基準、その外は生徒', g1('C2').by === 'env' && g1('C7').by === 'env' && g1('C8').by === 'student' && g1('C10').by === 'student' && !p1.needEnv, p1.groups.map(g => [g.id, g.by]));
ok('予測：基準に替えた原子も値と幅がある', isFinite(g1('C2').pred) && g1('C2').scale > 0 && g1('H2').by === 'env');

// ---- 問題の組み立てと探索 ----
const sig = { c: P.parseC('171.36, 60.49, 21.04, 14.19').signals, h: P.parseH('4.12 (q, 2H), 2.05 (s, 3H), 1.26 (t, 3H)').signals, x: [] };
let bl = C.buildBlocks(pe.groups, sig, C.emptyUser());
ok('1D：¹³C と ¹H の 2 つの問題', bl.blocks.map(b => b.id).join() === '13C,1H');
let rc = C.solveBlock(bl.blocks[0]), rh = C.solveBlock(bl.blocks[1]);
ok('1D ¹³C：1 位が正しい帰属', JSON.stringify(rc.solutions[0].a) === JSON.stringify({ C1: ['C14.19'], C2: ['C60.49'], C4: ['C171.36'], C5: ['C21.04'] }), rc.solutions[0].a);
ok('1D ¹H：1 位が正しい帰属', JSON.stringify(rh.solutions[0].a) === JSON.stringify({ H1: ['H1.26'], H2: ['H4.12'], H5: ['H2.05'] }), rh.solutions[0].a);
let mc = C.marginBlock(bl.blocks[0], rc.solutions[0], rc.stats.truncated), mk = C.marks(rc.solutions[0], mc, 4);
ok('余裕：全部の組に値が出る。カルボニルと OCH₂ は有力', Object.keys(mc.margin).length === 4 && mk.C4 && mk.C2 && !mc.unsure.length, mc);
ok('案の違い：2 位は 1 位と違う組がある', rc.solutions.length > 1 && C.diff(rc.solutions[1], rc.solutions[0]).length >= 1);
ok('その組の対応の一覧・その信号に入りうる組', C.alternatives(rc.solutions, 'C1')[0].signals.join() === 'C14.19' && C.candidatesOf(rc.solutions, 'C14.19')[0].group === 'C1');
// 固定・除外・不純物
let u = C.emptyUser(); u.fixed.C1 = ['C21.04'];
let r2 = C.solveBlock(C.buildBlocks(pe.groups, sig, u).blocks[0]);
ok('固定：C1 を 21.04 に固定すると、どの案もそうなる', r2.solutions.length && r2.solutions.every(s => s.a.C1.join() === 'C21.04'));
u = C.emptyUser(); u.excluded.push(['C1', 'C14.19']);
r2 = C.solveBlock(C.buildBlocks(pe.groups, sig, u).blocks[0]);
ok('除外：C1 と 14.19 の対応は、どの案にも出ない', r2.solutions.every(s => s.a.C1.indexOf('C14.19') < 0));
u = C.emptyUser(); u.fixed.C1 = [];
r2 = C.solveBlock(C.buildBlocks(pe.groups, sig, u).blocks[0]);
ok('固定：「観測されない」に固定', r2.solutions.every(s => s.a.C1.length === 0));
const sig2 = { c: P.parseC('171.36, 77.16, 60.49, 21.04, 14.19').signals, h: sig.h, x: [] };
u = C.emptyUser(); u.ignore['C77.16'] = 'solvent';
let b2 = C.buildBlocks(pe.groups, sig2, u).blocks[0]; r2 = C.solveBlock(b2);
ok('溶媒の印：その信号には誰も入らず、空の減点も付かない', C.unusedSignals(b2, r2.solutions[0]).join() === 'C77.16' && Math.abs(r2.solutions[0].cost - rc.solutions[0].cost) < 1e-9, [r2.solutions[0].cost, rc.solutions[0].cost]);

// ---- HSQC ----
const sigX = { c: sig.c, h: sig.h, x: P.parseX('60.49 4.12\n21.04 2.05\n14.19 1.26').signals };
bl = C.buildBlocks(pe.groups, sigX, C.emptyUser());
ok('HSQC：1 つの問題にまとまる', bl.blocks.length === 1 && bl.blocks[0].id === 'joint' && bl.blocks[0].unitOf.C2 === 'H2');
let rj = C.solveBlock(bl.blocks[0]);
ok('HSQC：1 位が正しい帰属（¹³C・¹H とも）、交差ピークは証拠に分かれる', rj.solutions[0].a.C2.join() === 'C60.49' && rj.solutions[0].a.H2.join() === 'H4.12' && rj.solutions[0].a.C4.join() === 'C171.36' && rj.solutions[0].a.H5.join() === 'H2.05' && rj.solutions[0].x.C2.join() === 'X60.49_4.12', rj.solutions[0]);
let mj = C.marginBlock(bl.blocks[0], rj.solutions[0], rj.stats.truncated);
ok('HSQC：余裕は炭素の組と H の組の両方に付く', mj.margin.C2 === mj.margin.H2 && mj.margin.C2 > 0 && mj.margin.C4 > 0, mj.margin);
u = C.emptyUser(); u.fixed.H1 = ['H2.05'];   // わざと、交差ピークの支えが無い組み合わせに固定する
bl = C.buildBlocks(pe.groups, sigX, u); rj = C.solveBlock(bl.blocks[0]);
ok('HSQC：H の組だけを固定（支えが無くても案が出る）', rj.solutions.length > 0 && rj.solutions.every(s => s.a.H1.join() === 'H2.05' && s.a.C1.length === 1), rj.solutions[0] && rj.solutions[0].a);
u = C.emptyUser(); u.fixed.C2 = ['C60.49']; u.excluded.push(['H2', 'H4.12']);
bl = C.buildBlocks(pe.groups, sigX, u); rj = C.solveBlock(bl.blocks[0]);
ok('HSQC：炭素の組を固定し、H の組から信号を除外', rj.solutions.length > 0 && rj.solutions.every(s => s.a.C2.join() === 'C60.49' && s.a.H2.indexOf('H4.12') < 0), rj.solutions[0] && rj.solutions[0].a);
u = C.emptyUser(); u.fixed.H2 = [];
bl = C.buildBlocks(pe.groups, sigX, u); rj = C.solveBlock(bl.blocks[0]);
ok('HSQC：H の組を「観測されない」に固定すると、単位ごと観測されない', rj.solutions.every(s => s.a.H2.length === 0 && s.a.C2.length === 0));
// DEPT の型は、HSQC つきでも効く：60.49 に「CH₃」の印を付けると、OCH₂（C2）をそこへ入れる案は型の減点（8）を受ける
const sigT = { c: P.parseC('171.36, 60.49 (CH3), 21.04, 14.19').signals, h: sig.h, x: sigX.x };
const rT = C.solveBlock(C.buildBlocks(pe.groups, sigT, C.emptyUser()).blocks[0]), r0 = C.solveBlock(C.buildBlocks(pe.groups, sigX, C.emptyUser()).blocks[0]);
ok('HSQC：¹³C の信号の型（DEPT）が合わないと、点が悪くなる', rT.solutions[0].cost > r0.solutions[0].cost + 3, [rT.solutions[0].cost, r0.solutions[0].cost]);
ok('HSQC：1 つの組に残す選択肢は 20（評価の道具と同じ）', C.DEFAULTS.jointMaxOptions === 20);
bl = C.buildBlocks(pe.groups, { c: sig.c, h: [], x: sigX.x }, C.emptyUser());
ok('HSQC：¹H の信号が無ければ 1D だけ（断りつき）', bl.blocks.map(b => b.id).join() === '13C' && bl.notes.length === 1);

// ---- 記録 ----
const state = { input: { structure: 'CCOC(C)=O', c13: '171.36, 60.49', h1: '4.12 (q, 2H)', hsqc: '', solvent: 'CDCl3', note: 'メモ, "引用"' }, smiles: 'CCOC(C)=O', user: C.emptyUser(), predictor: { name: 'student_rank_v3' }, result: null };
state.user.fixed.C1 = ['C14.19']; state.user.confirmed.C1 = true; state.user.notes.C2 = 'HMBC で確認';
const back = C.readRecord(JSON.stringify(C.makeRecord(state)));
ok('記録：書き出して読み戻すと同じ', JSON.stringify(back.input) === JSON.stringify(state.input) && JSON.stringify(back.user) === JSON.stringify(state.user), back);
let threw = 0; try { C.readRecord('{"format":"x"}'); } catch (e) { threw++; } try { C.readRecord('not json'); } catch (e) { threw++; }
ok('記録：違う物は読まない', threw === 2);
ok('CSV：カンマ・引用符・改行を包む', C.toCsv([['a', 'b,c', 'd"e', 'f\ng']]) === '﻿a,"b,c","d""e","f\ng"\r\n');

console.log(fail ? '\n失敗 ' + fail + ' 件' : '\n全部合った');
process.exit(fail ? 1 : 0);
