# NMR の化学シフトの予測と帰属の候補（0.1）

*English summary: predicts ¹³C and ¹H chemical shifts for each group of equivalent atoms from a structure (SMILES or MOL), and ranks assignments of measured ¹³C, ¹H and HSQC peaks that are consistent as a whole (several candidates, best first, with a "margin" per group that says how firmly it is decided). A small 2D graph network (2.5 MB of weights) runs in the browser or Node with no build step and no server. Elements outside H, C, N, O, S, F, Cl, P fall back to an environment-table predictor within 6 bonds of the unknown atom. Typical atom errors on 1,061 held-out structures: ¹³C 1.04 ppm, ¹H 0.129 ppm. The correct full assignment is among the top 30 candidates for 814 of 1,061 structures with 1D spectra and 849 with HSQC added (simulated observations). Code MIT; weights derived from nmrshiftdb2 under the nmrshiftdb2 Database License (share-alike). Retraining tools are in `train/`.*

構造と、測った ¹³C・¹H（あれば HSQC）の信号から、「どの原子がどの信号か」の案を、全体として矛盾しない物だけ点の良い順に出します。帰属の作業の下書きと、見落としの確認に使う道具です。予測だけ（構造 → 原子の組ごとの化学シフトと幅）にも使えます。

## できること

- 構造（SMILES か MOL の中身）を、等価な原子の組に分ける（メチルの 3 つの H、ベンゼン環の対称な位置など）。組ごとに ¹³C・¹H の予測値と幅（学習に使っていない件の外れの 68 % 点）。
- 貼り付けた信号の一覧を読む（論文の書き方 `δ 4.12 (q, J = 7.1 Hz, 2H)` のまま。DEPT の型の印、HSQC の交差ピーク）。
- 帰属の案を、点の良い順に 30 まで。組ごとの「余裕」（1 位の案と、その組だけ別の帰属にした時のいちばん良い案の点の差）と、余裕が 4 以上の組の印（有力）。
- 利用者の条件：固定（この組はこの信号）・除外（この組にこの信号は入らない）・溶媒や不純物の印。
- 1 分子あたり数十ミリ秒〜十数秒（探索の大きさによる。上限は、案の探索 4 秒・余裕の計算 8 秒）。サーバーには何も送りません。

## 当たり方の目安

評価に使った 1,061 構造（nmrshiftdb2 の実測。学習と途中の確かめには、同じ原子の環境を持つ構造も含めて使っていない）での値です。

| 項目 | 値 |
|---|---|
| 原子ごとの外れの平均 ¹³C | 1.04 ppm |
| 原子ごとの外れの平均 ¹H | 0.129 ppm |
| 正しい帰属が全体の 30 位までに入る（1D の ¹³C と ¹H） | 814 / 1,061 |
| 同（HSQC を加えた時） | 849 / 1,061 |
| 同（炭素の組が 11 以上の 206 構造、1D／HSQC） | 71／115 |

HSQC の交差ピークは、正解から作った模擬の観測です（15 % が欠け、座標が揺れ、偽物が混ざる）。くわしくは [MODEL_CARD.md](MODEL_CARD.md)。

**向かない物**：立体（ジアステレオトピックな H の区別、E/Z、配座）は見ません。結合次数・電荷も入力に使いません（元素と結合のつながりだけ）。塩・金属錯体・高分子・常磁性の物は対象外です。溶媒は入力に無く、溶媒による違いは幅の中にまとめて入っています。最後は 2D NMR（HMBC など）や標品で確かめてください。

## 使い方

### Node（18 以上。ほかに入れる物はありません）

```js
const path = require('path');
const RD = path.resolve('vendor/rdkit');                                    // リポジトリの直下から
const RDKit = await require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) });
const M = require('./models/nmr-assign/js/nmr_assign.js').loadNode();       // weights/ を読む

const p = M.predict(RDKit, 'CCOC(C)=O');
p.groups;        // [{ id: 'C2', nucleus: '13C', atoms: [2], count: 1, pred: 60.4, scale: 1.13, by: 'student' }, …]

const r = M.assign(RDKit, 'CCOC(C)=O', {
  c13: '171.36, 60.49, 21.04, 14.19',
  h1: '4.12 (q, J = 7.1 Hz, 2H), 2.05 (s, 3H), 1.26 (t, J = 7.1 Hz, 3H)',
  hsqc: ''                                                                   // 「60.49 4.12」を 1 行に 1 つ
});
r.blocks[0].solutions[0].a;   // { C1: ['C14.19'], C2: ['C60.49'], … }  1 位の案（組の id → 信号の id。[] は観測されない）
r.blocks[0].margin.margin;    // 組ごとの余裕
r.blocks[0].marks;            // 余裕が 4 以上の組（有力）
```

全部を通した例：`node examples/node_example.cjs "CCOC(C)=O" "171.36, 60.49, 21.04, 14.19" "4.12 (q, 2H), 2.05 (s, 3H), 1.26 (t, 3H)"`。

組の id は、核の印と、組のいちばん小さい原子の番号です。番号は入力の重原子の並び（1 始まり）で、H は後ろに足します。信号の id は核の印と ppm の文字（`C171.36`・`H4.12`・`X60.49_4.12`）です。点（cost）は順位を付けるための値で、確率ではありません。

固定・除外・溶媒の印は `M.assign(RDKit, smiles, peaks, { user: { fixed: { C1: ['C21.04'] }, excluded: [['C2', 'C60.49']], ignore: { 'C77.16': 'solvent' } } })`。

### ブラウザ

```html
<script src="../../vendor/rdkit/RDKit_minimal.js"></script>
<script src="js/molgroups.js"></script>
<script src="js/student.js"></script>
<script src="js/envpred.js"></script>
<script src="js/predict.js"></script>
<script src="js/peaks.js"></script>
<script src="js/assign.js"></script>
<script src="js/hsqc.js"></script>
<script src="js/core.js"></script>
<script src="js/nmr_assign.js"></script>
<script>
  Promise.all([initRDKitModule({ locateFile: f => '../../vendor/rdkit/' + f }), NMRAssignModel.load('weights/')]).then(async ([RDKit, M]) => {
    let p = M.predict(RDKit, 'BrCCCC');
    if (p.needEnv) { await M.loadEnv(); p = M.predict(RDKit, 'BrCCCC'); }   // Br・I・Si・B などがある時だけ（4.6 MB）
  });
</script>
```

探索は数秒かかることがあるので、画面を止めたくない時は Worker の中で `NMRCore.solveBlock` を呼んでください（`examples/browser.html` は画面のスレッドで回す、いちばん短い例です）。

## 中身

| フォルダ | 中身 |
|---|---|
| `js/` | 推論と探索（MIT）。`molgroups.js`（構造 → 等価な原子の組）、`student.js`（予測器の計算）、`envpred.js`（基準の予測器：原子のまわりの並びの表を引く）、`predict.js`（組ごとの値と幅、予測器の切り替え）、`peaks.js`（信号の一覧の読み取り）、`assign.js`（帰属の探索）、`hsqc.js`（HSQC つきの問題の組み立て）、`core.js`（問題の分け方・余裕・記録）、`nmr_assign.js`（呼び出し口） |
| `weights/` | `student_rank_v3.json`・`.bin`（予測器の目次と float32 の重み）、`env_base_v1.json`（基準の予測器の表）。nmrshiftdb2 Database License |
| `tests/` | `node tests/check.cjs`：組の分け方、探索（総当たりとの照合）、予測器の計算（学習側の Python との一致）、呼び出し口 |
| `examples/` | Node とブラウザの、いちばん短い例 |
| `train/` | 学び直しの道具と手順（[train/README.md](train/README.md)） |

## ライセンス

プログラムは MIT（リポジトリの直下の `LICENSE`）。`weights/` の重みと表、`tests/` の照合用の値は nmrshiftdb2 Database License（継承つき。直下の `LICENSE-DATA.md`）。出典は [ATTRIBUTION.md](ATTRIBUTION.md)。
