# 予測器の学び直し（nmr-assign/train）

*English summary: tools and steps to rebuild the browser predictor (the "student") of nmr-assign from public downloads. The input is the NMRNet++ release on Zenodo (doi:10.5281/zenodo.18232165): its processed copy of nmrshiftdb2 (bonds are re-derived here from the 3D coordinates) and NMRNet++ teacher predictions, i.e. the released 5-model mean for the validation split and out-of-fold predictions for the training split, which you regenerate on a GPU with the released checkpoints. The student is a small 2D graph network fitted to both measured and teacher shifts plus a pairwise-difference term (a numpy/scipy trainer for CPU and an equivalent PyTorch trainer for GPU). It is exported as a float32 .bin plus a .json manifest that `../js/student.js` reads; `check_student.cjs` confirms that JS and Python agree, and `exp_joint3.cjs` counts how often the correct full assignment is among the top 30 candidates for 1,061 held-out structures. An optional step adds ShiftDB-Lit structures labelled only with NMRNet++ predictions. No data, weights or intermediate files are included. Code MIT; whatever you build from nmrshiftdb2 falls under the nmrshiftdb2 Database License.*

`weights/` の予測器（生徒）を、公開されているデータから作り直す道具と手順です。nmrshiftdb2 Database License の 4.7（変更点と作り方を機械で読める形で渡す）に当たる物として置いています。

データ・重み・途中の物は入っていません。自分でダウンロードしてください。入っているのは道具（Python・Node・bash）と、この説明だけです。

## 公開している重み

`student_rank_v3`：段 1〜8 の流れに、下の任意の段（ShiftDB-Lit の構造に教師の値を付けた件）を 3 割だけ足した物。段 7 は `NMR_LIT_FRAC=0.3 NMR_CACHE=student_cache_lit.npz python -X utf8 colab_student.py s4_192x8d_lit30_e300 cond=rank D=192 L=8 epochs=300 drop=0.05`（手元の GPU で約 44 分。ほかの学習と GPU を分け合った時）。

足さない作り（`student_rank_v2`。サイトの体験ページの 2026-12-05 の版）は、段 7 を `colab_student.py s2_192x8d_e300 cond=rank D=192 L=8 epochs=300 drop=0.05` にした物（Colab の T4 で 83 分）。

重みの目次（`../weights/*.json`）の `training` の欄に、学習の名前・使った道具・引数が入っています。

## 流れ

| 段 | 道具 | できる物（作業のフォルダの中） |
|---|---|---|
| 1 | `convert_nmrnetpp_sa.py` | `nmrshiftdb2_{train,valid}.jsonl`（1 行 1 件：id・核種・元素・結合・実測値） |
| 2 | `make_hfill.cjs` | `nmrshiftdb2_{train,valid}_hfill.jsonl`（¹H の値を、同じ炭素・等価な組の H に補った表） |
| 3 | `export_split.cjs` | `split_eval1061.json`（評価の 1,061 構造と、それを学習から外す分け方） |
| 4 | `align_teacher_pred.py` | `teacher_nmrnetpp_valid.jsonl`（valid の件の教師の値。配布物の 5 モデルの平均） |
| 5 | `oof_infer.sh` → `oof_export.py` → `build_teacher_train_oof.py`（GPU） | `teacher_nmrnetpp_train_oof.jsonl`（train の件の教師の値。その件を学習に使わなかったモデルの値だけ） |
| 6 | `student_train.py prep` | `student_cache.npz`（原子ごとの特徴・結合・実測値・教師の値） |
| 7 | `colab_student.py`（torch）か `student_train.py train`（numpy） | `student/<名前>/`（`weights.npz`・`result.json`・`pred.jsonl`・`log.txt`） |
| 8 | `student_export.py` | `models/<名前>.bin`・`.json`（`../js/student.js` が読む形） |
| 9 | `check_student.cjs` | JS と Python の予測の差（確かめ） |
| 10 | `exp_joint3.cjs` | 評価（全体の 30 位まで） |
| 11 | `export_env.cjs` | `models/env_base_v1.json`（基準の予測器の表。生徒が扱えない元素の近くだけで使う） |
| 任意 | `lit_teacher_build.py` → `lit_filter.cjs` → `student_prep_lit.py` | `student_cache_lit.npz`（ShiftDB-Lit の構造に教師の値だけを付けた件を足した表） |

## 要る物

- Python 3（numpy・scipy・lmdb。こちらは 3.14 で確かめた）。GPU の学習には torch も。
- Node 18 以上（`../js/` と同じ。こちらは 24 で確かめた）。
- 教師の train の値（段 5）を作るには、GPU と NMRNet++ の動く環境（下の「段 5」）。
- 場所：data.zip が 1.9 GB。使うのは、その中の 106 MB（`data/nmrshiftdb2/All`）です。任意の段では ShiftDB-Lit の 2 つ（342 MB・452 MB）も。

## 作業のフォルダ

データと途中の物は、作業のフォルダに置きます。環境変数 `NMR_WORK` で決めます。無い時は、この `train/` の中の `work/` です（`.gitignore` で外してあります）。

下のコマンドは、どれも `train/` で動かします。`NMR_WORK` を替えた時は、コマンドの中の `work` もそのフォルダに替えてください。Windows では `python -X utf8` を付けてください（日本語の表示のため）。`-I` は、作業のフォルダなどに置かれた同じ名前の `.py` を読まないための物です。`pip install --user` で入れた部品が見えなくなるので、その時は `-I` を外してください。

チェックポイントのフォルダ名は 130 字ほどあります。Windows では、作業のフォルダを短いパスに置いてください。

## ダウンロード

NMRNet++ の配布物（Zenodo、doi:10.5281/zenodo.18232165、v1・2026-01-18、CC BY 4.0。nmrshiftdb2 に由来する部分は nmrshiftdb2 Database License）。

| ファイル | 大きさ | 使う物 |
|---|---|---|
| `data.zip` | 1,942,805,949 バイト（md5 `60cc193fa856ca6fbf1a53010bacf573`、SHA-256 `a6a23990cef1f0c28f835a4fdc9a5437d9d2f2bb13c758c07b7dc10c887c5b73`） | `data/nmrshiftdb2/All/{train,valid}.lmdb`。任意の段で `data/ShiftDB-Lit/{C,H}/valid.lmdb` |
| `checkpoints.zip` | 4.9 GB（md5 `78cf3702a9a6307cec5d201a35608c21`） | 全部は取りません。`remote_zip.py` で中の要る物だけ取ります：¹³C・¹H の `mean.pkl`（valid への 5 モデルの平均の予測。904 kB・290 kB）。段 5 では 10 個のチェックポイント（各 571 MB）と `target_scaler.ss`。任意の段では `mean_unlabel.pkl`（33 MB・51 MB） |
| `weight.zip` | 111.9 MB（md5 `ce08d6a19971e1cae37d89ed9e90401d`） | 段 5 の `weight/dict.txt` だけ |

`remote_zip.py` は、zip の目次と要るファイルの分だけを HTTP の Range で取ります。`remote_zip.py list <URL> <名前に含む文字>` で中の一覧が見られます。

取った物の SHA-256（こちらで取った物）：

| 物 | SHA-256 |
|---|---|
| ¹³C の `mean.pkl` | `421b9a369a887b9e9be845847dc284f8848ba847f38232308455fa6bf047c44f` |
| ¹H の `mean.pkl` | `9daf2f8a438b2a48896baba3683f4a44ddb53cdafc3f5d28481946f4d6110a0a` |
| ¹³C の `mean_unlabel.pkl` | `12ac7528ab107ebf3ae6ca954223e8afb1f5f2e1d0df1b2e627088f31d4d582e` |
| ¹H の `mean_unlabel.pkl` | `a8f345ab9d97cc568851eb690cc6badbf9e6e91b3b2e2cf45a3c9a857bc08e6f` |

**pickle の扱い**：LMDB の中身と `mean.pkl`・`mean_unlabel.pkl` は pickle です。そのまま読むと、中に書かれた関数が動きます。ここの道具は `safe_pickle.py` で、numpy の配列と空の入れ物だけを許して読みます。取ったら、先に `pickle_scan.py` で中の名前を見てください。チェックポイント（`.pt`）と NMRNet++ の推論の出力は torch の pickle なので、段 5 の隔離した環境の中でだけ読みます。

## 作り直す手順

下は bash の書き方です。

```bash
cd models/nmr-assign/train
mkdir -p work/dl
Z=https://zenodo.org/records/18232165/files
CK_C=scratch_C_pretraining_molecular_unimol_large_atom_regloss_mae_lr_0.0004_bs1_4_bs2_16_wu_0.03_ep_10_wgt_16_T__ratio_4_16_20251004_182236
CK_H=scratch_H_pretraining_molecular_unimol_large_atom_regloss_mae_lr_0.0004_bs1_4_bs2_16_wu_0.03_ep_10_wgt_16_T__ratio_4_16_20250930_033837
```

### 段 1〜3：実測の表と評価の分け方

```bash
curl -L -o work/dl/data.zip "$Z/data.zip?download=1"
python -I zip_extract.py work/dl/data.zip work/dl data/nmrshiftdb2/All/
python -I -X utf8 convert_nmrnetpp_sa.py work/dl/data/nmrshiftdb2/All work
node make_hfill.cjs
node export_split.cjs
```

data.zip を全部取らない時は、`python -I -X utf8 remote_zip.py get "$Z/data.zip?download=1" work/dl data/nmrshiftdb2/All/train.lmdb data/nmrshiftdb2/All/valid.lmdb` でも同じ物が取れます。

- 加工版には結合が無いので、座標の距離（共有結合半径の和 + 0.40 Å）から決め直します。価数の合わない件・分かれた件は外します。出るのは train 31,690 件・valid 7,921 件（外すのは 48 件）。
- 加工版の ¹H の値は、元の nmrshiftdb2 で炭素に付いていた値を、その炭素の H の 1 つだけに載せています。`make_hfill.cjs` は、値を作らない範囲で残りの H に同じ値を補います（¹H の 12,779 件のうち 10,610 件、62,246 個の H）。
- 評価の構造：同じ構造で ¹³C と ¹H の両方の帰属がある 5,304 構造を並べ、5 つに 1 つの 1,061 構造。その構造と同じ「環境の集まり」（半径 5 の原子の環境の符号の集まり）を持つ件は、全部学習から外します（2,345 件）。残りの 37,266 件を、同じ印の件が同じ側に入るように、学習 90 %・途中の確かめ 5 %・幅の校正 5 % に分けます（`student_train.py` の中で）。

### 段 4：教師の値（valid）

```bash
python -I -X utf8 remote_zip.py get "$Z/checkpoints.zip?download=1" work/dl "$CK_C/mean.pkl" "$CK_H/mean.pkl"
python -I -X utf8 pickle_scan.py work/dl/checkpoints/$CK_C/mean.pkl work/dl/checkpoints/$CK_H/mean.pkl
python -I -X utf8 align_teacher_pred.py work/dl/data/nmrshiftdb2/All/valid.lmdb work/dl/checkpoints/$CK_C/mean.pkl work/dl/checkpoints/$CK_H/mean.pkl work/teacher_nmrnetpp_valid.jsonl
```

`mean.pkl` には、どの件のどの原子かの印がありません。LMDB の鍵の文字としての順（0, 1, 10, 100, …）で読み、実測値が一致することを確かめてから結び直します。合わなければ何も書かずに止まります。7,930 件、外れの平均は ¹³C 0.927・¹H 0.171 ppm（著者の記録と同じ）。

### 段 5：教師の値（train、GPU）

train の件の教師の値は、配布物にありません。配布物のチェックポイントで予測し直します。教師は train を 5 つに分けて、4 つで学習した 5 つのモデル（fold）です。train の件には、**その件を学習に使わなかった fold のモデルの値だけ**を使います。5 つの平均は、学習に使った件を含むので使いません。

要る物：

- GPU。こちらは NVIDIA L4（24 GB）、torch 2.9・CUDA 12.9 の環境で動かしました。1 つのモデルで train の全件が 18〜24 秒。10 個で数分です。
- NMRNet++ のコード（https://github.com/YongqiJin/NMRNetplusplus 、MIT。使ったのは 3ba8b9c）。
- Uni-Core（https://github.com/dptech-corp/Uni-Core 、MIT。使ったのは ace6fae）。入れずに `PYTHONPATH` で読みます。CUDA の部品が無くても動きます。
- pip で `lmdb rdkit tqdm joblib scikit-learn pandas tokenizers ml_collections`（後ろの 2 つは NMRNet++ の requirements に無いのに要ります）。
- 配布物から：checkpoints.zip の 10 個のチェックポイント（`$CK_C/` と `$CK_H/` の `cv_seed_42_fold_{0..4}/checkpoint_last.pt`、計 5.7 GB）と `target_scaler.ss`、weight.zip の `weight/dict.txt`、data.zip の `data/nmrshiftdb2/All/train.lmdb`。
- 取得は、場所によって毎秒 0.4 MB から 20 MB 以上まで大きく違いました。GPU を借りる時は、先に取っておくと安く済みます。

チェックポイントと LMDB は pickle なので、使い捨ての VM・コンテナで動かし、持ち出すのは `oof_export.py` が書く `jsonl.gz`（計 5 MB）だけにしてください。その環境へ写すのは `remote_zip.py`・`oof_infer.sh`・`oof_export.py` の 3 つです。

```bash
# GPU の環境で（上の Z・CK_C・CK_H を同じように決めておく）
git clone https://github.com/YongqiJin/NMRNetplusplus.git nmrnetpp
git clone https://github.com/dptech-corp/Uni-Core.git unicore
python3 -m pip install lmdb rdkit tqdm joblib scikit-learn pandas tokenizers ml_collections
python3 remote_zip.py get "$Z/data.zip?download=1" nmrnetpp data/nmrshiftdb2/All/train.lmdb
python3 remote_zip.py get "$Z/weight.zip?download=1" nmrnetpp weight/dict.txt
python3 remote_zip.py get "$Z/checkpoints.zip?download=1" ck "$CK_C/target_scaler.ss" "$CK_H/target_scaler.ss"
for f in 0 1 2 3 4; do python3 remote_zip.py get "$Z/checkpoints.zip?download=1" ck "$CK_C/cv_seed_42_fold_$f/checkpoint_last.pt" "$CK_H/cv_seed_42_fold_$f/checkpoint_last.pt"; done
NMRNETPP=nmrnetpp UNICORE=unicore CKPT=ck/checkpoints OUT=oof_out bash oof_infer.sh
python3 oof_export.py nmrnetpp/data/nmrshiftdb2/All/train.lmdb oof_out teacher_train_raw
```

- `oof_infer.sh`：NMRNet++ の `infer.py` は train を読めないので、train.lmdb を valid の名前で読ませます。torch 2.6 以降は `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1` が要ります（中で付けています）。
- `oof_export.py`：fold の分け方は NMRNet++ の `FoldLMDBDataset` と同じです（値のある件の数 n について、`np.random.seed(42)` の `permutation(n)` を `(n + 4) // 5` 個ずつに切る）。各モデルの外れを「学習に使わなかった件」と「使った件」で分けて出すので、分け方が合っているかが分かります（使った件のほうがはっきり小さい）。

できた `teacher_train_raw/{C,H}.jsonl.gz` を手元の `work/teacher_train_raw/` に置いて：

```bash
python -I -X utf8 build_teacher_train_oof.py
```

手元の表と、id・核種・値のある原子・実測値が一致することを確かめてから書きます。31,690 件。fold の外の値の外れは、こちらでは ¹³C 0.995・¹H 0.184 ppm でした。

### 段 6〜7：特徴の表と学習

```bash
python -I -X utf8 student_train.py prep                  # → work/student_cache.npz（39,611 件、数秒）
python -I -X utf8 student_train.py gradcheck             # 手で書いた勾配と数値微分の比べ（任意）
python -X utf8 colab_student.py s2_192x8d_e300 cond=rank D=192 L=8 epochs=300 drop=0.05   # GPU（torch）
python -I -X utf8 student_train.py train rank 60 rank    # CPU（numpy・scipy だけ。128×6・60 周）
```

- モデル：原子ごとの特徴 38 個（元素、結合の数、付いた H の数、重い原子の隣の数、環とその大きさ、環の結合の数、隣の O・N・ハロゲンの数）。結合次数・電荷・立体は使いません（元の表に無いため）。結合でつながる隣の和を足し込む層を L 回重ね、¹³C と ¹H に別々の頭を付けます。扱える元素は H・C・O・N・S・Cl・F・P です。
- 損失（`cond=rank`）：実測値と教師の値の両方に合わせ（両方ある原子は半分ずつ。Huber）、同じ分子の中で教師の値が 5 ppm 以内の ¹³C の対は、予測の差を教師の差に合わせる項も足します（近い信号の順序を取り違えにくくするため）。
- `colab_student.py` は torch 版です。形・重みの名前・分け方・損失は `student_train.py` と同じで、データの読み方は `student_train.py` をそのまま使います。違いは dropout（`drop=`）だけです（Adam・学習率の予定・勾配の切り詰めは同じ形）。Colab でも手元の GPU でも動きます。`student_rank_v2` の学習は、Colab の T4 で 83 分でした。
- `student_train.py train` は numpy・scipy だけで動きます。dropout はありません。128×6・60 周で、5 スレッドで約 32 分でした。
- どちらも、途中の確かめの件で最も良かった周の重みを残します。`pred.jsonl` には、評価・途中の確かめ・幅の校正の件の予測が入ります。

### 段 8〜9：ブラウザ用の書き出しと確かめ

```bash
python -I -X utf8 student_export.py s4_192x8d_lit30_e300 student_rank_v3   # → work/models/student_rank_v3.{bin,json}
node check_student.cjs student_rank_v3 s4_192x8d_lit30_e300                  # JS と Python の差
```

- 目次（`.json`）には、重みの並び・形、中心と幅、予測の幅（`scale`：幅の校正の件の外れの 68 % 点。¹³C、C に付く ¹H、それ以外の ¹H）、学習の記録が入ります。
- `check_student.cjs` は、`pred.jsonl` の全部の件を `../js/student.js` で予測し直し、原子ごとの差の最大を出します。2×10⁻³ ppm 未満で合格です（こちらでは 6,226 件で 7.3×10⁻⁵ ppm）。重みは `work/models/` から、無ければ `../weights/` から読みます。
- 学び直した重みを使う時は、Node なら `require('../js/nmr_assign.js').loadNode('work/models', 'student_rank_v3')`（同じフォルダに `env_base_v1.json` も置く）。`../weights/` を置き換える時は、`../js/nmr_assign.js` の重みの名前と `../tests/` の照合の値も合わせてください。

### 段 10：評価

```bash
QUICK=1 STUDENT=student_rank_v3 node exp_joint3.cjs work/out/eval_student_rank_v3.json
```

- 評価の 1,061 構造で、実測の信号を正解から作り（同じ値は 1 本）、帰属の案を探して、全部の組が正しい案が 30 位までに入る割合を数えます。HSQC は交差ピークを 15 % 欠かし、座標を揺らし、偽物を混ぜた物です（乱数の種は固定）。解く側は正解を見ません。
- 見る行は「1D だけ」と「組の形（正解を使わない）汚した」の 30 位まで。`QUICK=1` の時の「組の形（正解を使わない）理想」は測っていないので 0 と出ます。
- 公開している `student_rank_v3` では、全部で 76.7 %（814／1,061）と 80.0 %（849）、炭素の組が 11 以上の 206 構造では 34.5 %（71）と 55.8 %（115）。足さない作りの `student_rank_v2` は 806・843・65・108。2〜3 分かかります。
- 予測器の替え方：`STUDENT=<重みの名前>`（JS で予測）、`PRED=student/<学習の名前>/pred.jsonl`（学習側の予測。幅は校正の件から）、`TEACHER=1`（教師）。どれも付けないと、基準の予測器（環境の表）です。

### 段 11：基準の予測器の表

```bash
node export_env.cjs env_base_v1 2   # → work/models/env_base_v1.json
```

原子のまわりの並びの符号から、学習の件の値の中央値を引く表です（HOSE コードと同じ考え方）。生徒が扱えない元素（Br・I・Si・B など）から 6 結合以内の原子だけに使います。`../weights/env_base_v1.json` と同じ物ができます（出力の最後の sha256 の頭が `c0fc1b4acd0a7fac`）。

## 任意：ShiftDB-Lit の構造に教師の値を付けて足す

生徒を強くするための、蒸留の段です（2026-12-08〜）。NMRNet++ の配布物には、ShiftDB-Lit（文献から集めた構造）の valid に対する教師の予測（`mean_unlabel.pkl`）が入っています。その構造と教師の値を、教師の値だけの件として学習に足します。GPU で教師を動かす必要はありません。

```bash
python -I zip_extract.py work/dl/data.zip work/dl data/ShiftDB-Lit/C/valid.lmdb data/ShiftDB-Lit/H/valid.lmdb
python -I -X utf8 remote_zip.py get "$Z/checkpoints.zip?download=1" work/dl "$CK_C/mean_unlabel.pkl" "$CK_H/mean_unlabel.pkl"
python -I -X utf8 pickle_scan.py work/dl/checkpoints/$CK_C/mean_unlabel.pkl work/dl/checkpoints/$CK_H/mean_unlabel.pkl
python -I -X utf8 lit_teacher_build.py C work/dl/data/ShiftDB-Lit/C/valid.lmdb work/dl/checkpoints/$CK_C/mean_unlabel.pkl work/lit_C.jsonl
python -I -X utf8 lit_teacher_build.py H work/dl/data/ShiftDB-Lit/H/valid.lmdb work/dl/checkpoints/$CK_H/mean_unlabel.pkl work/lit_H.jsonl
node lit_filter.cjs work/lit_C.jsonl work/lit_H.jsonl
python -I -X utf8 student_prep_lit.py work/lit_C.jsonl work/lit_H.jsonl
NMR_LIT_FRAC=0.3 NMR_CACHE=student_cache_lit.npz python -X utf8 colab_student.py s4_192x8d_lit30_e300 cond=rank D=192 L=8 epochs=300 drop=0.05
```

- `lit_teacher_build.py`：結合は段 1 と同じ決め方です。生徒の扱えない元素を含む件・価数の合わない件は外します。
- `lit_filter.cjs`：評価の 1,061 構造と同じ環境の集まりを持つ件を外します。こちらでは ¹³C 140,799 件のうち 453 件、¹H 179,544 件のうち 490 件を外し、計 319,400 件を足しました。
- `student_prep_lit.py`：元の表（`student_cache.npz`）を先頭にそのまま置き、後ろに足します。足した件（id が `lit` で始まる）は、学習の側にだけ入ります。途中の確かめ・幅の校正・評価は、元の nmrshiftdb2 の件のままです。
- 足す割合は `NMR_LIT_FRAC`（既定 1）。`local_lit_runs.sh` は、上の最後の行を torch の入った手元の環境で回す道具です（`PYTHON` で python を指定）。
- 書き出し・確かめ・評価は、段 8〜10 と同じです。
- 足す割合の比べ（192×8、評価の件の原子ごとの外れ ¹³C／¹H）：足さない 300 周 1.092／0.140、全部（31.9 万件）を足して 40 周 1.133／0.145、1 割を足して 300 周 1.049／0.133、3 割を足して 300 周 1.039／0.129。全部を足すと、元の実測の件を見る回数が減って悪くなりました。公開している重みは、途中の確かめの件の外れで選んだ 3 割の物です（1 割の物との差は、帰属の評価では件数で ±4 ほどで、種の揺れの中）。種は 1 つだけです。

**ShiftDB-Lit の値を使わない理由**：ShiftDB-Lit の ¹H・¹³C の `atoms_target` は帰属ではありません。ピークの値を大きい順に原子へ並べただけの物です。値は学習に入れず、`mean_unlabel.pkl` の並びを確かめるためだけに見ます。使うのは構造（元素と座標）と教師の予測だけです。

## 同じにならない所

こちらの手元の物と、2026-12-08 に比べました。

- 段 1〜4・6・8・11 は、同じ入力から同じ物ができます（段 5 の `build_teacher_train_oof.py` も、同じ `teacher_train_raw` からは同じ物）。表は中身まで同じ、`split_eval1061.json` は作った時刻の欄だけが違います。段 8 は、公開している `student_rank_v3`（と `student_rank_v2`）の学習の結果から書き出すと、SHA-256 まで同じ `.bin` になります。段 11 の `env_base_v1.json` も SHA-256 まで同じです。
- 段 5 の GPU の予測は fp16 で動くので、少し揺れます（こちらの試運転では、配布物の予測との差が 1 原子で最大 0.15 ppm）。
- 段 7 の GPU の学習は、同じ引数でも毎回少し違います。公開している重みと同じ値にはなりません。種を替えた時の幅は、128×6 の 3 つの種で ¹³C の外れ 1.228〜1.249 ppm でした。
- 段 10 の探索には時間の上限（1 問 0.8〜2.4 秒）があります。遅い機械では打ち切りが増えて、数件ずれることがあります。

## ファイル

| ファイル | 中身 |
|---|---|
| `convert_nmrnetpp_sa.py` | 段 1。NMRNet++ の加工版の LMDB → 1 行 1 件の表。結合を座標から決める |
| `make_hfill.cjs` | 段 2。¹H の値を、同じ炭素・等価な組の H に補う |
| `export_split.cjs` | 段 3。評価の 1,061 構造と、同じ環境の件の印 |
| `align_teacher_pred.py` | 段 4。配布物の `mean.pkl` を、件と原子に結び直す |
| `oof_infer.sh` | 段 5（GPU の環境）。5 fold × ¹³C・¹H のモデルで train の全件を予測する |
| `oof_export.py` | 段 5（GPU の環境）。予測を件と原子に結び直し、fold を付けて `jsonl.gz` に書く |
| `build_teacher_train_oof.py` | 段 5。fold の外の値だけにして、手元の表と照らす |
| `student_train.py` | 段 6・7。特徴の表（`prep`）、勾配の確かめ（`gradcheck`）、numpy の学習（`train`） |
| `colab_student.py` | 段 7。torch の学習（同じモデル・同じ損失） |
| `student_export.py` | 段 8。ブラウザ用の `.bin` と目次の `.json` |
| `check_student.cjs` | 段 9。`../js/student.js` と学習側の予測の一致 |
| `exp_joint3.cjs` | 段 10。評価（`lib_exp/` の 2 つを使う） |
| `lib_exp/assign_hsqc.js`・`lib_exp/assign_bb.js` | 評価の道具だけが使う探索の写し（推論の `../js/assign.js` とは別） |
| `export_env.cjs` | 段 11。基準の予測器の表 |
| `lit_teacher_build.py` | 任意の段。ShiftDB-Lit の構造に `mean_unlabel.pkl` の教師の値を結び直す |
| `lit_filter.cjs` | 任意の段。評価の構造と同じ環境の件を外す |
| `student_prep_lit.py` | 任意の段。特徴の表に、教師の値だけの件を足す |
| `local_lit_runs.sh` | 任意の段。足した表で torch の学習を回す |
| `remote_zip.py` | zip の中の要る物だけを Range で取る |
| `zip_extract.py` | 手元の zip から、名前の前方一致で取り出す |
| `safe_pickle.py`・`pickle_scan.py` | pickle を、numpy の配列だけを許して読む／読まずに中の名前を見る |

入れていない物：データ・重み・途中の表・記録。GPU の VM・Colab を借りる・止めるための道具（使う所の事情に合わせて書いてください。要る物は段 5 と段 7 に書きました）。

## ライセンス

この中のプログラムは MIT（リポジトリの直下の `LICENSE`）です。nmrshiftdb2 から作った表・重み（この道具で作る物）は nmrshiftdb2 Database License（継承つき。直下の `LICENSE-DATA.md`）になります。公に配る時は、同じ条件と出所の表示（`../ATTRIBUTION.md`）を付けてください。NMRNet++ の配布物は CC BY 4.0、コードは MIT です。
