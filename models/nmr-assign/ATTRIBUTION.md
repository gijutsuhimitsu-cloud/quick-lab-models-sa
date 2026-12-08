# 出典（nmr-assign）

*English: the weights and tables in `weights/` contain information from nmrshiftdb2 (https://nmrshiftdb.org), which is made available here under the nmrshiftdb2 Database License (https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt). They were built from the NMRNet++ release (Zenodo, doi:10.5281/zenodo.18232165, CC BY 4.0) as described below.*

## 表示

> Contains information from nmrshiftdb2 (https://nmrshiftdb.org), which is made available here under the nmrshiftdb2 Database License (https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt).

## 使ったデータ

| データ | 作者・配布元 | ライセンス | 使い方 |
|---|---|---|---|
| nmrshiftdb2 の帰属つきの ¹³C・¹H の記録（NMRNet++ の配布物の中の加工版 `data/nmrshiftdb2/All`） | nmrshiftdb2（Kuhn, Schlörer ら）。加工は Jin ら（NMRNet++） | nmrshiftdb2 Database License（配布物は CC BY 4.0） | 実測の値として学習・評価。環境の表（`env_base_v1.json`）の値 |
| NMRNet++ の予測（配布物の `checkpoints.zip` の中の、5 つのモデルの予測の値。学習の重みそのものは配っていない） | Jin ら、Zenodo doi:10.5281/zenodo.18232165 | CC BY 4.0（モデルは nmrshiftdb2 で学習した物） | 生徒の学習の「教師」の値。学習の件には、その件を学習に使わなかった fold のモデルの値だけを使った |
| ShiftDB-Lit の構造（同じ配布物の `data/ShiftDB-Lit/C/valid.lmdb`・`H/valid.lmdb` の元素と座標） | Jin ら（文献から集めた構造） | CC BY 4.0 | 構造の 3 割（95,820 件）だけを使い、そこに NMRNet++ の予測（配布物の `mean_unlabel.pkl`）を付けて教師だけの件にした。**ShiftDB-Lit の化学シフトの値は使っていない**（帰属ではないため）。評価の構造と同じ環境の件は外した |

## こちらで変えたこと

- 加工版には結合が無いので、座標の距離（共有結合半径の和 + 0.40 Å）から結合を決め直した。価数の合わない記録・分かれた記録は外した。
- ¹H の値が炭素の H の 1 つにだけ載っている記録は、同じ炭素・等価な組の H に値を補った。
- 生徒（小さい 2D のグラフのモデル）を、実測の値と教師の値の両方に合わせ、近い ¹³C どうしの差も合わせる損失で学習した。幅は学習にも途中の確かめにも使っていない件の外れの 68 % 点。
- 作り方の手順は `train/README.md`（nmrshiftdb2 Database License の 4.7 の「変更の仕方を機械で読める形で」に当たる物として、道具と手順を同梱した）。

## 参考にした物（コード・データは使っていない）

- HOSE コードの考え方（Bremser, 1978）：環境の表の符号の作りの考え方だけ。
