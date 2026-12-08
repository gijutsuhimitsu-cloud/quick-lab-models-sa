# 重み・表のライセンス（継承つき）

*English: the trained weights and data tables in `models/*/weights/` and the reference values in `models/*/tests/` of this repository are derived from nmrshiftdb2. They contain information from nmrshiftdb2 (https://nmrshiftdb.org), which is made available here under the nmrshiftdb2 Database License (https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt). That licence is share-alike for derived databases and asks that software relying on the data be released under an OSI-approved open-source licence. If you need weights without these conditions, use the sister repository [quick-lab-models](https://github.com/gijutsuhimitsu-cloud/quick-lab-models) (CC BY 4.0 weights only).*

## 何に、どのライセンスか

| 対象 | ライセンス |
|---|---|
| プログラム（`js/`・`train/`・`tests/` と `examples/` のプログラム） | MIT（[LICENSE](LICENSE)） |
| 学習済みの重み・表（`models/*/weights/`）、照合用の値（`models/*/tests/` の JSON） | **nmrshiftdb2 Database License**（下の注意） |
| 同梱の RDKit.js（`vendor/rdkit/`） | 本体は BSD 3-Clause。中の部品は `vendor/rdkit/THIRD_PARTY_NOTICES.md` |
| 元の配布物（NMRNet++ の Zenodo の配布物） | CC BY 4.0（中の nmrshiftdb2 由来の記録は nmrshiftdb2 Database License） |

重み・表には、次の表示が付きます。

> Contains information from nmrshiftdb2 (https://nmrshiftdb.org), which is made available here under the nmrshiftdb2 Database License (https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt).

## 使う人が気をつけること（要点。正しくはライセンスの原文）

- 商用の利用はできます。
- このデータから作った物を公に使う時は、上の出所の表示を残してください。
- 重み・表を作り変えたデータベースとして公に使う時は、同じ nmrshiftdb2 Database License で使えるようにしてください（継承）。
- **このデータ（またはここの重み・表）に機能を頼るソフトを公に配る時は、OSI が承認したオープンソースのライセンスにする**ことが求められます。製品に組み込んで閉じたまま配りたい場合は、このリポジトリの重みは向きません。
- 組織の中だけで使う場合は、公の利用にあたりません（原文の 4.6）。

## なぜ別のリポジトリなのか

[quick-lab-models](https://github.com/gijutsuhimitsu-cloud/quick-lab-models) は「重みは CC BY 4.0、継承（SA）や非営利のデータは使わない、製品への組み込みも自由」と約束しています。帰属つきの NMR の実測を公に使える形で持っているデータベースは nmrshiftdb2 だけで、その条件は上のとおり継承つきです。約束を崩さないように、継承つきのデータで作ったモデルはこちらに分けました。

## 保証しないこと

重み・表は「そのまま」の状態で提供します。予測の正しさ、特定の目的への適合は保証しません。

これは事実の整理で、法律の意見ではありません。
