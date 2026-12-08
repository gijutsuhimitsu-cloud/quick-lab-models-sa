# quick-lab-models-sa

[quick-lab-models](https://github.com/gijutsuhimitsu-cloud/quick-lab-models) の姉妹のリポジトリです。実験の前に見当をつけるための軽い予測モデルのうち、**継承つき（share-alike）のデータで学習した物**をこちらに置きます。

推論はブラウザ（クライアントサイド）か Node.js だけで動き、入力した構造や信号が外部のサーバーへ送られることはありません。予測には幅（確かさの目安）を付けていますが、実験前の目安です。最終的な判断は実測で行ってください。

*English summary: sister repository of quick-lab-models for lightweight models trained on share-alike data. The first model, `nmr-assign`, predicts ¹³C/¹H chemical shifts from a structure and ranks consistent assignments of measured ¹³C, ¹H and HSQC peaks, entirely in the browser or Node.js. Code is MIT; the weights and tables are derived from nmrshiftdb2 and are under the nmrshiftdb2 Database License (share-alike; software relying on them must be OSI-licensed when distributed publicly). Documentation is in Japanese.*

## 収録モデル

| モデル | 予測対象 | Version | 内容 |
|---|---|---|---|
| [models/nmr-assign](models/nmr-assign/) | 構造から ¹³C・¹H の化学シフト（原子の組ごとの値と幅）。実測の ¹³C・¹H・HSQC の信号に、全体として矛盾しない帰属の案を点の良い順に複数出す | 0.1 | 推論コード・重み・検証テスト・実行例・学び直しの道具 |

使い方と精度は [models/nmr-assign/README.md](models/nmr-assign/README.md)、作りと確かめは [MODEL_CARD.md](models/nmr-assign/MODEL_CARD.md) にあります。

## ライセンス

| 対象 | ライセンス |
|---|---|
| プログラム（`js/`・`train/`・`tests/`・`examples/`） | MIT（[LICENSE](LICENSE)） |
| 学習済みの重み・表（`weights/`）、照合用の値 | nmrshiftdb2 Database License（[LICENSE-DATA.md](LICENSE-DATA.md)） |
| 同梱の RDKit.js（`vendor/rdkit/`） | 本体は BSD 3-Clause。中の部品は `vendor/rdkit/THIRD_PARTY_NOTICES.md` |

**ここが quick-lab-models と違います**：重み・表は継承つきです。このリポジトリの重みに機能を頼るソフトを公に配る時は、OSI が承認したオープンソースのライセンスにすることが求められます。組織の中だけで使う場合は、公開の義務はありません。くわしくは [LICENSE-DATA.md](LICENSE-DATA.md)。

フォルダの形と決まりは、quick-lab-models の [docs/MODEL_LAYOUT.md](https://github.com/gijutsuhimitsu-cloud/quick-lab-models/blob/main/docs/MODEL_LAYOUT.md) にそろえています（違いは、データのライセンスが継承つきであることだけです）。

## 相談先

ローカルで動かせる HTML 一式が欲しい場合などは、[お問い合わせフォーム](https://gijutsu-himitsu.com/#contact)またはメール（contact@gijutsu-himitsu.com）からご相談ください。
