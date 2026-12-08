# SPDX-License-Identifier: MIT
"""教師（NMRNet++）の train への値を、fold の外の値だけにして、原子ごとの表にする（2026-12-02）。

入力：GPU の環境で oof_export.py が書いた <作業のフォルダ>/teacher_train_raw/{C,H}.jsonl.gz
      （1 行 = LMDB の 1 件：key・fold・idx・target・pred（原子ごとに 5 つの fold のモデルの値））
出力：<作業のフォルダ>/teacher_nmrnetpp_train_oof.jsonl
      （1 行 = {id: "nmrnetpp_sa:train:<key>", nucleus, fold, pred: {原子の番号: その件を学習に使わなかったモデルの値}}）
確かめ：手元の表（<作業のフォルダ>/nmrshiftdb2_train.jsonl）と、id・核種・値の付いた原子・実測値が一致すること。合わなければ何も書かずに止める。
  python -I -X utf8 build_teacher_train_oof.py
作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。
"""
import gzip
import json
import os
import sys

import numpy as np

SA = os.path.abspath(os.environ.get("NMR_WORK") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "work"))   # 作業のフォルダ
RAW = os.path.join(SA, "teacher_train_raw")
table = {}
with open(os.path.join(SA, "nmrshiftdb2_train.jsonl"), encoding="utf-8") as f:
    for line in f:
        r = json.loads(line)
        table[r["id"]] = r
rows, stats, skipped = [], {}, 0
for el, nuc in (("C", "13C"), ("H", "1H")):
    err_oof, err_mean, n_atoms, worst = [], [], 0, 0.0
    with gzip.open(os.path.join(RAW, el + ".jsonl.gz"), "rt", encoding="utf-8") as f:
        for line in f:
            d = json.loads(line)
            rid = "nmrnetpp_sa:train:" + d["key"]
            r = table.get(rid)
            if r is None:   # 手元の表を作る時に外した件（結合を作れなかった構造など。convert_nmrnetpp_sa.py）
                skipped += 1
                continue
            if r["nucleus"] != nuc:
                print("核種が違う", rid, nuc)
                sys.exit(1)
            sh = r["shifts"]
            if sorted(int(k) for k in sh) != sorted(d["idx"]):
                print("値の付いた原子が違う", rid)
                sys.exit(1)
            for i, t in zip(d["idx"], d["target"]):
                worst = max(worst, abs(sh[str(i)] - t))
            if worst > 2e-3:
                print("実測値が違う", rid, worst)
                sys.exit(1)
            p = np.asarray(d["pred"], dtype=float)
            oof = p[:, d["fold"]]
            t = np.asarray(d["target"], dtype=float)
            err_oof.append(np.abs(oof - t)); err_mean.append(np.abs(p.mean(axis=1) - t)); n_atoms += len(t)
            rows.append({"id": rid, "nucleus": nuc, "fold": d["fold"], "pred": {str(i): round(float(x), 4) for i, x in zip(d["idx"], oof)}})
    e = np.concatenate(err_oof)
    stats[nuc] = {"records": len(err_oof), "atoms": n_atoms, "oof_mae": round(float(e.mean()), 4), "oof_p68": round(float(np.quantile(e, 0.68)), 4),
                  "oof_p95": round(float(np.quantile(e, 0.95)), 4), "mean5_mae_in_sample": round(float(np.concatenate(err_mean).mean()), 4), "target_max_diff": worst}
out = os.path.join(SA, "teacher_nmrnetpp_train_oof.jsonl")
with open(out, "w", encoding="utf-8", newline="\n") as f:
    for r in rows:
        f.write(json.dumps(r, separators=(",", ":")) + "\n")
print("書いた", out, len(rows), "件")
print(json.dumps(stats, ensure_ascii=False, indent=1))
missing = sum(1 for k, r in table.items() if r["nucleus"] in ("13C", "1H")) - len(rows)
print("手元の train の表で、教師の値が付かなかった件", missing)
print("教師の側にあって、手元の表に無い件（外した構造）", skipped)
