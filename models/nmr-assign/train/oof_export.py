# SPDX-License-Identifier: MIT
"""教師の予測を出した GPU の環境（oof_infer.sh を動かした所）で動かす：5 つの fold のモデルの予測（train の全件）を、原子ごとに結び直して、pickle でない形（jsonl.gz）に書く。
  python3 oof_export.py <nmrshiftdb2/All/train.lmdb> <oof_infer.sh の OUT（C_fold0 … H_fold4 がある所）> <出力の置き場（ふつうは <作業のフォルダ>/teacher_train_raw）>

・LMDB を鍵の並び（文字としての順。NMRNet++ の LMDBDataset と同じ）で読み、その核種に値のある件だけを残す（infer.py・学習と同じ絞り込み）。
・予測の並びがその順と合っているかを、target の一致で確かめる（合わなければ止める）。
・fold の分け方は、NMRNet++ の FoldLMDBDataset と同じ：絞り込んだ件数 n について np.random.seed(42) の permutation(n) を、(n + 4) // 5 個ずつ 5 つに切る。
  i 番目の切れ端が、fold i のモデルが学習に使わなかった件（検証用）。
・確かめ：各モデルの外れを「学習に使わなかった件」と「使った件」で分けて出す。分け方が合っていれば、使った件のほうがはっきり小さい。
・出力：<核種>.jsonl.gz の 1 行 = 1 件 {key, fold, idx（原子の番号、0 始まり）, target, pred（原子ごとに 5 つのモデルの値）}。
外から取った pickle（LMDB の中身、infer.py の出力）を、ここでは許す型を絞らずに読む（infer.py の出力は torch の型を含むため）。隔離した環境（使い捨ての VM・コンテナ）でだけ動かし、
持ち出すのは、この道具が書く jsonl.gz だけにする。
"""
import glob
import gzip
import json
import os
import pickle
import sys

import lmdb
import numpy as np

lm, outs, dest = sys.argv[1:4]
os.makedirs(dest, exist_ok=True)
EL = {"C": "C", "H": "H"}


def read_lmdb(el):
    env = lmdb.open(lm, subdir=False, readonly=True, lock=False, readahead=False, meminit=False)
    recs = []
    with env.begin() as txn:
        for k, v in txn.cursor():
            d = pickle.loads(bytes(v))
            m = np.asarray(d["atoms_target_mask"]).astype(bool).reshape(-1)
            atoms = list(d["atoms"])
            idx = np.array([i for i in np.where(m)[0] if atoms[i] == el], dtype=int)
            if len(idx) == 0:
                continue
            tgt = np.asarray(d["atoms_target"], dtype=float).reshape(-1)[idx]
            recs.append((bytes(k).decode(), idx, tgt))
    return recs


def flat(path, n_atoms):
    d = pickle.load(open(path, "rb"))
    pr, tg = [], []
    for b in d:
        p, t = np.asarray(b["predict"], dtype=float), np.asarray(b["target"], dtype=float)
        if "atoms_target_mask" in b:
            m = np.asarray(b["atoms_target_mask"]).astype(bool)
            if p.shape == m.shape:
                p, t = p[m], t[m]
        pr.append(p.reshape(-1)); tg.append(t.reshape(-1))
    pr, tg = np.concatenate(pr), np.concatenate(tg)
    print("   ", os.path.basename(os.path.dirname(path)), "先頭の束の鍵", sorted(d[0].keys()), "原子", len(pr), "（LMDB の側", n_atoms, "）")
    return pr, tg


for el in ["C", "H"]:
    recs = read_lmdb(el)
    n = len(recs)
    lens = np.array([len(r[1]) for r in recs]); start = np.concatenate([[0], np.cumsum(lens)]); total = int(start[-1])
    target = np.concatenate([r[2] for r in recs])
    np.random.seed(42); perm = np.random.permutation(n); avg = (n + 4) // 5
    fold = np.empty(n, dtype=int)
    for j, i in enumerate(perm):
        fold[i] = min(j // avg, 4)
    atom_fold = np.repeat(fold, lens)
    print(el, "件", n, "原子", total, "fold ごとの件数", np.bincount(fold).tolist(), "先頭の permutation", perm[:5].tolist())
    preds = np.full((total, 5), np.nan)
    for f in range(5):
        files = sorted(glob.glob(os.path.join(outs, f"{el}_fold{f}", "*.pkl")))
        if len(files) != 1:
            print("出力が 1 つでない", el, f, files); sys.exit(1)
        p, t = flat(files[0], total)
        if len(p) != total:
            print("原子の数が合わない", el, f, len(p), total); sys.exit(1)
        # target が LMDB と同じか（そのまま、または 1 次式で）
        d0 = float(np.abs(t - target).max())
        if d0 > 1e-2:
            a, b = np.polyfit(t, target, 1); d1 = float(np.abs(a * t + b - target).max())
            print("    target はそのままでは合わない（最大の差 %.4f）。1 次式 a=%.6f b=%.6f で %.4f" % (d0, a, b, d1))
            if d1 > 1e-2:
                print("並びが合わない", el, f); sys.exit(1)
            p = a * p + b
        preds[:, f] = p
        err = np.abs(p - target); out_m, in_m = atom_fold == f, atom_fold != f
        print("    fold %d のモデル：学習に使わなかった件の外れ MAE %.4f（原子 %d）、使った件 %.4f（原子 %d）" % (f, err[out_m].mean(), out_m.sum(), err[in_m].mean(), in_m.sum()))
    oof = preds[np.arange(total), atom_fold]; mean5 = preds.mean(axis=1)
    print(el, "fold の外の値 MAE %.4f RMSE %.4f ／ 5 つの平均（学習に使った件を含む）MAE %.4f" % (np.abs(oof - target).mean(), np.sqrt(((oof - target) ** 2).mean()), np.abs(mean5 - target).mean()))
    with gzip.open(os.path.join(dest, f"{el}.jsonl.gz"), "wt", encoding="utf-8", newline="\n") as fo:
        for i, (key, idx, tgt) in enumerate(recs):
            s = int(start[i])
            fo.write(json.dumps({"key": key, "fold": int(fold[i]), "idx": [int(x) for x in idx], "target": [round(float(x), 4) for x in tgt],
                                 "pred": [[round(float(x), 4) for x in preds[s + a]] for a in range(len(idx))]}, separators=(",", ":")) + "\n")
    print(el, "書いた", os.path.join(dest, f"{el}.jsonl.gz"), os.path.getsize(os.path.join(dest, f"{el}.jsonl.gz")), "バイト")
print("EXPORT_DONE")
