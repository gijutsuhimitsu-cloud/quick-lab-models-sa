# SPDX-License-Identifier: MIT
"""生徒の特徴の表に、ShiftDB-Lit の教師だけの件を足す（2026-12-08）。

  python -I -X utf8 student_prep_lit.py <lit_C.jsonl> <lit_H.jsonl>   →  <作業のフォルダ>/student_cache_lit.npz
作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。先に student_train.py prep と lit_filter.cjs を済ませておく。

元の表（student_cache.npz、NMRShiftDB2 の実測＋教師）はそのまま先頭に置き、後ろに ShiftDB-Lit の件（id が lit で始まる）を足す。
足す件の実測（ylab）は全部 NaN、教師（ytea）は配布物の 5 モデルの平均（mean_unlabel.pkl）。
評価の 1,061 構造と同じ環境の印を持つ件は、lit_filter.cjs が外した（<作業のフォルダ>/lit_keep_ids.json）。ここでは、その一覧にある件だけを足す。
student_train.Data は、id が lit で始まる件を学習の側にだけ入れる（確かめ・校正・評価には入れない）。
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import student_train as ST  # noqa: E402


def main():
    t0 = time.time()
    keep = set(json.load(open(os.path.join(ST.SA, "lit_keep_ids.json"), encoding="utf-8"))["keep"])
    z = np.load(ST.CACHE)
    ids = [str(x) for x in z["ids"]]; nuc = list(z["nuc"]); X = [z["X"]]; EDG = [z["E"]]
    noff = list(z["noff"]); eoff = list(z["eoff"]); elem = [z["elem"]]; ylab = [z["ylab"]]; ytea = [z["ytea"]]
    n0 = len(ids); add = 0
    for fn in sys.argv[1:3]:
        with open(fn, encoding="utf-8") as f:
            for line in f:
                r = json.loads(line)
                if r["id"] not in keep:
                    continue
                atoms, bonds = r["atoms"], r["bonds"]
                k = 0 if r["nucleus"] == "13C" else 1
                X.append(ST.features(atoms, bonds)); EDG.append(np.asarray(bonds, dtype=np.int32).reshape(-1, 2))
                y = np.full(len(atoms), np.nan, dtype=np.float32); t = y.copy()
                for i, v in r["teacher"].items():
                    t[int(i)] = v
                ylab.append(y); ytea.append(t); elem.append(np.asarray([ST.ELEMS.index(a) for a in atoms], dtype=np.uint8))
                ids.append(r["id"]); nuc.append(k); noff.append(noff[-1] + len(atoms)); eoff.append(eoff[-1] + len(bonds))
                add += 1
                if add % 20000 == 0:
                    print(add, "件", round(time.time() - t0), "s", flush=True)
    out = os.path.join(ST.SA, "student_cache_lit.npz")
    np.savez_compressed(out, ids=np.asarray(ids), nuc=np.asarray(nuc, dtype=np.uint8), X=np.concatenate(X), E=np.concatenate(EDG), noff=np.asarray(noff), eoff=np.asarray(eoff),
                        elem=np.concatenate(elem), ylab=np.concatenate(ylab), ytea=np.concatenate(ytea))
    print("書いた", out, "元", n0, "件＋足した", add, "件、原子", noff[-1], round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
