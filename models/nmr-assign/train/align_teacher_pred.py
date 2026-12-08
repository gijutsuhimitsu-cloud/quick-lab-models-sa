# SPDX-License-Identifier: MIT
"""NMRNet++ の配布物の mean.pkl（NMRShiftDB2 の valid に対する、5 つのモデルの平均の予測）を、原子ごとに結び直す。

mean.pkl は {target: [...], predict: [...]} の平たい並びで、どの件のどの原子かの印が無い。
valid.lmdb を鍵の並び（文字としての順）で読み、値の付いた原子（その核種）の target を並べた物と一致するかを確かめてから、同じ順で predict を割り振る。
一致しなければ何も書かずに止める。
  python -I -X utf8 align_teacher_pred.py <nmrshiftdb2/All/valid.lmdb> <C の mean.pkl> <H の mean.pkl> <出力の jsonl（ふつうは work/teacher_nmrnetpp_valid.jsonl）>
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lmdb  # noqa: E402
import numpy as np  # noqa: E402
import safe_pickle  # noqa: E402

lm, pc, ph, out = sys.argv[1:5]
mean = {"C": safe_pickle.loads(open(pc, "rb").read()), "H": safe_pickle.loads(open(ph, "rb").read())}
env = lmdb.open(lm, subdir=False, readonly=True, lock=False, readahead=False, meminit=False)
recs = []
with env.begin() as txn:
    for k, v in txn.cursor():
        d = safe_pickle.loads(bytes(v))
        m = np.asarray(d["atoms_target_mask"]).astype(bool)
        idx = np.where(m)[0]
        els = {d["atoms"][i] for i in idx}
        recs.append((int(bytes(k).decode()), els.pop() if len(els) == 1 else "?", idx, np.asarray(d["atoms_target"], dtype=float)[idx]))
if os.environ.get("ORDER") == "numeric":
    recs.sort(key=lambda r: r[0])   # 既定は LMDB の鍵の並び（文字としての順：0, 1, 10, 100, …）。Uni-Mol の読み方と同じ
pos = {"C": 0, "H": 0}
rows = []
worst = 0.0
for key, el, idx, tgt in recs:
    if el not in mean:
        print("値の付いた元素が 1 種類でない件", key)
        continue
    t = np.asarray(mean[el]["target"][pos[el]:pos[el] + len(idx)], dtype=float)
    if len(t) != len(idx):
        print("長さが足りない", el, key)
        sys.exit(1)
    diff = float(np.abs(t - tgt).max()) if len(idx) else 0.0
    worst = max(worst, diff)
    if diff > 1e-3:
        print("target が合わない", el, "件", key, "位置", pos[el], "差", diff)
        sys.exit(1)
    p = np.asarray(mean[el]["predict"][pos[el]:pos[el] + len(idx)], dtype=float)
    rows.append({"id": f"nmrnetpp_sa:valid:{key}", "nucleus": "13C" if el == "C" else "1H", "pred": {str(int(i)): round(float(x), 4) for i, x in zip(idx, p)}})
    pos[el] += len(idx)
for el in mean:
    if pos[el] != len(mean[el]["target"]):
        print("余り", el, pos[el], len(mean[el]["target"]))
        sys.exit(1)
with open(out, "w", encoding="utf-8", newline="\n") as f:
    for r in rows:
        f.write(json.dumps(r, separators=(",", ":")) + "\n")
print("一致した。件", len(rows), "原子 C", pos["C"], "H", pos["H"], "target の最大の差", worst)
for el in mean:
    t = np.asarray(mean[el]["target"], dtype=float)
    p = np.asarray(mean[el]["predict"], dtype=float)
    print(el, "MAE", round(float(np.abs(t - p).mean()), 4), "RMSE", round(float(np.sqrt(((t - p) ** 2).mean())), 4))
