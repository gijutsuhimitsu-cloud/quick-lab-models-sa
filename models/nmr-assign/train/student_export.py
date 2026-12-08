# SPDX-License-Identifier: MIT
"""生徒の重みを、ブラウザ用に書き出す（2026-12-02）。
  python -I -X utf8 student_export.py <学習の名前（<作業のフォルダ>/student/ の下）> <出力の名前> [出力のフォルダ（既定 <作業のフォルダ>/models）]
  例：python -I -X utf8 student_export.py s2_192x8d_e300 student_rank_v2
作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。
出力：<出力のフォルダ>/<出力の名前>.bin（float32・リトルエンディアンで、目次の順に並べた重み）と <出力の名前>.json（目次・形・中心と幅・予測の幅・学習の記録）。
予測の幅（scale）：校正の件（学習にも途中の確かめにも使っていない）の外れの 68 % 点。¹³C、C に付く ¹H、それ以外の ¹H。
"""
import hashlib
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import student_train as ST  # noqa: E402
SA = ST.SA   # 作業のフォルダ（NMR_WORK）

name, out = sys.argv[1], sys.argv[2]
src = os.path.join(SA, "student", name)
W = np.load(os.path.join(src, "weights.npz"))
L = sum(1 for k in W.files if k.startswith("Ws"))
order = ["W_in", "b_in"] + [x % l for l in range(L) for x in ("Ws%d", "Wn%d", "b%d")] + [x % k for k in (0, 1) for x in ("W1_%d", "b1_%d", "w2_%d", "b2_%d")]
assert sorted(order) == sorted(W.files)
blob, toc, off = [], [], 0
for k in order:
    a = np.ascontiguousarray(W[k], dtype="<f4")
    toc.append({"name": k, "shape": list(a.shape), "offset": off}); blob.append(a.tobytes()); off += a.size
blob = b"".join(blob)
# 予測の幅：校正の件の外れ
table = {}
for fn in ("nmrshiftdb2_train_hfill.jsonl", "nmrshiftdb2_valid_hfill.jsonl"):
    with open(os.path.join(SA, fn), encoding="utf-8") as f:
        for line in f:
            r = json.loads(line); table[r["id"]] = r
err = {"c": [], "hC": [], "hX": []}
with open(os.path.join(src, "pred.jsonl"), encoding="utf-8") as f:
    for line in f:
        o = json.loads(line)
        if o["part"] != "cal":
            continue
        r = table[o["id"]]; parent = {}
        for a, b in r["bonds"]:
            if r["atoms"][a] == "H": parent[a] = r["atoms"][b]
            if r["atoms"][b] == "H": parent[b] = r["atoms"][a]
        for i, v in r["shifts"].items():
            if i not in o["pred"]:
                continue
            cls = "c" if r["nucleus"] == "13C" else ("hC" if parent.get(int(i)) == "C" else "hX")
            err[cls].append(abs(o["pred"][i] - v))
scale = {k: round(float(np.quantile(np.asarray(v), 0.68)), 4) for k, v in err.items()}
res = json.load(open(os.path.join(src, "result.json"), encoding="utf-8"))
man = {"name": out, "made": __import__("datetime").date.today().isoformat(), "lineage": "sa（NMRShiftDB2 の実測と、NMRShiftDB2 で学習した NMRNet++ の予測から学習。継承つき・OSS で出す）",
       "format": "float32 little-endian", "elements": ST.ELEMS, "features": ST.F, "layers": L, "hidden": int(W["W_in"].shape[1]), "head": int(W["W1_0"].shape[1]),
       "norm": {"13C": list(ST.NORM[0]), "1H": list(ST.NORM[1])}, "scale": scale, "scale_note": "校正の件の外れの 68 % 点（ppm）", "scale_n": {k: len(v) for k, v in err.items()},
       "params": int(off), "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest(), "toc": toc,
       "training": {"condition": name, "best_epoch": res["best_epoch"], "test_mae_atoms": {"13C": round(res["test"]["0"]["mae"], 4), "1H": round(res["test"]["1"]["mae"], 4)}, "tool": res.get("tool", "train/student_train.py"), "kw": res.get("kw")}}
dst = sys.argv[3] if len(sys.argv) > 3 else os.path.join(SA, "models"); os.makedirs(dst, exist_ok=True)
open(os.path.join(dst, out + ".bin"), "wb").write(blob)
json.dump(man, open(os.path.join(dst, out + ".json"), "w", encoding="utf-8", newline="\n"), ensure_ascii=False, indent=1)
print("書いた", os.path.join(dst, out + ".bin"), len(blob), "バイト", "パラメータ", off, "幅", scale, {k: len(v) for k, v in err.items()})
