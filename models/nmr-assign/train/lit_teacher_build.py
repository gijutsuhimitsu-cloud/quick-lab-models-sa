# SPDX-License-Identifier: MIT
"""ShiftDB-Lit（NMRNet++ の data.zip の中、CC BY 4.0）の valid の構造に、配布物の教師の予測（checkpoints.zip の mean_unlabel.pkl）を
原子ごとに結び直して、生徒の学習用の表（JSONL）にする（2026-12-08）。

  python -I -X utf8 lit_teacher_build.py <C|H> <ShiftDB-Lit の <核種>/valid.lmdb> <mean_unlabel.pkl> <出力.jsonl>

使う物：構造（元素・座標 → 結合）と、教師（NMRNet++、NMRShiftDB2 で学習）の予測だけ。
**ShiftDB-Lit の化学シフトの値（atoms_target）は使わない**（帰属ではなく、ピークの値を大きい順に原子へ並べただけの物。README の「ShiftDB-Lit の値を使わない理由」）。
ただし配布物の並びの確かめのために、mean_unlabel.pkl の target と LMDB の atoms_target が一致するかだけは見る（学習には入れない）。
mean_unlabel.pkl の並びは、mean.pkl と同じく LMDB の鍵の文字としての順（0, 1, 10, 100, …）で、atoms_target_mask の付いた原子の並び。
結合は convert_nmrnetpp_sa.py と同じ決め方（共有結合半径の和 + 0.40 Å）。価数の合わない件・分かれた件は外す。
"""
import collections
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lmdb  # noqa: E402
import numpy as np  # noqa: E402
import safe_pickle  # noqa: E402

RAD = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
       "Se": 1.20, "Br": 1.20, "I": 1.39}
MAXV = {"H": 1, "C": 4, "N": 4, "O": 3, "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 4, "Si": 4, "P": 5, "S": 6}
STUDENT_ELEMS = {"H", "C", "O", "N", "S", "Cl", "F", "P"}


def bonds_of(atoms, xyz):
    r = np.array([RAD[a] for a in atoms]); d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    lim = r[:, None] + r[None, :] + 0.40
    ii, jj = np.where((d < lim) & (d > 0.4))
    return [(int(a), int(b)) for a, b in zip(ii, jj) if a < b]


def check(atoms, b):
    deg = collections.Counter()
    for a_, b_ in b:
        deg[a_] += 1; deg[b_] += 1
    if any(deg[i] == 0 for i in range(len(atoms))) and len(atoms) > 1:
        return "結合の無い原子がある"
    if any(a == "H" and deg[i] != 1 for i, a in enumerate(atoms)):
        return "H の結合が 1 本でない"
    if any(deg[i] > MAXV.get(a, 6) for i, a in enumerate(atoms)):
        return "結合の数が価数を超える"
    adj = collections.defaultdict(list)
    for a_, b_ in b:
        adj[a_].append(b_); adj[b_].append(a_)
    seen = {0}; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    if len(seen) != len(atoms):
        return "2 つ以上の部分に分かれる"
    return None


def main():
    nucl, lmdb_path, pkl, out = sys.argv[1:5]
    el = "C" if nucl == "C" else "H"
    m = safe_pickle.loads(open(pkl, "rb").read())
    tgt = np.asarray(m["target"], dtype=float).ravel(); prd = np.asarray(m["predict"], dtype=float).ravel()
    print("mean_unlabel", len(tgt), "原子", flush=True)
    env = lmdb.open(lmdb_path, subdir=False, readonly=True, lock=False, readahead=False, meminit=False)
    with env.begin() as txn:
        keys = [bytes(k) for k, _ in txn.cursor()]
    keys.sort(key=lambda k: k.decode())          # 文字としての順（cursor の順はバイト順なので、念のため並べ直す）
    why = collections.Counter(); pos = 0; kept = 0; mism = 0; n_atoms = 0
    with env.begin() as txn, open(out, "w", encoding="utf-8", newline="\n") as f:
        for k in keys:
            d = safe_pickle.loads(bytes(txn.get(k)))
            atoms = list(d["atoms"]); mask = np.asarray(d["atoms_target_mask"]).astype(bool)
            nm = int(mask.sum()); p = prd[pos:pos + nm]; t = tgt[pos:pos + nm]; pos += nm
            at = np.asarray(d["atoms_target"], dtype=float)[mask]
            if nm and not np.allclose(at, t, atol=1e-3):
                mism += 1; why["並びの確かめが合わない"] += 1; continue
            if any(a not in STUDENT_ELEMS for a in atoms):
                why["生徒の表に無い元素"] += 1; continue
            xyz = np.asarray(d["coordinates"], dtype=float)
            if xyz.shape != (len(atoms), 3) or not np.isfinite(xyz).all() or not np.abs(xyz).sum():
                why["座標が使えない"] += 1; continue
            b = bonds_of(atoms, xyz); w = check(atoms, b)
            if w:
                why[w] += 1; continue
            idx = np.where(mask)[0]
            pred = {str(int(i)): round(float(v), 3) for i, v in zip(idx, p) if atoms[int(i)] == el and np.isfinite(v)}
            if not pred:
                why["教師の値が無い"] += 1; continue
            f.write(json.dumps({"id": "lit%s:%s" % (nucl, k.decode()), "nucleus": "13C" if el == "C" else "1H", "atoms": atoms, "bonds": b,
                                "teacher": pred}, separators=(",", ":")) + "\n")
            kept += 1; n_atoms += len(pred)
    print("件", len(keys), "使う", kept, "教師の値の原子", n_atoms, "並びの残り", len(prd) - pos, "並びの食い違い", mism, flush=True)
    for w, c in why.most_common():
        print(" 外した:", w, c)
    if pos != len(prd):
        print("**注意：mean_unlabel の原子の数と LMDB の印の数が合わない**")


if __name__ == "__main__":
    main()
