# SPDX-License-Identifier: MIT
"""NMRNet++ の data.zip の中の NMRShiftDB2 の加工版（LMDB）→ 手元の表（JSONL、系統 sa）。

元の件には、元素・3D の座標・原子ごとの値・値のある原子の印しか無い（結合・SMILES・元の番号・溶媒・多重度は無い）。
結合は、座標の距離から決める（共有結合半径の和 + 0.40 Å 以内）。結合の次数は決めない。
価数が合わない件は外して、理由を数える。
  python -I -X utf8 convert_nmrnetpp_sa.py <data.zip を展開した data/nmrshiftdb2/All> <出力のフォルダ（ふつうは work）>
出力：<出力のフォルダ>/nmrshiftdb2_{train,valid}.jsonl
"""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lmdb, numpy as np, safe_pickle

RAD = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
       "Se": 1.20, "Br": 1.20, "I": 1.39, "Ge": 1.20, "As": 1.19, "Sn": 1.39, "Te": 1.38, "Li": 1.28, "Na": 1.66,
       "Mg": 1.41, "Al": 1.21, "K": 2.03, "Hg": 1.32, "Pt": 1.36, "Pd": 1.39, "Zn": 1.22, "Cu": 1.32, "Fe": 1.32}
MAXV = {"H": 1, "C": 4, "N": 4, "O": 3, "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 4, "Si": 4, "P": 5, "S": 6}

def bonds_of(atoms, xyz):
    r = np.array([RAD[a] for a in atoms]); d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    lim = r[:, None] + r[None, :] + 0.40
    ii, jj = np.where((d < lim) & (d > 0.4))
    return [(int(a), int(b)) for a, b in zip(ii, jj) if a < b]

src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
for split in ("train", "valid"):
    env = lmdb.open(os.path.join(src, split + ".lmdb"), subdir=False, readonly=True, lock=False, readahead=False, meminit=False)
    why = collections.Counter(); kept = 0; nuc = collections.Counter()
    with env.begin() as txn, open(os.path.join(out, f"nmrshiftdb2_{split}.jsonl"), "w", encoding="utf-8", newline="\n") as f:
        for k, v in txn.cursor():
            d = safe_pickle.loads(bytes(v)); atoms = list(d["atoms"]); key = bytes(k).decode()
            if any(a not in RAD for a in atoms): why["表に無い元素"] += 1; continue
            xyz = np.asarray(d["coordinates"], dtype=float); m = np.asarray(d["atoms_target_mask"]).astype(bool); t = np.asarray(d["atoms_target"], dtype=float)
            if xyz.shape != (len(atoms), 3) or not np.isfinite(xyz).all(): why["座標が壊れている"] += 1; continue
            if not np.abs(xyz).sum(): why["座標が全部 0"] += 1; continue
            b = bonds_of(atoms, xyz); deg = collections.Counter()
            for a_, b_ in b: deg[a_] += 1; deg[b_] += 1
            if any(deg[i] == 0 for i in range(len(atoms))) and len(atoms) > 1: why["結合の無い原子がある"] += 1; continue
            if any(a == "H" and deg[i] != 1 for i, a in enumerate(atoms)): why["H の結合が 1 本でない"] += 1; continue
            if any(deg[i] > MAXV.get(a, 6) for i, a in enumerate(atoms)): why["結合の数が価数を超える"] += 1; continue
            # つながっているか
            adj = collections.defaultdict(list)
            for a_, b_ in b: adj[a_].append(b_); adj[b_].append(a_)
            seen = {0}; st = [0]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in seen: seen.add(y); st.append(y)
            if len(seen) != len(atoms): why["2 つ以上の部分に分かれる"] += 1; continue
            els = {atoms[i] for i in np.where(m)[0]}
            if len(els) != 1 or not (els <= {"H", "C"}): why["値の付いた元素が H か C の 1 種類でない"] += 1; continue
            el = els.pop(); nuc[el] += 1; kept += 1
            f.write(json.dumps({"id": f"nmrnetpp_sa:{split}:{key}", "lineage": "sa", "split": split, "nucleus": "1H" if el == "H" else "13C",
                                "atoms": atoms, "bonds": b, "shifts": {str(int(i)): round(float(t[i]), 4) for i in np.where(m)[0]}}, ensure_ascii=False, separators=(",", ":")) + "\n")
    print(split, "採用", kept, dict(nuc), "除外", dict(why))
