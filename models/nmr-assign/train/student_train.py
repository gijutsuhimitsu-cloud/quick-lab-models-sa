# SPDX-License-Identifier: MIT
"""生徒（ブラウザで動かす小さい 2D のグラフのモデル）の学習。numpy と scipy だけ（torch なし、CPU）。2026-12-02。

  python -I -X utf8 student_train.py prep                         特徴の表を作る（<作業のフォルダ>/student_cache.npz）
  python -I -X utf8 student_train.py gradcheck                    手で書いた勾配を、数値微分と比べる
  python -I -X utf8 student_train.py train <条件> [epochs] [名前] [D_=128 L_=6 bs=256 lr=2e-3 seed=0]  学習して、重みと予測を書く

作業のフォルダ：環境変数 NMR_WORK（無ければ、このファイルの隣の work）。
train と gradcheck は、環境変数 NMR_CACHE で特徴の表の名前を替えられる（例：student_cache_lit.npz。既定 student_cache.npz）。

条件：lab（実測だけ）／ tea（教師だけ）／ both（実測と教師）／ rank（both ＋ 同じ分子の近い ¹³C の対の差を教師に合わせる）
教師の値：train の件は fold の外の値（teacher_nmrnetpp_train_oof.jsonl）、valid の件は配布物の 5 モデルの平均（teacher_nmrnetpp_valid.jsonl）。
分け方：評価の 1,061 構造と同じ環境の件（split_eval1061.json の test_ids）は学習に使わない。残りを構造の印ごとに、学習 90 %・途中の確かめ 5 %・幅の校正 5 %。

モデル（ブラウザで同じ計算を書けるように単純にしてある）：
  入力：原子ごとの特徴 F 個（元素、結合の数、付いた H の数、重い原子の隣の数、環、環の大きさ、環の結合の数、隣の O・N・ハロゲンの数）。結合次数・電荷・立体は使わない（元の表に無い）。
  h0 = relu(x W_in + b_in)
  層 l = 1..L：h = (h + relu(h W_s + (A h) W_n + b)) / sqrt(2)      A は結合の隣接（重みなしの和）
  ¹³C の頭：C の原子に、relu(h W1 + b1) w2 + b2。¹H の頭：H の原子に、同じ形の別の重み。出力は (ppm − 中心) ÷ 幅。
出力：<作業のフォルダ>/student/<名前>/{weights.npz, result.json, log.txt, pred.jsonl}（pred.jsonl は test・確かめ・校正の件の、その核種の全原子の予測）
"""
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

SA = os.path.abspath(os.environ.get("NMR_WORK") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "work"))   # 作業のフォルダ
CACHE = os.path.join(SA, "student_cache.npz")
ELEMS = ["H", "C", "O", "N", "S", "Cl", "F", "P"]
NORM = {0: (100.0, 50.0), 1: (4.0, 2.5)}   # 核種（0 = ¹³C、1 = ¹H）ごとの中心と幅
DELTA = {0: 0.04, 1: 0.08}                 # Huber の折れ目（2 ppm、0.2 ppm）
F = 8 + 6 + 5 + 5 + 1 + 6 + 4 + 3
R2 = 1.4142135623730951   # python の数のまま使う（numpy の float64 の数を掛けると、float32 の表が float64 に上がる）


def features(atoms, bonds):
    n = len(atoms)
    nbr = [[] for _ in range(n)]
    for a, b in bonds:
        nbr[a].append(b); nbr[b].append(a)
    ring = [0] * n          # 原子を含む最小の環の大きさ（0 = 環でない）
    ringb = [0] * n         # 環の結合の数
    for a, b in bonds:
        if len(nbr[a]) < 2 or len(nbr[b]) < 2:
            continue
        # a–b を使わずに a から b へ行く最短の道（深さ 8 まで）
        dist = {a: 0}; q = [a]; found = 0
        while q and not found:
            nq = []
            for u in q:
                for v in nbr[u]:
                    if u == a and v == b:
                        continue
                    if v == b:
                        found = dist[u] + 2; break
                    if v not in dist and dist[u] < 7:
                        dist[v] = dist[u] + 1; nq.append(v)
                if found:
                    break
            q = nq
        if found:
            for x in (a, b):
                ringb[x] += 1
                ring[x] = found if ring[x] == 0 else min(ring[x], found)
    x = np.zeros((n, F), dtype=np.uint8)
    for i, s in enumerate(atoms):
        o = 0
        x[i, o + ELEMS.index(s)] = 1; o += 8
        d = len(nbr[i]); x[i, o + min(d, 5)] = 1; o += 6
        nh = sum(1 for j in nbr[i] if atoms[j] == "H"); x[i, o + min(nh, 4)] = 1; o += 5
        x[i, o + min(d - nh, 4)] = 1; o += 5
        x[i, o] = 1 if ring[i] else 0; o += 1
        if ring[i]:
            x[i, o + min(ring[i], 8) - 3] = 1
        o += 6
        x[i, o + {0: 0, 2: 1, 3: 2}.get(ringb[i], 3)] = 1; o += 4
        x[i, o] = min(3, sum(1 for j in nbr[i] if atoms[j] == "O"))
        x[i, o + 1] = min(3, sum(1 for j in nbr[i] if atoms[j] == "N"))
        x[i, o + 2] = min(3, sum(1 for j in nbr[i] if atoms[j] in ("F", "Cl")))
    return x


def prep():
    t0 = time.time()
    teacher = {}
    for fn in ("teacher_nmrnetpp_valid.jsonl", "teacher_nmrnetpp_train_oof.jsonl"):
        with open(os.path.join(SA, fn), encoding="utf-8") as f:
            for line in f:
                o = json.loads(line); teacher[o["id"]] = o["pred"]
    ids, nuc, X, EDG, noff, eoff, elem, ylab, ytea = [], [], [], [], [0], [0], [], [], []
    for fn in ("nmrshiftdb2_train_hfill.jsonl", "nmrshiftdb2_valid_hfill.jsonl"):
        with open(os.path.join(SA, fn), encoding="utf-8") as f:
            for line in f:
                r = json.loads(line)
                atoms, bonds = r["atoms"], r["bonds"]
                k = 0 if r["nucleus"] == "13C" else 1
                el = "C" if k == 0 else "H"
                X.append(features(atoms, bonds)); EDG.append(np.asarray(bonds, dtype=np.int32).reshape(-1, 2))
                y = np.full(len(atoms), np.nan, dtype=np.float32); t = y.copy()
                for i, v in r["shifts"].items():
                    if atoms[int(i)] == el:
                        y[int(i)] = v
                for i, v in teacher.get(r["id"], {}).items():
                    if atoms[int(i)] == el:
                        t[int(i)] = v
                ylab.append(y); ytea.append(t); elem.append(np.asarray([ELEMS.index(a) for a in atoms], dtype=np.uint8))
                ids.append(r["id"]); nuc.append(k); noff.append(noff[-1] + len(atoms)); eoff.append(eoff[-1] + len(bonds))
                if len(ids) % 10000 == 0:
                    print(len(ids), "件", round(time.time() - t0), "s", flush=True)
    np.savez_compressed(CACHE, ids=np.asarray(ids), nuc=np.asarray(nuc, dtype=np.uint8), X=np.concatenate(X), E=np.concatenate(EDG), noff=np.asarray(noff), eoff=np.asarray(eoff),
                        elem=np.concatenate(elem), ylab=np.concatenate(ylab), ytea=np.concatenate(ytea))
    print("書いた", CACHE, len(ids), "件", noff[-1], "原子", round(time.time() - t0), "s")


class Data:
    def __init__(self):
        z = np.load(CACHE)
        self.ids = [str(x) for x in z["ids"]]; self.nuc = z["nuc"].astype(int); self.X = z["X"]; self.E = z["E"]; self.noff = z["noff"]; self.eoff = z["eoff"]
        self.elem = z["elem"]; self.ylab = z["ylab"]; self.ytea = z["ytea"]
        sp_ = json.load(open(os.path.join(SA, "split_eval1061.json"), encoding="utf-8"))
        idx = {s: i for i, s in enumerate(self.ids)}
        self.test = np.asarray(sorted(idx[s] for s in sp_["test_ids"]))
        hashes = sorted({h for _, h in sp_["rest"]})
        rng = np.random.RandomState(0); u = rng.rand(len(hashes)); side = {h: (1 if x < 0.05 else 2 if x < 0.10 else 0) for h, x in zip(hashes, u)}
        part = {0: [], 1: [], 2: []}
        for s, h in sp_["rest"]:
            part[side[h]].append(idx[s])
        # 2026-12-08：ShiftDB-Lit の教師だけの件（id が lit で始まる。student_prep_lit.py）は学習の側にだけ入れる。
        # 足す割合は環境変数 NMR_LIT_FRAC（既定 1）。元の表（student_cache.npz）には無いので、前の学習と同じ動きになる。
        lit = [i for i, s in enumerate(self.ids) if s.startswith("lit")]
        frac = float(os.environ.get("NMR_LIT_FRAC", "1"))
        if lit and frac < 1:
            lit = sorted(np.random.RandomState(1).choice(lit, int(len(lit) * frac), replace=False).tolist())
        part[0].extend(lit)
        self.n_lit = len(lit)
        self.train, self.val, self.cal = (np.asarray(part[k]) for k in (0, 1, 2))

    def batch(self, recs, dtype=np.float32, want_pairs=False):
        ns = [self.noff[r + 1] - self.noff[r] for r in recs]
        start = np.concatenate([[0], np.cumsum(ns)])
        gi = np.concatenate([np.arange(self.noff[r], self.noff[r + 1]) for r in recs])
        x = self.X[gi].astype(dtype); x[:, -3:] /= 3.0
        e = np.concatenate([self.E[self.eoff[r]:self.eoff[r + 1]] + start[i] for i, r in enumerate(recs)])
        n = int(start[-1])
        A = sp.csr_matrix((np.ones(2 * len(e), dtype=dtype), (np.concatenate([e[:, 0], e[:, 1]]), np.concatenate([e[:, 1], e[:, 0]]))), shape=(n, n))
        nucs = np.repeat(self.nuc[recs], ns)
        el = self.elem[gi]
        out = {"x": x, "A": A, "n": n, "start": start, "gi": gi}
        for k in (0, 1):
            m, s = NORM[k]
            rows = np.where((nucs == k) & (el == (1 if k == 0 else 0)))[0]   # ¹³C の件の C、¹H の件の H
            out["rows%d" % k] = rows
            out["ylab%d" % k] = ((self.ylab[gi[rows]] - m) / s).astype(dtype)
            out["ytea%d" % k] = ((self.ytea[gi[rows]] - m) / s).astype(dtype)
        if want_pairs:   # 同じ件の中の、教師の値が近い ¹³C の対（5 ppm 以内）。rows0 の中の位置で持つ
            rows, t = out["rows0"], out["ytea0"]
            rec_of = np.searchsorted(start, rows, side="right") - 1
            pi, pj = [], []
            bounds = np.flatnonzero(np.diff(rec_of)) + 1
            for seg in np.split(np.arange(len(rows)), bounds):
                ok = seg[np.isfinite(t[seg])]
                if len(ok) < 2:
                    continue
                d = np.abs(t[ok][:, None] - t[ok][None, :])
                a, b = np.where(np.triu(d < 5.0 / NORM[0][1], 1))
                pi.append(ok[a]); pj.append(ok[b])
            out["pi"] = np.concatenate(pi) if pi else np.zeros(0, dtype=int); out["pj"] = np.concatenate(pj) if pj else np.zeros(0, dtype=int)
        return out


def init(D=128, L=6, HD=64, seed=0, dtype=np.float32):
    rng = np.random.RandomState(seed)
    g = lambda a, b, s=1.0: (rng.randn(a, b) * s * np.sqrt(2.0 / a)).astype(dtype)
    P = {"W_in": g(F, D), "b_in": np.zeros(D, dtype)}
    for l in range(L):
        P["Ws%d" % l] = g(D, D, 0.5); P["Wn%d" % l] = g(D, D, 0.35); P["b%d" % l] = np.zeros(D, dtype)
    for k in (0, 1):
        P["W1_%d" % k] = g(D, HD); P["b1_%d" % k] = np.zeros(HD, dtype); P["w2_%d" % k] = g(HD, 1, 0.5); P["b2_%d" % k] = np.zeros(1, dtype)
    return P


def n_layers(P):
    return sum(1 for k in P if k.startswith("Ws"))


def forward(P, b, keep=False):
    L = n_layers(P); c = {}
    z0 = b["x"] @ P["W_in"] + P["b_in"]; h = np.maximum(z0, 0)
    c["z0"] = z0; c["h"] = [h]; c["ah"] = []; c["z"] = []
    r2 = R2
    for l in range(L):
        ah = b["A"] @ h
        z = h @ P["Ws%d" % l] + ah @ P["Wn%d" % l] + P["b%d" % l]
        h = (h + np.maximum(z, 0)) / r2
        if keep:
            c["ah"].append(ah); c["z"].append(z); c["h"].append(h)
    out = {}
    for k in (0, 1):
        rows = b["rows%d" % k]
        hk = h[rows]; u = hk @ P["W1_%d" % k] + P["b1_%d" % k]; o = np.maximum(u, 0)
        out[k] = (o @ P["w2_%d" % k] + P["b2_%d" % k]).reshape(-1)
        if keep:
            c["hk%d" % k] = hk; c["u%d" % k] = u; c["o%d" % k] = o
    c["hL"] = h
    return out, c


def huber(d, delta):
    a = np.abs(d)
    return np.where(a <= delta, 0.5 * d * d / delta, a - 0.5 * delta), np.clip(d / delta, -1, 1)


def loss_grad(P, b, cond, lam=0.5):
    """損失と勾配。cond：lab／tea／both／rank。核種ごとに、その束の原子の数で割る。
    both・rank：実測と教師を半々。教師の値の無い原子（補った H など）は実測だけで重み 1。"""
    out, c = forward(P, b, keep=True)
    loss = 0.0; dout = {}
    for k in (0, 1):
        p = out[k]; nrm = max(1, len(p)); g = np.zeros(len(p), dtype=np.float64)
        yl, yt = b["ylab%d" % k], b["ytea%d" % k]; ml, mt = np.isfinite(yl), np.isfinite(yt)
        if cond == "lab":
            terms = [(yl, ml, np.ones(len(p)))]
        elif cond == "tea":
            terms = [(yt, mt, np.ones(len(p)))]
        else:
            terms = [(yl, ml, np.where(mt, 0.5, 1.0)), (yt, mt, np.full(len(p), 0.5))]
        for y, m, w in terms:
            d = np.where(m, p - np.where(m, y, 0), 0)
            l, dl = huber(d, DELTA[k])
            loss += float((l * w * m).sum()) / nrm; g += dl * w * m / nrm
        dout[k] = g
    if cond == "rank" and len(b.get("pi", [])):   # 同じ件の近い ¹³C の対：予測の差を、教師の差に合わせる
        p, t = out[0], b["ytea0"]; pi, pj = b["pi"], b["pj"]
        d = (p[pi] - p[pj]) - (t[pi] - t[pj])
        l, dl = huber(d, DELTA[0]); npair = len(pi)
        loss += lam * float(l.sum()) / npair
        gr = lam * dl / npair
        np.add.at(dout[0], pi, gr); np.add.at(dout[0], pj, -gr)
    for k in (0, 1):
        dout[k] = dout[k].astype(c["hL"].dtype)
    # 逆向き
    G = {}; L = n_layers(P); dh = np.zeros_like(c["hL"])
    for k in (0, 1):
        do = dout[k][:, None] * P["w2_%d" % k].T
        G["w2_%d" % k] = c["o%d" % k].T @ dout[k][:, None]; G["b2_%d" % k] = np.asarray([dout[k].sum()], dtype=dh.dtype)
        du = do * (c["u%d" % k] > 0)
        G["W1_%d" % k] = c["hk%d" % k].T @ du; G["b1_%d" % k] = du.sum(0)
        np.add.at(dh, b["rows%d" % k], du @ P["W1_%d" % k].T)
    r2 = R2
    for l in range(L - 1, -1, -1):
        dh = dh / r2
        dz = dh * (c["z"][l] > 0)
        h_prev = c["h"][l]
        G["Ws%d" % l] = h_prev.T @ dz; G["Wn%d" % l] = c["ah"][l].T @ dz; G["b%d" % l] = dz.sum(0)
        dh = dh + dz @ P["Ws%d" % l].T + b["A"].T @ (dz @ P["Wn%d" % l].T)
    dz0 = dh * (c["z0"] > 0)
    G["W_in"] = b["x"].T @ dz0; G["b_in"] = dz0.sum(0)
    return loss, G, out


def gradcheck():
    D = Data(); recs = np.concatenate([D.train[D.nuc[D.train] == 0][:3], D.train[D.nuc[D.train] == 1][:3]])
    for cond in ("lab", "both", "rank"):
        b = D.batch(recs, dtype=np.float64, want_pairs=True)
        P = init(D=12, L=3, HD=8, seed=1, dtype=np.float64)
        loss, G, _ = loss_grad(P, b, cond)
        rng = np.random.RandomState(0); worst = 0.0
        for name in P:
            for _ in range(4):
                i = tuple(rng.randint(0, s) for s in P[name].shape)
                old = P[name][i]; eps = 1e-6
                P[name][i] = old + eps; lp = loss_grad(P, b, cond)[0]
                P[name][i] = old - eps; lm = loss_grad(P, b, cond)[0]
                P[name][i] = old
                num = (lp - lm) / (2 * eps); ana = G[name][i]
                worst = max(worst, abs(num - ana) / max(1e-8, abs(num) + abs(ana)))
        print(cond, "損失", round(loss, 6), "勾配の食い違いの最大（相対）", "%.2e" % worst)


def evaluate(P, D, recs, bs=1024):
    err = {0: [], 1: []}; errt = {0: [], 1: []}
    for i in range(0, len(recs), bs):
        b = D.batch(recs[i:i + bs]); out, _ = forward(P, b)
        for k in (0, 1):
            y = b["ylab%d" % k]; m = np.isfinite(y)
            err[k].append(np.abs(out[k][m] - y[m]) * NORM[k][1])
            t = b["ytea%d" % k]; m2 = m & np.isfinite(t)
            errt[k].append(np.abs(t[m2] - y[m2]) * NORM[k][1])
    r = {}
    for k in (0, 1):
        e = np.concatenate(err[k]); et = np.concatenate(errt[k])
        r[k] = {"mae": float(e.mean()), "p68": float(np.quantile(e, 0.68)), "p95": float(np.quantile(e, 0.95)), "n": int(len(e)), "teacher_mae": float(et.mean()) if len(et) else None}
    return r


def train(cond, epochs=40, name=None, D_=128, L_=6, bs=256, lr=2e-3, seed=0):
    name = name or cond
    out_dir = os.path.join(SA, "student", name); os.makedirs(out_dir, exist_ok=True)
    log = open(os.path.join(out_dir, "log.txt"), "w", encoding="utf-8")

    def say(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
    D = Data(); P = init(D=D_, L=L_, seed=seed)
    say("条件", cond, "学習", len(D.train), "確かめ", len(D.val), "校正", len(D.cal), "test", len(D.test), "パラメータ", sum(v.size for v in P.values()), "D", D_, "L", L_)
    M = {k: np.zeros_like(v) for k, v in P.items()}; V = {k: np.zeros_like(v) for k, v in P.items()}
    rng = np.random.RandomState(seed); step = 0; best = None; t0 = time.time()
    nb = int(np.ceil(len(D.train) / bs)); total = epochs * nb
    for ep in range(epochs):
        perm = rng.permutation(D.train); run = 0.0
        for i in range(nb):
            b = D.batch(perm[i * bs:(i + 1) * bs], want_pairs=(cond == "rank"))
            loss, G, _ = loss_grad(P, b, cond); run += loss; step += 1
            gn = np.sqrt(sum(float((g.astype(np.float64) ** 2).sum()) for g in G.values())); clip = min(1.0, 5.0 / (gn + 1e-12))
            cur = lr * (0.05 + 0.95 * 0.5 * (1 + np.cos(np.pi * step / total))) * min(1.0, step / 200.0)
            for k in P:
                g = G[k].astype(np.float32) * clip
                if k[0] == "W":
                    g = g + 1e-5 * P[k]
                M[k] = 0.9 * M[k] + 0.1 * g; V[k] = 0.999 * V[k] + 0.001 * g * g
                P[k] -= (cur * (M[k] / (1 - 0.9 ** step)) / (np.sqrt(V[k] / (1 - 0.999 ** step)) + 1e-8)).astype(np.float32)
        ev = evaluate(P, D, D.val); score = ev[0]["mae"] / 1.0 + ev[1]["mae"] / 0.18
        if best is None or score < best[0]:
            best = (score, ep, {k: v.copy() for k, v in P.items()})
        say("ep %2d 損失 %.4f ｜ 確かめ ¹³C MAE %.3f（p95 %.2f） ¹H MAE %.4f（p95 %.3f）｜ %d s%s" % (ep, run / nb, ev[0]["mae"], ev[0]["p95"], ev[1]["mae"], ev[1]["p95"], time.time() - t0, " *" if best[1] == ep else ""))
    P = best[2]
    np.savez_compressed(os.path.join(out_dir, "weights.npz"), **P)
    res = {"cond": cond, "best_epoch": best[1], "val": evaluate(P, D, D.val), "cal": evaluate(P, D, D.cal), "test": evaluate(P, D, D.test), "params": int(sum(v.size for v in P.values())), "seconds": round(time.time() - t0)}
    say(json.dumps(res, ensure_ascii=False))
    json.dump(res, open(os.path.join(out_dir, "result.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    # 予測（test・確かめ・校正の件の、その核種の全原子）
    with open(os.path.join(out_dir, "pred.jsonl"), "w", encoding="utf-8", newline="\n") as f:
        for part, recs in (("test", D.test), ("val", D.val), ("cal", D.cal)):
            for i in range(0, len(recs), 1024):
                rr = recs[i:i + 1024]; b = D.batch(rr); out, _ = forward(P, b)
                pos = {0: 0, 1: 0}
                for j, r in enumerate(rr):
                    k = int(D.nuc[r]); rows = b["rows%d" % k]
                    lo = np.searchsorted(rows, b["start"][j]); hi = np.searchsorted(rows, b["start"][j + 1])
                    pr = out[k][lo:hi] * NORM[k][1] + NORM[k][0]
                    f.write(json.dumps({"id": D.ids[r], "nucleus": "13C" if k == 0 else "1H", "part": part,
                                        "pred": {str(int(a - b["start"][j])): round(float(v), 4) for a, v in zip(rows[lo:hi], pr)}}, separators=(",", ":")) + "\n")
    say("書いた", out_dir)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd in ("train", "gradcheck") and os.environ.get("NMR_CACHE"):   # prep は常に student_cache.npz に書く
        CACHE = os.path.join(SA, os.environ["NMR_CACHE"])
    if cmd == "prep":
        prep()
    elif cmd == "gradcheck":
        gradcheck()
    elif cmd == "train":
        kw = {}
        for a in sys.argv[5:]:
            k, v = a.split("="); kw[k] = float(v) if "." in v or "e" in v else int(v)
        train(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 40, sys.argv[4] if len(sys.argv) > 4 else None, **kw)
