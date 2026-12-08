# SPDX-License-Identifier: MIT
"""生徒の学習の torch 版（GPU 用。Colab でも手元でも動く、2026-12-05）。形・重みの名前・分け方・損失は student_train.py と同じ
（データと束の作りは student_train.py の Data をそのまま使う）。重みは同じ名前の weights.npz で書くので、student_export.py と ../js/student.js がそのまま使える。

  python colab_student.py <名前> cond=rank D=256 L=8 epochs=150 seed=0 drop=0.0 bs=256 lr=2e-3 wd=1e-5 HD=64
置き場：環境変数 NMR_WORK（student_cache.npz・split_eval1061.json のある所。無ければ、このファイルの隣の work。出力は <作業のフォルダ>/student/<名前>/）。
環境変数 NMR_CACHE：特徴の表の名前（既定 student_cache.npz。ShiftDB-Lit を足した表は student_cache_lit.npz）。NMR_LIT_FRAC：その件を足す割合（既定 1）。
足した物（学習の時だけ効く。書き出す重みの形は同じ）：drop＝層の出力の dropout。
"""
import json
import os
import sys
import time

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import student_train as ST  # noqa: E402

if os.environ.get("NMR_CACHE"):      # 2026-12-08：ShiftDB-Lit の教師だけの件を足した表（student_cache_lit.npz）を使う時
    ST.CACHE = os.path.join(ST.SA, os.environ["NMR_CACHE"])
dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
R2 = 1.4142135623730951


def tb(b, pairs):
    """student_train の束を torch へ。"""
    A = b["A"].tocoo()
    o = {"x": torch.from_numpy(b["x"]).to(dev), "src": torch.from_numpy(A.col.astype(np.int64)).to(dev), "dst": torch.from_numpy(A.row.astype(np.int64)).to(dev)}
    for k in (0, 1):
        o["rows%d" % k] = torch.from_numpy(b["rows%d" % k].astype(np.int64)).to(dev)
        o["ylab%d" % k] = torch.from_numpy(b["ylab%d" % k]).to(dev); o["ytea%d" % k] = torch.from_numpy(b["ytea%d" % k]).to(dev)
    if pairs:
        o["pi"] = torch.from_numpy(np.asarray(b["pi"], dtype=np.int64)).to(dev); o["pj"] = torch.from_numpy(np.asarray(b["pj"], dtype=np.int64)).to(dev)
    return o


def forward(P, b, L, drop=0.0, train=False):
    h = torch.relu(b["x"] @ P["W_in"] + P["b_in"])
    for l in range(L):
        ah = torch.zeros_like(h).index_add_(0, b["dst"], h[b["src"]])
        z = torch.relu(h @ P["Ws%d" % l] + ah @ P["Wn%d" % l] + P["b%d" % l])
        if train and drop > 0:
            z = torch.nn.functional.dropout(z, drop)
        h = (h + z) / R2
    out = {}
    for k in (0, 1):
        hk = h[b["rows%d" % k]]
        out[k] = (torch.relu(hk @ P["W1_%d" % k] + P["b1_%d" % k]) @ P["w2_%d" % k] + P["b2_%d" % k]).reshape(-1)
    return out


def huber(d, delta):
    a = d.abs()
    return torch.where(a <= delta, 0.5 * d * d / delta, a - 0.5 * delta)


def loss_fn(out, b, cond, lam=0.5):
    loss = 0.0
    for k in (0, 1):
        p = out[k]; n = max(1, p.numel())
        yl, yt = b["ylab%d" % k], b["ytea%d" % k]; ml, mt = torch.isfinite(yl), torch.isfinite(yt)
        if cond == "lab":
            terms = [(yl, ml, torch.ones_like(p))]
        elif cond == "tea":
            terms = [(yt, mt, torch.ones_like(p))]
        else:
            terms = [(yl, ml, torch.where(mt, 0.5, 1.0)), (yt, mt, torch.full_like(p, 0.5))]
        for y, m, w in terms:
            d = torch.where(m, p - torch.where(m, y, torch.zeros_like(y)), torch.zeros_like(p))
            loss = loss + (huber(d, ST.DELTA[k]) * w * m).sum() / n
    if cond == "rank" and b.get("pi") is not None and b["pi"].numel():
        p, t = out[0], b["ytea0"]
        d = (p[b["pi"]] - p[b["pj"]]) - (t[b["pi"]] - t[b["pj"]])
        loss = loss + lam * huber(d, ST.DELTA[0]).mean()
    return loss


def evaluate(P, D, recs, L, bs=1024):
    err = {0: [], 1: []}
    with torch.no_grad():
        for i in range(0, len(recs), bs):
            nb = D.batch(recs[i:i + bs]); out = forward(P, tb(nb, False), L)
            for k in (0, 1):
                y = nb["ylab%d" % k]; m = np.isfinite(y)
                err[k].append(np.abs(out[k].cpu().numpy()[m] - y[m]) * ST.NORM[k][1])
    r = {}
    for k in (0, 1):
        e = np.concatenate(err[k]); r[k] = {"mae": float(e.mean()), "p68": float(np.quantile(e, 0.68)), "p95": float(np.quantile(e, 0.95)), "n": int(len(e))}
    return r


def main():
    name = sys.argv[1]
    kw = dict(cond="rank", D=128, L=6, HD=64, epochs=60, seed=0, drop=0.0, bs=256, lr=2e-3, wd=1e-5)
    for a in sys.argv[2:]:
        k, v = a.split("="); kw[k] = v if k == "cond" else (float(v) if ("." in v or "e" in v) else int(v))
    cond, L = kw["cond"], kw["L"]
    out_dir = os.path.join(ST.SA, "student", name); os.makedirs(out_dir, exist_ok=True)
    log = open(os.path.join(out_dir, "log.txt"), "w", encoding="utf-8")

    def say(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
    D = ST.Data(); P0 = ST.init(D=kw["D"], L=L, HD=kw["HD"], seed=kw["seed"])
    P = {k: torch.nn.Parameter(torch.from_numpy(v).to(dev)) for k, v in P0.items()}
    say("torch", torch.__version__, dev, json.dumps(kw), "学習", len(D.train), "うち ShiftDB-Lit", getattr(D, "n_lit", 0), "表", os.path.basename(ST.CACHE), "パラメータ", sum(v.numel() for v in P.values()))
    opt = torch.optim.Adam([{"params": [v for k, v in P.items() if k[0] == "W"], "weight_decay": kw["wd"]}, {"params": [v for k, v in P.items() if k[0] != "W"], "weight_decay": 0.0}], lr=kw["lr"])
    rng = np.random.RandomState(kw["seed"]); bs = kw["bs"]; nb = int(np.ceil(len(D.train) / bs)); total = kw["epochs"] * nb; step = 0; best = None; t0 = time.time()
    for ep in range(kw["epochs"]):
        perm = rng.permutation(D.train); run = 0.0
        for i in range(nb):
            b = tb(D.batch(perm[i * bs:(i + 1) * bs], want_pairs=(cond == "rank")), cond == "rank")
            step += 1
            for g in opt.param_groups:
                g["lr"] = kw["lr"] * (0.05 + 0.95 * 0.5 * (1 + np.cos(np.pi * step / total))) * min(1.0, step / 200.0)
            loss = loss_fn(forward(P, b, L, kw["drop"], True), b, cond)
            opt.zero_grad(set_to_none=True); loss.backward(); torch.nn.utils.clip_grad_norm_(list(P.values()), 5.0); opt.step(); run += float(loss)
        ev = evaluate(P, D, D.val, L); score = ev[0]["mae"] / 1.0 + ev[1]["mae"] / 0.18
        if best is None or score < best[0]:
            best = (score, ep, {k: v.detach().clone() for k, v in P.items()})
        if ep % 5 == 0 or ep == kw["epochs"] - 1 or best[1] == ep:
            say("ep %3d 損失 %.4f ｜ 確かめ 13C %.3f（p95 %.2f） 1H %.4f ｜ %d s%s" % (ep, run / nb, ev[0]["mae"], ev[0]["p95"], ev[1]["mae"], time.time() - t0, " *" if best[1] == ep else ""))
    P = best[2]
    np.savez_compressed(os.path.join(out_dir, "weights.npz"), **{k: v.cpu().numpy() for k, v in P.items()})
    res = {"cond": cond, "kw": kw, "best_epoch": best[1], "val": evaluate(P, D, D.val, L), "cal": evaluate(P, D, D.cal, L), "test": evaluate(P, D, D.test, L),
           "params": int(sum(v.numel() for v in P.values())), "seconds": round(time.time() - t0), "tool": "train/colab_student.py"}
    say(json.dumps(res, ensure_ascii=False))
    json.dump(res, open(os.path.join(out_dir, "result.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    with open(os.path.join(out_dir, "pred.jsonl"), "w", encoding="utf-8", newline="\n") as f, torch.no_grad():
        for part, recs in (("test", D.test), ("val", D.val), ("cal", D.cal)):
            for i in range(0, len(recs), 1024):
                rr = recs[i:i + 1024]; b = D.batch(rr); out = {k: v.cpu().numpy() for k, v in forward(P, tb(b, False), L).items()}
                for j, r in enumerate(rr):
                    k = int(D.nuc[r]); rows = b["rows%d" % k]
                    lo = np.searchsorted(rows, b["start"][j]); hi = np.searchsorted(rows, b["start"][j + 1])
                    pr = out[k][lo:hi] * ST.NORM[k][1] + ST.NORM[k][0]
                    f.write(json.dumps({"id": D.ids[r], "nucleus": "13C" if k == 0 else "1H", "part": part,
                                        "pred": {str(int(a - b["start"][j])): round(float(v), 4) for a, v in zip(rows[lo:hi], pr)}}, separators=(",", ":")) + "\n")
    say("書いた", out_dir)


if __name__ == "__main__":
    main()
