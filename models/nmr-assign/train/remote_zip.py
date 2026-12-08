# SPDX-License-Identifier: MIT
"""ネットの上の zip を、本体を全部取らずに扱う（Range で要る所だけ取る）。
  一覧：    python -I -X utf8 remote_zip.py list <URL> [名前に含む文字…]
  取り出し：python -I -X utf8 remote_zip.py get <URL> <出力先> <名前の末尾…>
一覧で取るのは目次の数百 kB だけ。取り出しは、名前の末尾が一致するファイルの分だけ。サーバーが Range に対応していない時は止める。
"""
import io
import sys
import urllib.request
import zipfile


class RangeFile:
    """read・seek・tell だけを持つ。読んだ所は 256 kB の塊で覚えておく。"""

    def __init__(self, url):
        self.pos, self.fetched, self.cache = 0, 0, {}
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            self.size = int(r.headers["Content-Length"])
            self.url = r.geturl()

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def _block(self, k):
        if k not in self.cache:
            lo = k * BLOCK
            hi = min(self.size, lo + BLOCK) - 1
            req = urllib.request.Request(self.url, headers={"Range": "bytes=%d-%d" % (lo, hi)})
            with urllib.request.urlopen(req, timeout=120) as r:
                if r.status != 206:
                    raise RuntimeError("Range に対応していない（status %s）" % r.status)
                self.cache[k] = r.read()
            self.fetched += len(self.cache[k])
        return self.cache[k]

    def read(self, n=-1):
        if n < 0:
            n = self.size - self.pos
        out = b""
        while n > 0 and self.pos < self.size:
            k, off = divmod(self.pos, BLOCK)
            piece = self._block(k)[off:off + n]
            out += piece
            self.pos += len(piece)
            n -= len(piece)
        return out


BLOCK = 262144
mode, url = sys.argv[1], sys.argv[2]
f = RangeFile(url)
z = zipfile.ZipFile(f)
infos = [i for i in z.infolist() if not i.is_dir()]
if mode == "list":
    pats = sys.argv[3:]
    print("本体", f.size, "バイト／ファイル", len(infos), "個／展開後", round(sum(i.file_size for i in infos) / 1e9, 2), "GB")
    for i in infos:
        if not pats or any(p in i.filename for p in pats):
            print(f"{i.file_size:12d} {i.compress_size:12d}  {i.filename}")
elif mode == "get":
    # 中身は 1 回の Range でまとめて取り、続きから取り直せるようにする（256 kB ずつ取ると遅く、途中で切れやすい）
    import os, struct, zlib
    out = os.path.abspath(sys.argv[3]); ends = sys.argv[4:]
    for i in infos:
        if not any(i.filename.endswith(e) for e in ends):
            continue
        dst = os.path.abspath(os.path.join(out, i.filename))
        if not dst.startswith(out + os.sep):
            print("skip（外へ出る名前）", i.filename); continue
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        f.seek(i.header_offset); h = f.read(30)
        n, m = struct.unpack("<HH", h[26:30])
        start = i.header_offset + 30 + n + m; end = start + i.compress_size - 1
        part = dst + ".part"
        have = os.path.getsize(part) if os.path.exists(part) else 0
        for attempt in range(20):
            if have >= i.compress_size:
                break
            try:
                req = urllib.request.Request(f.url, headers={"Range": "bytes=%d-%d" % (start + have, end)})
                with urllib.request.urlopen(req, timeout=120) as r, open(part, "ab") as g:
                    while True:
                        b = r.read(1 << 20)
                        if not b:
                            break
                        g.write(b); have += len(b); f.fetched += len(b)
            except Exception as e:
                print("取り直し", attempt, type(e).__name__, have, "/", i.compress_size)
        if have != i.compress_size:
            print("取れなかった", i.filename); continue
        crc = 0
        with open(part, "rb") as src, open(dst, "wb") as g:
            d = zlib.decompressobj(-15) if i.compress_type == 8 else None
            while True:
                b = src.read(1 << 22)
                if not b:
                    break
                o = d.decompress(b) if d else b
                crc = zlib.crc32(o, crc); g.write(o)
            if d:
                o = d.flush(); crc = zlib.crc32(o, crc); g.write(o)
        os.remove(part)
        print("ok" if crc == i.CRC and os.path.getsize(dst) == i.file_size else "CRC が合わない", i.file_size, i.filename)
print("取った量", f.fetched, "バイト")
