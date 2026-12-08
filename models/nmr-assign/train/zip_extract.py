# SPDX-License-Identifier: MIT
"""zip から、名前が前方一致する物だけを取り出す。python -I zip_extract.py <zip> <出力先> <前方一致>...
出力先の外へ出る名前（.. や絶対パス）は取り出さない。すでに同じ大きさである物は飛ばす。"""
import os, sys, zipfile
z = zipfile.ZipFile(sys.argv[1]); out = os.path.abspath(sys.argv[2]); pre = sys.argv[3:]
for i in z.infolist():
    if i.is_dir() or not any(i.filename.startswith(p) for p in pre): continue
    dst = os.path.abspath(os.path.join(out, i.filename))
    if not dst.startswith(out + os.sep): print("skip (外へ出る名前)", i.filename); continue
    if os.path.exists(dst) and os.path.getsize(dst) == i.file_size: print("have", i.filename); continue
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with z.open(i) as src, open(dst, "wb") as f:
        while True:
            b = src.read(1 << 22)
            if not b: break
            f.write(b)
    print("ok  ", i.file_size, i.filename)
