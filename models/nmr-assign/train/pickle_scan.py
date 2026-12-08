# SPDX-License-Identifier: MIT
"""pickle を読み込まずに、呼ぼうとする名前（GLOBAL）と大きさを出す。python -I -X utf8 pickle_scan.py <ファイル…>
許す型（safe_pickle.ALLOWED）の外の名前が出たら、そのファイルは safe_pickle.loads で読めない（読まない）。"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_pickle
for p in sys.argv[1:]:
    b = open(p, "rb").read()
    print(os.path.basename(os.path.dirname(p))[:14], os.path.basename(p), len(b), "bytes", sorted(safe_pickle.scan(b)))
