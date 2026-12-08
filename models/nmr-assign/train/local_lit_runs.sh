#!/bin/bash
# SPDX-License-Identifier: MIT
# torch の入った手元の環境（GPU）で、ShiftDB-Lit の教師だけの件を足した生徒を学習する（2026-12-08）。
#   bash local_lit_runs.sh <名前> <colab_student.py への引数…>
#   例：bash local_lit_runs.sh s3_192x8d_lit cond=rank D=192 L=8 epochs=40 drop=0.05
# 表は <作業のフォルダ>/student_cache_lit.npz（student_prep_lit.py）。出力は <作業のフォルダ>/student/<名前>/（標準出力は stdout.txt）。
# 環境変数：NMR_WORK（作業のフォルダ。既定はこのファイルの隣の work）、PYTHON（torch の入った python。既定 python3）、NMR_LIT_FRAC（足す割合、既定 1）。
set -u
G="$(cd "$(dirname "$0")" && pwd)"
SA="${NMR_WORK:-$G/work}"
SA="$(cd "$SA" && pwd)"
name="$1"; shift
mkdir -p "$SA/student/$name"
cd "$G"
NMR_WORK="$SA" NMR_CACHE=student_cache_lit.npz OMP_NUM_THREADS=4 "${PYTHON:-python3}" -u colab_student.py "$name" "$@" > "$SA/student/$name/stdout.txt" 2>&1
echo "rc=$? $name"
