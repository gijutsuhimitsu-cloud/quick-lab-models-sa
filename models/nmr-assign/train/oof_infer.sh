#!/bin/bash
# SPDX-License-Identifier: MIT
# GPU の環境で動かす：教師（NMRNet++）の 5 つの fold のモデル × ¹³C・¹H で、train（nmrshiftdb2/All/train.lmdb）の全件を予測する。
#   NMRNETPP=<NMRNet++ の clone> UNICORE=<Uni-Core の clone> CKPT=<checkpoints.zip の中の checkpoints/ を置いた所> OUT=<出力の置き場> bash oof_infer.sh
# 引数は NMRNet++ の script/infer.sh の 1 回分の写し。infer.py は train を読めないので、train.lmdb を valid の名前で読ませる。
# fold の外の値への絞り込みは、あとで oof_export.py がする（各モデルが学習に使わなかった 5 分の 1 だけを使う）。
# 前もって置く物：
#   $NMRNETPP/data/nmrshiftdb2/All/train.lmdb（data.zip）、$NMRNETPP/weight/dict.txt（weight.zip）
#   $CKPT/scratch_C_…/ と $CKPT/scratch_H_…/ の中の target_scaler.ss と cv_seed_42_fold_{0..4}/checkpoint_last.pt（checkpoints.zip）
# 環境変数：NUCS（既定 "C H"）、FOLDS（既定 "0 1 2 3 4"）、PYTHON（既定 python3）。
set -u
: "${NMRNETPP:?NMRNet++ の clone を NMRNETPP に}" "${UNICORE:?Uni-Core の clone を UNICORE に}" "${CKPT:?checkpoints の置き場を CKPT に}" "${OUT:?出力の置き場を OUT に}"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"; CKPT="$(cd "$CKPT" && pwd)"; UNICORE="$(cd "$UNICORE" && pwd)"
PY="${PYTHON:-python3}"
cd "$NMRNETPP"
mkdir -p ./data/nmrshiftdb2/TrainAsValid && ln -sf ../All/train.lmdb ./data/nmrshiftdb2/TrainAsValid/valid.lmdb
DATA=./data/nmrshiftdb2/TrainAsValid
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1
export PYTHONPATH="$UNICORE"
for N in ${NUCS:-C H}; do
  CK=$(ls -d "$CKPT"/scratch_${N}_*/ | head -1); CK=${CK%/}
  for F in ${FOLDS:-0 1 2 3 4}; do
    O="$OUT/${N}_fold$F"; mkdir -p "$O"; t0=$(date +%s)
    "$PY" ./uninmr/infer.py --user-dir ./uninmr $DATA --valid-subset valid \
      --results-path "$O" --saved-dir "$CK" \
      --num-workers 8 --ddp-backend=c10d --batch-size 64 --task uninmr --loss 'atom_regloss_mae' --arch 'unimol_large' \
      --dict-name "../../../weight/dict.txt" --path "$CK/cv_seed_42_fold_$F/checkpoint_last.pt" --fp16 \
      --selected-atom $N --gaussian-kernel --atom-descriptor 0 --split-mode infer > "$OUT/infer_${N}_fold$F.log" 2>&1
    echo "$N fold $F rc $? seconds $(( $(date +%s) - t0 )) $(ls "$O" | head -3 | tr '\n' ' ') $(du -sh "$O" | cut -f1)"
  done
done
echo INFER_DONE
