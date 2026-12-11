#!/bin/bash
# Train all scVI configs x seeds sequentially, skipping latents that already exist.
cd /project2/sli68423_1316/users/yueshan/fproject/scripts/extension
export PYTHONNOUSERSITE=1
for cfg in scvi_nobatch scvi_patient scvi_sample; do for s in 0 1 2 3 4; do
  [ -f ../../outputs/latents/${cfg}_seed${s}.npy ] && continue
  ../../../envs/ith_pancan/bin/python 05_train_scvi.py $cfg $s 2>&1 | grep -v -i warn | tail -1
done; done
