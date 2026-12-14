#!/bin/env bash
# author: ph-u
# script: sangerHPC.sh
# desc: HPC script for transposon model
# in: bsub < sangerHPC.sh
# out: NA
# arg: 0
# date: 20260702

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH"

mkdir -p ../{data,work}

[[ -f transposondynamics_latest.sif ]] && rm transposondynamics_latest.sif
apptainer pull docker://ghcr.io/nickjcroucher/transposondynamics:latest

apptainer run --bind ${PWD}/../data:/data --pwd /src transposondynamics_latest.sif Rscript gFitness.r ../data/input.csv ../data/tnseq.csv # -> data/<ref>-gFitness.csv of the organism whose GFF matches tnseq.csv

# if [[ `command -v bsub >/dev/null 2>&1` ]];then
if [[ $USER != "ubuntu" ]];then
# if [[ `hostname -I | cut -f 1 -d "."` != 192 ]];then
  sed -e "s/mAx/$(( `wc -l < ../data/rerun.csv` ))/" sangerHPC_child.sh > sC.sh
  bsub < sC.sh
else
  lIm=26
  sed -e "s/LSB_JOBINDEX/1/" sangerHPC_child.sh > sC.sh
  i0=`wc -l < ../data/rerun.csv`
  for i in `seq 1 ${i0}`;do
    while (( $(jobs -rp | wc -l) >= lIm ));do
      wait -n
    done
    bash sC.sh ${i} > ../work/pj02-${i}.txt 2>&1 &
    echo -e "`date`: Submitted ${i}"
  done
fi

exit
