#!/bin/bash
# 提交： submit.sh <配置名> <作业名> <时间上限>
umask 077; G=$HOME/.cache/fontconfig-x2/g17; mkdir -p $G/logs
sbatch --parsable -J "$2" -p ChaoBaiHe --nodes=1 --gres=gpu:1 --cpus-per-task=${NCPU:-10} --mem=60G --time="$3" -D $G \
  -o $G/logs/$2.%j.out -e $G/logs/$2.%j.out $G/rc.sh $G/cfg/$1.env
