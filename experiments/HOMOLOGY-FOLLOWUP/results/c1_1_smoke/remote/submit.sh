#!/bin/bash
# 提交： submit.sh <配置名> <作业名> <时间上限>   （一个节点、一块 4090、显式时间上限）
umask 077; G=$HOME/.cache/fontconfig-x2/g16; mkdir -p $G/logs
sbatch --parsable -J "$2" -p ChaoBaiHe --nodes=1 --gres=gpu:1 --cpus-per-task=${NCPU:-8} --mem=${MEM:-60G} --time="$3" -D $G \
  -o $G/logs/$2.%j.out -e $G/logs/$2.%j.out $G/rc.sh $G/cfg/$1.env
