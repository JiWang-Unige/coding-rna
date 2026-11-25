#!/bin/bash
# 提交： sub.sh <配置名> <作业名> <时间上限> <g|c>   （一个节点；g = 1 × 4090，c = LiuLiHe 16 核）
umask 077; G=$HOME/.cache/fontconfig-x2/g14; mkdir -p $G/logs
if [ "$4" = g ]; then
  sbatch --parsable -J "$2" -p ChaoBaiHe --nodes=1 --gres=gpu:1 --cpus-per-task=${NCPU:-16} --mem=60G --time="$3" -D $G -o $G/logs/$2.%j.out -e $G/logs/$2.%j.out $G/run_g.sh $G/cfg/$1.env
else
  sbatch --parsable -J "$2" -p LiuLiHe --nodes=1 --ntasks=1 --cpus-per-task=${NCPU:-16} --time="$3" -D $G -o $G/logs/$2.%j.out -e $G/logs/$2.%j.out $G/run_c.sh $G/cfg/$1.env
fi
