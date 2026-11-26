#!/bin/bash
# submit_enc.sh <cfg> <作业名> <时限>   （1 节点 1 张 4090）
umask 077; G=$HOME/.cache/fontconfig-x2/g15; mkdir -p $G/logs
sbatch --parsable -J "$2" -p ChaoBaiHe --nodes=1 --gres=gpu:1 --cpus-per-task=${NCPU:-6} --mem=60G --time="$3" -D $G -o $G/logs/$2.%j.out -e $G/logs/$2.%j.out $G/rc_enc.sh $G/cfg/$1.env
