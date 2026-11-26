#!/bin/bash
# submit_post.sh <cfg> <作业名> <时限>   （CPU 分区 1 核）
umask 077; G=$HOME/.cache/fontconfig-x2/g15; mkdir -p $G/logs
sbatch --parsable -J "$2" -p ${PART:-LiuLiHe} --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=24G --time="$3" -D $G -o $G/logs/$2.%j.out -e $G/logs/$2.%j.out $G/rc_post.sh $G/cfg/$1.env
