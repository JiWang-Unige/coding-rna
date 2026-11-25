#!/bin/bash
# 登录节点：比对环境 em（bioconda：miniprot、boundary scorer）+ miniprothint（rm）+ blosum62.csv（rs）。日志 $G/logs/setup_m.log
umask 077; G=$HOME/.cache/fontconfig-x2/g14; cd $G; source $G/pins.env; mkdir -p logs pkgs tmp
export CONDARC=$G/condarc CONDA_PKGS_DIRS=$G/pkgs TMPDIR=$G/tmp
{ date
[ -x $G/em/bin/miniprot ] || ~/miniconda3/bin/conda create -y -q -p $G/em python=3.10 miniprot=$MINIPROT_VER miniprot-boundary-scorer && echo CONDA_OK
[ -d rm ] || git clone -q ${GH}${MPH_REPO}.git rm; git -C rm checkout -q $MPH_SHA && git -C rm rev-parse HEAD
[ -d rb ] || git clone -q ${GH}${SCORER_REPO}.git rb; git -C rb checkout -q $SCORER_SHA && git -C rb rev-parse HEAD
mkdir -p rs; ln -sf $G/em/bin/miniprot_boundary_scorer rs/; cp rb/blosum62.csv rs/
chmod u+x rm/*.py
~/miniconda3/bin/conda list -p $G/em > logs/conda_em.txt
$G/em/bin/miniprot --version; ls -la rs
date; echo SETUP_DONE; } > logs/setup_m.log 2>&1
