#!/bin/bash
# 在 ont 上等 panel 蛋白准备结束（manifest_panel.json 出现）或出错；本地后台运行。
until ssh ont 'test -s ~/coding-rna/data/homology_followup/proteins/manifest_panel.json || grep -q Traceback ~/coding-rna/data/homology_followup/logs/prep_panel.log' 2>/dev/null; do sleep 60; done
echo ready
