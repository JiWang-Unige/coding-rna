#!/bin/bash
# push experiments/INTRON-EDIT to ont (tar over ssh; no </dev/null on the ssh)
cd "$(dirname "$0")/.." && tar czf - --exclude='INTRON-EDIT/results/big' INTRON-EDIT | ssh ont 'cd ~/coding-rna-reorg/experiments && tar xzf -'
