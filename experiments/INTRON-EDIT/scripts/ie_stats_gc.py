"""ie_stats.py for tools without a whole-genome prediction (GeneCAD): hit_genome is filled with the WT window hit only so that ie_stats.analyse runs;
the 'window' block of the output is then removed (window consistency not done).  usage: ie_stats_gc.py [--rows DIR] [--out DIR] [--tools GeneCAD]"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_stats as ST                                         # noqa: E402

_read = ST.read


def read(p):
    d = _read(p)
    for s, x in d.items():
        x['hit_genome'] = x['conds']['WT'][0]
    return d


ST.read = read
_analyse = ST.analyse


def analyse(data):
    r = _analyse(data)
    r['window'] = dict(diff_pp=float('nan'), note='not done (no panel whole-genome GeneCAD prediction); see window_consistency_GeneCAD_*.json for one chromosome')
    return r


ST.analyse = analyse
if __name__ == '__main__':
    ST.main()
