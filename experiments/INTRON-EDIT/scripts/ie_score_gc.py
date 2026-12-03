"""INTRON-EDIT scoring of GeneCAD (protocol 46 s8.5): new tool name without touching ie_score.py's behaviour for the existing tools.
GeneCAD final GFF ($IE_OUT/genecad/<species><tag>/prediction.gff3) -> V.convert (same normaliser as the other native tools) -> rows via ie_score.rows.
There is no whole-genome GeneCAD prediction of the panel, so PS.load_chains is replaced by an empty set (hit_genome column = 0 and meaningless; ie_stats_gc.py drops the window-consistency block).
usage (generanno env, ont):  ie_score_gc.py convert|rows GeneCAD SPECIES [--tag T]"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_score as SC                                         # noqa: E402
import ie_lib as E                                            # noqa: E402

_orig = SC.native_gff


def native_gff(tool, sp, tag=''):
    if tool == 'GeneCAD':
        return E.OUT / 'genecad' / (sp + tag) / 'prediction.gff3'
    return _orig(tool, sp)


SC.native_gff = lambda tool, sp: native_gff(tool, sp, TAG)
SC.PS.load_chains = lambda tool, sp, c: {}
TAG = ''

if __name__ == '__main__':
    a = sys.argv[1:]
    TAG = a[a.index('--tag') + 1] if '--tag' in a else ''
    assert a[1] == 'GeneCAD'
    if a[0] == 'convert':
        SC.convert(a[1], a[2], TAG)
    elif a[0] == 'rows':
        SC.rows(a[1], a[2], TAG)
