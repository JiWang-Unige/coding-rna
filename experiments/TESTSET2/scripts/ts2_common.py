"""TESTSET2 shared setup: point the FROZEN panel preparation code (PANEL-PREP panel_common/panel_prep, PANEL-P6 p6_common/p6_genomes) at data/testset2 and the
testset2 registry, without editing it (module attributes are re-bound at import time; the frozen functions read them at call time).
Protocol: docs/review_20261016/40_new_independent_test_set_protocol.md.  testset2 is SEALED: no annotator / model is ever run on it here.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
for d in (EXP / 'PANEL-PREP' / 'scripts', EXP / 'PANEL-P6' / 'scripts'):
    if str(d) not in sys.path:
        sys.path.insert(0, str(d))
import panel_common as PP        # noqa: E402  (also puts M34 / m28 on sys.path)
import p6_common as P6           # noqa: E402

TS2 = Path.home() / 'coding-rna-reorg' / 'data' / 'testset2'
RAW, PREP, GENOMES, REFCACHE = TS2 / 'raw', TS2 / 'prepared', TS2 / 'genomes', TS2 / 'refcache'


def species():
    rows = json.load(open(HERE / 'ts2_species.json'))
    return {r['key']: r for r in sorted(rows, key=lambda r: r['order'])}


PP.RAW, PP.PREP, PP.HOMOLOGY = RAW, PREP, TS2 / 'homology'
PP.species = species
P6.RAW, P6.PREP, P6.GENOMES = RAW, PREP, GENOMES
P6.species = species
P6.OUT = TS2                     # never used for outputs of any tool; only GENOMES above is written
