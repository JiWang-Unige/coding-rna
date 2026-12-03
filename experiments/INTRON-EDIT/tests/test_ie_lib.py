import random, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import ie_lib as E

rng = random.Random(1)
seq = ''.join(rng.choice('ACGTacgt') for _ in range(5000))
w0 = 1000
for trial in range(200):
    cuts = sorted(rng.sample(range(w0, w0 + 5000), 4))
    ops = [('del', cuts[0], cuts[1]), ('rep', cuts[2], cuts[3], 'N' * 7)] if trial % 2 else [('ins', cuts[1], 'ACGTACG'), ('del', cuts[2], cuts[3])]
    t, pcs = E.apply_edits(seq, w0, ops)
    assert sum(b - a for a, b, _ in pcs) == len(t)
    for i in range(len(t)):
        o = E.map_back(pcs, i + 1)
        if o is None:
            continue
        assert seq[o - 1 - w0] == t[i], (trial, i)
    kept = sum(b - a for a, b, o in pcs if o >= 0)
    removed = sum((op[2] - op[1]) for op in ops if op[0] in ('del', 'rep'))
    assert kept == len(seq) - removed
s = ''.join(rng.choice('ACGT') for _ in range(8000))
for i in range(5):
    sh = E.dinuc_shuffle(s, random.Random(i))
    assert E.dinuc_counts(sh) == E.dinuc_counts(s) and sh[0] == s[0] and sh[-1] == s[-1] and sh != s
M = E.Merged([(10, 20), (15, 30), (100, 110)])
assert M.overlaps(25, 26) and not M.overlaps(30, 100) and M.overlaps(109, 200) and not M.overlaps(110, 200) and not M.overlaps(0, 10)
print('ok')
