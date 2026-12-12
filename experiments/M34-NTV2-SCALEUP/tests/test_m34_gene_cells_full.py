"""Long-gene direction bias of the gene-first sampler (Codex audit 2026-12-12) and its fix `gene_cells_full` / arm key gene_cells='full'.
CPU only, synthetic contigs; no ont data needed."""
import bisect
import random

import numpy as np

import m34_common as C
import m34_schedule as S


def covered(span, cells):
    """bp of [s, e) inside the union of cells."""
    s, e = span
    pts = sorted((max(a, s), min(b, e)) for a, b in cells if b > s and a < e)
    tot, cur = 0, s
    for a, b in pts:
        a = max(a, cur)
        if b > a:
            tot += b - a
            cur = b
    return tot


def brute(span, L):
    return [(a, b) for a, b in C.grid(L) if a < span[1] and b > span[0]]


def test_m30_rule_never_reaches_right_end_of_50kb_gene():
    """Reproduces the bias: a 50-kb CDS span starting on a grid start; the 4 overlapping M30 cells end 49,152 bp after s, 848 bp short of e."""
    L = 400_000
    s = C.grid(L)[8][0]
    span = [s, s + 50_000]
    cells = C.gene_cells(span, L)
    assert max(b for _, b in cells) == s + 2 * C.WIDTH          # cell i+2 is the last one kept
    assert covered(span, cells) < span[1] - span[0]             # right end never in any gene-first window
    assert len(brute(span, L)) > len(cells)                     # overlapping cells i+3 (and i+4 if partially past) are dropped
    full = C.gene_cells_full(span, L)
    assert full == brute(span, L) and covered(span, full) == span[1] - span[0]


def test_m30_drops_cells_from_about_37kb():
    """A cell is dropped as soon as the span reaches cell i+3 (start + 36,864); uncovered bases appear only past cell i+2's end (start + 49,152)."""
    L = 400_000
    s = C.grid(L)[10][0]
    assert C.gene_cells([s, s + 36_864], L) == brute([s, s + 36_864], L)
    assert len(C.gene_cells([s, s + 36_865], L)) < len(brute([s, s + 36_865], L))
    assert covered([s, s + 49_152], C.gene_cells([s, s + 49_152], L)) == 49_152


def test_full_equals_brute_force_and_m30_for_short_spans():
    rng = random.Random(0)
    for L in (10_000, 24_576, 24_577, 100_003, 400_000):
        for _ in range(400):
            s = rng.randrange(0, L - 1)
            e = min(L, s + rng.choice([rng.randint(1, 3_000), rng.randint(1, 30_000), rng.randint(30_000, 120_000)]))
            span = [s, e]
            full = C.gene_cells_full(span, L)
            assert full == brute(span, L)
            assert covered(span, full) == e - s
            if e - s <= C.STRIDE:                                   # short genes (essentially all eligible genes): rule unchanged
                assert full == C.gene_cells(span, L)
            if set(full) == set(C.gene_cells(span, L)):
                assert full == C.gene_cells(span, L)


def pool(L, genes):
    idx = {}
    for gid, c, st, span in genes:
        idx.setdefault((c, st), []).append((span[0], span[1], gid))
    return dict(contigs=['c1'], lengths={'c1': L}, genes=genes, nwin=[len(C.grid(L))], eligible=len(genes),
                index={k: ([x[0] for x in sorted(v)], sorted(v)) for k, v in idx.items()})


def test_schedule_switch_default_unchanged_and_full_reaches_right_end():
    L = 400_000
    s = C.grid(L)[8][0]
    genes = [('long', 'c1', '+', [s, s + 60_000]), ('short', 'c1', '-', [300_000, 302_000])]
    P = {'sp': pool(L, genes)}
    base = dict(species=['sp'], new_k=1.0, treatment='FULL')
    r0 = S.draw_schedule('x', base, P)
    r1 = S.draw_schedule('x', dict(base, gene_cells='m30'), P)
    assert r0 == r1                                                  # no key == explicit m30: old arms bitwise identical
    r2 = S.draw_schedule('x', dict(base, gene_cells='full'), P)
    right = [a for a, b in brute(genes[0][3], L) if b >= s + 60_000]
    hit0 = sum(r['mode'] == 'G' and r.get('gene') == 'long' and r['start'] in right for r in r0)
    hit2 = sum(r['mode'] == 'G' and r.get('gene') == 'long' and r['start'] in right for r in r2)
    assert hit0 == 0 and hit2 > 0
    assert [r['mode'] for r in r0] == [r['mode'] for r in r2]        # same rng stream: only the chosen cell changes


def test_existing_arms_have_no_gene_cells_key():
    assert all('gene_cells' not in spec for spec in S.ARMS.values())
