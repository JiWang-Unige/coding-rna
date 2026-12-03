"""INTRON-EDIT shared code (stdlib only; protocol docs/review_20261016/46_intron_editing_pilot_protocol.md).
Coordinates: the reference chains (_refcache refs, `CDS` exons) and the chains read by M29.load_txs are 0-based half-open [a, b); everything here uses the same convention,
on the contig and on the records of the edited FASTA.  A record's `pieces` = [(edit_start0, edit_end0, orig_start0)] (orig_start0 = -1 for inserted / replaced bases)."""
import bisect
import os
import random
import re
from pathlib import Path

HOME = Path(os.path.expanduser('~'))
P6 = Path(os.environ.get('P6_OUT_DIR', HOME / 'coding-rna' / 'outputs' / 'PANEL-P6'))
OUT = Path(os.environ.get('IE_OUT', HOME / 'coding-rna' / 'outputs' / 'INTRON-EDIT'))
SPECIES = ['hakea_prostrata', 'akebia_trifoliata', 'zizania_latifolia', 'dryas_octopetala']
FLANK = 20000
NON_ACGT = re.compile('[^ACGTacgt]')

L_CONDS = ['WT', 'short_2k', 'short_4k', 'sham_del', 'swap']
S_CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'ext_8k_shuf']


def read_fasta_subset(path, wanted):
    """{name: sequence (original case)} of the wanted records of a FASTA"""
    out, cur, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line[0] == '>':
                if cur in wanted:
                    out[cur] = ''.join(buf)
                cur = line[1:].split()[0]
                buf = []
            elif cur in wanted:
                buf.append(line.strip())
    if cur in wanted:
        out[cur] = ''.join(buf)
    return out


class Merged:
    """union of intervals [a, b) (0-based half-open) for overlap queries"""
    def __init__(self, ivs):
        m = []
        for a, b in sorted(ivs):
            if m and a <= m[-1][1]:
                m[-1][1] = max(m[-1][1], b)
            else:
                m.append([a, b])
        self.s = [x[0] for x in m]
        self.e = [x[1] for x in m]

    def overlaps(self, a, b):
        """True if [a, b) intersects the union (disjoint sorted intervals: the last one starting before b has the largest end)"""
        i = bisect.bisect_left(self.s, b) - 1
        return i >= 0 and self.e[i] > a


def introns_of(cds):
    """CDS exons (0-based half-open, ascending) -> [(s0, e0)] introns, 0-based half-open"""
    return [(cds[i][1], cds[i + 1][0]) for i in range(len(cds) - 1)]


# ---------------------------------------------------------------------------------------------------------------------------------------
# edits
# ---------------------------------------------------------------------------------------------------------------------------------------
def apply_edits(seq, w0, ops):
    """seq = window text (contig coords [w0, w0+len)); ops (contig 0-based coordinates, non-overlapping):
         ('del', a, b)        delete [a, b)
         ('ins', p, text)     insert text before base p
         ('rep', a, b, text)  replace [a, b) by text
       -> (edited text, pieces)"""
    ev = []
    for op in ops:
        if op[0] == 'del':
            ev.append((op[1], op[2], ''))
        elif op[0] == 'ins':
            ev.append((op[1], op[1], op[2]))
        elif op[0] == 'rep':
            ev.append((op[1], op[2], op[3]))
        else:
            raise ValueError(op)
    ev.sort(key=lambda x: (x[0], x[1]))
    out, pieces, pos, cur = [], [], w0, 0
    for a, b, text in ev:
        assert pos <= a and b >= a and b <= w0 + len(seq), (pos, a, b)
        if a > pos:
            pieces.append((cur, cur + a - pos, pos))
            out.append(seq[pos - w0:a - w0]); cur += a - pos
        if text:
            pieces.append((cur, cur + len(text), -1))
            out.append(text); cur += len(text)
        pos = b
    end = w0 + len(seq)
    if end > pos:
        pieces.append((cur, cur + end - pos, pos))
        out.append(seq[pos - w0:end - w0]); cur += end - pos
    return ''.join(out), pieces


def map_back(pieces, p):
    """record position p (0-based base) -> contig position (0-based base) or None (inserted / replaced base)"""
    starts = [x[0] for x in pieces]
    i = bisect.bisect_right(starts, p) - 1
    if i < 0:
        return None
    s, e, o = pieces[i]
    if p >= e or o < 0:
        return None
    return o + (p - s)


def map_chain(pieces, exons):
    """record-coordinate CDS chain [(a, b)) -> contig chain, or None when an exon boundary base is not an original base"""
    out = []
    for a, b in exons:
        x, y = map_back(pieces, a), map_back(pieces, b - 1)
        if x is None or y is None:
            return None
        out.append((x, y + 1))
    return tuple(out)


# ---------------------------------------------------------------------------------------------------------------------------------------
# dinucleotide-preserving shuffle (Altschul-Erikson random Eulerian walk)
# ---------------------------------------------------------------------------------------------------------------------------------------
def dinuc_shuffle(seq, rng):
    seq = seq.upper()
    assert not NON_ACGT.search(seq)
    if len(seq) < 3:
        return seq
    edges = {c: [] for c in 'ACGT'}
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    verts = [v for v in 'ACGT' if v != last and edges[v]]
    while True:
        lastedge = {v: rng.choice(edges[v]) for v in verts}
        ok = True
        for v in verts:                                     # every vertex must reach `last` through the chosen last edges (no cycle)
            x, seen = v, set()
            while x != last:
                if x in seen or x not in lastedge:
                    ok = False
                    break
                seen.add(x)
                x = lastedge[x]
            if not ok:
                break
        if ok:
            break
    order = {}
    for v in 'ACGT':
        lst = list(edges[v])
        if v in lastedge:
            lst.remove(lastedge[v])
            rng.shuffle(lst)
            lst.append(lastedge[v])
        else:
            rng.shuffle(lst)
        order[v] = lst
    ptr = {v: 0 for v in 'ACGT'}
    out, x = [seq[0]], seq[0]
    for _ in range(len(seq) - 1):
        y = order[x][ptr[x]]
        ptr[x] += 1
        out.append(y); x = y
    return ''.join(out)


def dinuc_counts(s):
    d = {}
    for a, b in zip(s, s[1:]):
        d[a + b] = d.get(a + b, 0) + 1
    return d
