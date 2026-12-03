"""PANEL-ALTREF step 1: second annotation on the SAME sequences as the panel -> prepared-like dir (reference.gff3 with the panel's sequence names).
Checks sequence identity (per sequence: length + md5 of upper-cased sequence of the alternative FASTA vs the panel genome.fa) before anything is written.
usage: altref_prep.py <key> <alt_gff(.gz)> <alt_fna(.gz)> <name_map.tsv: alt_name<TAB>panel_name> <out_dir>
Stdlib only.
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

HOME = Path.home()
PREP = HOME / 'coding-rna' / 'data' / 'panel' / 'prepared'


def op(p):
    return gzip.open(p, 'rt') if str(p).endswith('.gz') else open(p)


def fasta_md5(path, want):
    out, name, h, n = {}, None, None, 0
    with op(path) as f:
        for line in f:
            if line[0] == '>':
                if name is not None and (want is None or name in want):
                    out[name] = (n, h.hexdigest())
                name = line[1:].split()[0]
                h, n = hashlib.md5(), 0
            elif name is not None and (want is None or name in want):
                s = line.strip().upper().encode()
                h.update(s)
                n += len(s)
        if name is not None and (want is None or name in want):
            out[name] = (n, h.hexdigest())
    return out


def main():
    key, gff, fna, nmap, out = sys.argv[1:6]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    lens = json.load(open(PREP / key / 'lengths.json'))
    panel = fasta_md5(PREP / key / 'genome.fa', set(lens))
    if nmap == 'AUTO_MD5':                      # no name correspondence published: match by (length, md5) of the whole sequence; unmatched panel sequences fail the assert below
        allalt = fasta_md5(fna, None)
        inv = {v: k for k, v in allalt.items()}
        m = {inv[v]: p for p, v in panel.items() if v in inv}
        alt = {a: allalt[a] for a in m}
        json.dump({'alt_n_sequences': len(allalt), 'matched': len(m)}, open(out / 'auto_md5_summary.json', 'w'))
    else:
        m = dict(l.rstrip('\n').split('\t')[:2] for l in open(nmap) if l.strip() and l[0] != '#')
        alt = fasta_md5(fna, set(m))
    ident = {}
    for a, p in m.items():
        if a not in alt:
            continue
        ident[p] = dict(alt=a, len_panel=panel[p][0], len_alt=alt[a][0], md5_equal=panel[p] == alt[a])
    missing = sorted(set(lens) - set(ident))
    if missing:
        print('panel sequences with no identical alternative sequence:', missing)
        json.dump(dict(key=key, missing=missing), open(out / 'sequence_identity.json', 'w'))
        sys.exit('sequences differ')
    bad = [p for p, v in ident.items() if not v['md5_equal']]
    json.dump(dict(key=key, n_sequences=len(ident), n_identical=len(ident) - len(bad), not_identical=bad, per_sequence=ident), open(out / 'sequence_identity.json', 'w'), indent=1)
    print(key, 'sequences', len(ident), 'identical', len(ident) - len(bad), 'not identical', bad)
    assert not bad, 'sequences differ: alternative annotation is not on the identical sequence'
    json.dump(lens, open(out / 'lengths.json', 'w'), indent=1)
    n_gene, n_added = 0, [0]
    with op(gff) as g, open(out / 'reference.gff3', 'w') as f:
        f.write('##gff-version 3\n')
        for k, n in lens.items():
            f.write(f'##sequence-region {k} 1 {n}\n')
        for line in g:
            if line[0] == '#':
                continue
            r = line.rstrip('\n').split('\t')
            if len(r) < 9 or r[0] not in m or r[2] == 'region':
                continue
            r[0] = m[r[0]]
            if r[2] == 'gene':
                n_gene += 1
                if not any(k in r[8] for k in ('gene_biotype=', 'biotype=', 'gene_type=')):       # e.g. EVM / GWH GFF: every gene is an mRNA gene; the reference builder keeps only genes with CDS anyway
                    r[8] = r[8].rstrip(';') + ';gene_biotype=protein_coding'
                    n_added[0] += 1
            f.write('\t'.join(r) + '\n')
    print('genes on scored sequences', n_gene, '; gene_biotype=protein_coding added to', n_added[0])


main()
