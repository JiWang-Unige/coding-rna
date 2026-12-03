"""NTv3 plant annotation (InstaDeepAI/NTv3_annot_plants, released model) on INTRON-EDIT window records -> GFF3 (gene / mRNA / exon / CDS) readable by ie_score_gc.py (tool name NTv3).
Uses the public pipeline code of the HF Space InstaDeepAI/ntv3 (src/genome_annotation/{inference,decoding,model,data}.py; NOT vendored: put a copy on PYTHONPATH via --space-src).
Windows exactly as the pipeline: 1,048,576 bp, central 75 % kept, contig N-padded (contigs here are 40-60 kb => one window each, record placed at the kept-region start), soft-mask NOT used (records.upper.fa, as for the other tools except Vipsania),
bf16 autocast, decoder hmm_constrained (simplified port of the NTv3 decoder, no U12 lane), filters on (internal in-frame stop, CDS < 201 bp dropped).
Optional --probs-out: per-record log-probabilities of the edited junction donor/acceptor classes (post-hoc substitute metric, see REPORT).
usage:  ntv3_infer.py --fasta records.upper.fa --out DIR [--space-src DIR] [--max-records N] [--selftest]"""
import argparse
import sys
import time
from pathlib import Path


def read_fasta(p, maxn=None):
    out, name, buf = [], None, []
    for line in open(p):
        if line[0] == '>':
            if name is not None:
                out.append((name, ''.join(buf)))
                if maxn and len(out) >= maxn:
                    return out
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        out.append((name, ''.join(buf)))
    return out[:maxn] if maxn else out


def to_gff_lines(lines, chrom):
    """decoding.find_genes output (gene / CDS / intron; no mRNA, no exon) -> gene, mRNA, exon, CDS with Parent chains"""
    out, cur = [], None
    for l in lines:
        c = l.split('\t')
        if c[2] == 'gene':
            gid = c[8].split('ID=')[1]
            out.append('\t'.join(c))
            c2 = list(c)
            c2[2], c2[8] = 'mRNA', f'ID={gid}.t1;Parent={gid}'
            out.append('\t'.join(c2))
            cur = gid
        elif c[2] == 'CDS':
            for kind in ('exon', 'CDS'):
                c2 = list(c)
                c2[2], c2[8] = kind, f'ID={cur}.t1.{kind}.{c[3]};Parent={cur}.t1'
                if kind == 'exon':
                    c2[7] = '.'
                out.append('\t'.join(c2))
    return out


def annotate_record(model, tok, seq, name, dev, dtype, I, D, cfg, one_strand):
    pred = I.predict_region(model, tok, seq, name, 0, len(seq), cfg['sequence_length'], cfg['keep'], dev, dtype, one_strand)
    plus, minus = I.decode_region(pred, seq, 'hmm_constrained')
    lines = I.region_genes(plus, minus, seq, name, pred.start)
    return to_gff_lines(lines, name), pred


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--fasta')
    ap.add_argument('--out')
    ap.add_argument('--space-src', default=str(Path.home() / 'ie_root/ntv3/space/src/genome_annotation'))
    ap.add_argument('--max-records', type=int)
    ap.add_argument('--one-strand', action='store_true')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    sys.path.insert(0, str(Path(a.space_src).parent))
    import numpy as np                                   # noqa: E402
    import torch                                          # noqa: E402
    from genome_annotation import decoding as D           # noqa: E402
    from genome_annotation import inference as I          # noqa: E402
    from genome_annotation.data import Tokenizer          # noqa: E402
    if a.selftest:
        # random log-probs: pipeline stitching + decode + gene calling must run end to end
        rng = np.random.default_rng(0)
        seq = ''.join(rng.choice(list('ACGT'), 5000))
        lp = np.log(rng.dirichlet(np.ones(15) * 0.3, 5000).astype(np.float32) + 1e-9)
        st = D.viterbi(lp, D.encode_bases(seq))
        ls = D.find_genes(st, '+', 'rec', D.encode_bases(seq))
        print('selftest genes', sum(1 for l in ls if '\tgene\t' in l), 'gff lines', len(to_gff_lines(ls, 'rec')))
        sys.exit(0)
    dev = torch.device('cuda')
    model = I.load_released('plants', dev)
    kf = model.config.ntv3.get('keep_target_center_fraction', 0.75) if hasattr(model.config, 'ntv3') else 0.75
    cfg = dict(sequence_length=1048576, keep=kf)
    tok = Tokenizer()
    recs = read_fasta(a.fasta, a.max_records)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with open(out / 'prediction.gff3', 'w') as f:
        f.write('##gff-version 3\n')
        for i, (name, seq) in enumerate(recs):
            gl, _ = annotate_record(model, tok, seq, name, dev, torch.bfloat16, I, D, cfg, a.one_strand)
            f.write('\n'.join(gl) + ('\n' if gl else ''))
            if i % 20 == 0:
                print(i, len(recs), round(time.time() - t0), 's', flush=True)
    print('done', len(recs), 'records', round(time.time() - t0), 's')
