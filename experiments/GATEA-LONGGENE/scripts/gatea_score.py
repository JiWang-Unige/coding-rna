"""协议 38 §4.3 打分：精确 CDS 链命中（与 long_gene_strata.py / 报告 31、36、37 同一规则：预测链 CDS >= 96 bp，键 = (seqid, 链, 外显子元组)），
窗口内预测基因数，以及未命中参考的 M29 R4 结构分类（long_gene_strata.classify，其中 split = 拆分、merge = 融合）。只解码了参考所在链，所以 wrong_strand_only 不会出现。
用法： gatea_score.py --manifest M.json --chains DIR/chains --out rows.json [--ids ...]
"""
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'C3-CALIB' / 'scripts'))
import long_gene_strata as LGS                            # noqa: E402
R4 = LGS.R4
MIN_BP = R4.MIN_BP
MIN_CDS = 96
CONDS = ('B', 'A2', 'A1')


def score_window(rec, chains, infeasible=False):
    seqid, strand = rec['seqid'], rec['strand']
    Er = [tuple(e) for e in rec['cds']]
    k = (seqid, strand, tuple(Er))
    preds = {}
    for c in chains:
        ex = tuple((int(a), int(b)) for a, b in c['exons'])
        if sum(b - a for a, b in ex) >= MIN_CDS:
            kk = (seqid, strand, ex)
            preds.setdefault(kk, dict(key=kk, strand=strand, exons=list(ex)))
    ref_index = R4.Index([dict(strand=strand, exons=[tuple(e) for e in x['exons']], id=x['id']) for x in rec['neighbors']]
                         + [dict(strand=strand, exons=list(Er), id=rec['ref_id'])])
    iso_keys = {(seqid, strand, tuple(tuple(e) for e in ex)) for ex in rec['other_isoforms']}
    cat = LGS.classify(dict(strand=strand, id=rec['ref_id']), k, Er, R4.Index(list(preds.values())), preds, ref_index, iso_keys)
    return dict(hit=int(cat == 'hit'), n_pred=len(preds), cat=cat, infeasible=int(infeasible))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--chains', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--ids', default='')
    args = ap.parse_args()
    recs = {w['id']: w for w in json.load(open(args.manifest))['windows']}
    ids = args.ids.split(',') if args.ids else sorted({p.name.rsplit('_', 1)[0] for p in Path(args.chains).glob('*.json')})
    rows = []
    for wid in ids:
        rec = recs[wid]
        row = dict(id=wid, species=rec['species'], span=rec['span'], n_exons=rec['n_exons'], longest_intron=rec['longest_intron'], full_genome_hit=rec['full_genome_hit'])
        for c in CONDS:
            p = Path(args.chains) / f'{wid}_{c}.json'
            if not p.exists():
                continue
            d = json.load(open(p))
            row[c] = score_window(rec, d['chains'], d['infeasible'])
            row[c]['decode_seconds'] = d['decode_seconds']
        rows.append(row)
    json.dump(rows, open(args.out, 'w'), indent=1)
    print(f'windows {len(rows)}')
    for c in CONDS:
        r = [x[c] for x in rows if c in x]
        if not r:
            continue
        cats = Counter(x['cat'] for x in r)
        print(f"{c:3s} hit {sum(x['hit'] for x in r)}/{len(r)} ({100 * sum(x['hit'] for x in r) / len(r):.1f}%)  mean n_pred {sum(x['n_pred'] for x in r) / len(r):.2f}  "
              f"split {cats['split']} merge {cats['merge']}  infeasible {sum(x['infeasible'] for x in r)}  misses {dict(cats.most_common())}")


if __name__ == '__main__':
    main()
