"""协议 41 §5.4 hint 覆盖率（描述性；Mac CPU；全部面板参考，不抽样；另给 ≥10 kb 层与 DEV 验证染色体）。
指标（只算与参考同链的 hint）：
  any_cds      有 >= 1 个 CDS hint 与参考 CDS 外显子重叠的参考比例
  cds_bp       参考 CDS 碱基被 CDS hint 覆盖的比例（合并碱基）
  intron_exact 参考内含子被内含子 hint 精确命中（两端都对）的比例
  all_introns  全部内含子都被精确命中的多外显子参考比例
用法： python gateb_coverage.py <c3_data_root> <hints_dir> <out.json>
"""
import glob
import json
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(EXP.parent / 'M30-HOLDOUT-ADAPT' / 'scripts'))
import m30_common as _M30                                # noqa: E402,F401
import m29_common as M29                                 # noqa: E402
import gateb_hints as GH                                 # noqa: E402
from gateb_prep import CORE10, CODES                     # noqa: E402


def merged_cover(ivs, a, b):
    """区间列表 ivs 在 [a, b) 内覆盖的碱基数。"""
    pts = sorted((max(x, a), min(y, b)) for x, y in ivs if x < b and y > a)
    tot, cur = 0, a
    for x, y in pts:
        x = max(x, cur)
        if y > x:
            tot += y - x
            cur = y
    return tot


class Acc:
    def __init__(self):
        self.n = self.any = self.cds = self.cds_hit = self.intr = self.intr_hit = self.multi = self.multi_all = 0

    def add(self, ex, tr_c, tr_i, seqid, strand):
        self.n += 1
        lo, hi = ex[0][0], ex[-1][1]
        c = tr_c.query(lo, hi) if tr_c else []
        cov = sum(merged_cover(c, a, b) for a, b in ex)
        self.cds += sum(b - a for a, b in ex)
        self.cds_hit += cov
        self.any += cov > 0
        if len(ex) > 1:
            iset = set(tr_i.query(lo, hi)) if tr_i else set()
            introns = [(ex[k][1], ex[k + 1][0]) for k in range(len(ex) - 1)]
            h = sum(i in iset for i in introns)
            self.intr += len(introns)
            self.intr_hit += h
            self.multi += 1
            self.multi_all += h == len(introns)

    def out(self):
        r = lambda a, b: 100.0 * a / b if b else float('nan')          # noqa: E731
        return dict(n=self.n, any_cds=r(self.any, self.n), cds_bp=r(self.cds_hit, self.cds), intron_exact=r(self.intr_hit, self.intr),
                    all_introns=r(self.multi_all, self.multi), n_multi=self.multi, n_introns=self.intr)


def main():
    root, hdir, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    post_root = root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2'
    res = {}
    tot_all, tot_10 = Acc(), Acc()
    for sp in CORE10:
        f = hdir / f'{CODES[sp]}.tsv.gz'
        if not f.exists():
            continue
        tr = GH.read_tsv(f)
        acc, acc10 = Acc(), Acc()
        for s in sorted({Path(x).name.rsplit('_', 1)[0] for x in glob.glob(str(post_root / sp / 'tau1' / '*.json'))}):
            ref = pickle.load(open(root / 'PANEL-P6' / '_refcache' / f'ref_{s}.pkl', 'rb'))
            seen = set()
            for r in ref['refs']:
                k = M29.key(r)
                if k in seen:
                    continue
                seen.add(k)
                ex = sorted((int(a), int(b)) for a, b, *_ in r['CDS'])
                if sum(b - a for a, b in ex) < 96:
                    continue
                args = (ex, tr.get((s, r['strand'], 'C')), tr.get((s, r['strand'], 'I')), s, r['strand'])
                for a in (acc, tot_all):
                    a.add(*args)
                if ex[-1][1] - ex[0][0] >= 10000:
                    for a in (acc10, tot_10):
                        a.add(*args)
        res[sp] = dict(all=acc.out(), span10=acc10.out())
        print(sp, json.dumps(res[sp]['all']), flush=True)
    res['panel_pooled'] = dict(all=tot_all.out(), span10=tot_10.out())
    truth = json.load(open(EXP / 'data' / 'dev_truth.json'))
    for sp in ('arabidopsis_thaliana', 'oryza_sativa'):
        f = hdir / f'{CODES[sp]}.tsv.gz'
        if not f.exists():
            continue
        tr = GH.read_tsv(f)
        acc, seen = Acc(), set()
        for r in truth[sp]['refs']:
            ex = sorted((int(a), int(b)) for a, b in r['CDS'])
            k = (r['seqid'], r['strand'], tuple(ex))
            if k in seen or sum(b - a for a, b in ex) < 96:
                continue
            seen.add(k)
            acc.add(ex, tr.get((r['seqid'], r['strand'], 'C')), tr.get((r['seqid'], r['strand'], 'I')), r['seqid'], r['strand'])
        res['dev_' + sp] = dict(all=acc.out())
        print('dev', sp, json.dumps(res['dev_' + sp]['all']))
    json.dump(res, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
