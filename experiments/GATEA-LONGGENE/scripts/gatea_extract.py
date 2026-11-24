"""在 ont 上按窗口请求表切出序列（只读面板 prepared 基因组，顺序扫描，不建索引；低优先级、单线程）。
用法： python3 gatea_extract.py <request.tsv> <prepared_root> <out.fa>      请求表列：id species seqid start end（0 起点，半开）
输出 FASTA：>id 后跟大写序列（单行）。非 ACGT 保持原样（推理时再换成 N）。
"""
import sys
from collections import defaultdict

req, prep, out = sys.argv[1:4]
want = defaultdict(list)                                  # (species, seqid) -> [(id, a, b)]
order = []
for line in open(req):
    i, sp, seq, a, b = line.rstrip('\n').split('\t')
    want[(sp, seq)].append((i, int(a), int(b)))
    order.append(i)
seqs = {}
for sp in sorted({k[0] for k in want}):
    need = {k[1] for k in want if k[0] == sp}
    cur, buf = None, []
    def flush():
        if cur in need:
            s = ''.join(buf).upper()
            for i, a, b in want[(sp, cur)]:
                assert b <= len(s), (i, b, len(s))
                seqs[i] = s[a:b]
    with open(f'{prep}/{sp}/genome.fa') as f:
        for line in f:
            if line[0] == '>':
                flush()
                cur, buf = line[1:].split()[0], []
            elif cur in need:
                buf.append(line.strip())
        flush()
    print(sp, 'done', flush=True)
missing = [i for i in order if i not in seqs]
assert not missing, missing[:5]
with open(out, 'w') as f:
    for i in order:
        f.write(f'>{i}\n{seqs[i]}\n')
