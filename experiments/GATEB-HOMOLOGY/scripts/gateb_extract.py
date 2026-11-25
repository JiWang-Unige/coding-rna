"""CAU CPU 作业里按请求表从一个（gz）基因组切窗口序列（顺序扫描，单线程）。
用法： python gateb_extract.py <request.tsv> <code> <genome.fa.gz> <out.fa>     请求表列：id code seqid start end（0 起点，半开）
输出 FASTA：>id 后跟大写序列（单行）。非 ACGT 保持原样（推理时再换成 N）。
"""
import gzip
import sys

req, code, genome, out = sys.argv[1:5]
want, order = {}, []
for line in open(req):
    i, c, s, a, b = line.rstrip('\n').split('\t')
    if c == code:
        want.setdefault(s, []).append((i, int(a), int(b)))
        order.append(i)
seqs, cur, buf = {}, None, []


def flush():
    if cur in want:
        s = ''.join(buf).upper()
        for i, a, b in want[cur]:
            assert b <= len(s), (i, b, len(s))
            seqs[i] = s[a:b]


with gzip.open(genome, 'rt') as f:
    for line in f:
        if line[0] == '>':
            flush()
            cur, buf = line[1:].split()[0], []
        elif cur in want:
            buf.append(line.strip())
    flush()
missing = [i for i in order if i not in seqs]
assert not missing, missing[:5]
with open(out, 'w') as f:
    for i in order:
        f.write(f'>{i}\n{seqs[i]}\n')
print('extracted', len(order), 'bp', sum(len(v) for v in seqs.values()))
