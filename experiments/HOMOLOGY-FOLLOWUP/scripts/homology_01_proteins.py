"""协议 42 批次 1：同源检索 / OrthoFinder 的蛋白输入准备（在 ont 上跑，CPU，只读）。
产物（均在 OUT 下，不入库）：
  panel/<物种>.faa          面板参考蛋白：refcache 里每条参考 CDS 链（CDS>=96 bp，按 (seqid,strand,CDS 区间) 去重）从基因组翻译；id = <物种>|<ref id>
  panel/<物种>.tsv          元数据：ref id、gene_id、seqid、链、外显子数、CDS bp、aa 长度、是否 partial、内部终止、起始 M、末端终止
  train_full/<物种>.faa     训练物种 RefSeq 全蛋白组（含同工型；T2 库 = 拟南芥 + 水稻）
  train_primary/<物种>.faa  训练物种每个编码基因取最长蛋白（OrthoFinder 输入）；id = <物种>|<protein_id>
  train_trainchrom/<物种>.faa  catalog 里 training_primary 且 split==train 的转录本翻译（拟南芥 / 水稻用于敏感性库）
  manifest.json             来源 sha256、条数
只处理 10 个面板物种与 10 个训练物种；不触碰 testset2。
"""
import gzip
import hashlib
import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path

HOME = Path.home()
OUT = HOME / 'coding-rna/data/homology_followup/proteins'
M34 = HOME / 'coding-rna/data/m34_train'
P6 = HOME / 'coding-rna/outputs/PANEL-P6'
PANEL_RAW = HOME / 'coding-rna/data/panel/raw'
MIN_CDS = 96
PANEL = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
         'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
TRAIN = ['arabidopsis_thaliana', 'oryza_sativa', 'populus_trichocarpa', 'brachypodium_distachyon', 'solanum_lycopersicum', 'phoenix_dactylifera', 'phaseolus_vulgaris',
         'citrus_sinensis', 'daucus_carota', 'dioscorea_rotundata']
# 面板物种 -> 原始目录前缀（含蛋白与 GFF），由 M34/M30 的下载脚本与 genomes_manifest.json 确定
PANEL_DIR = {}
CODON = {}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
i = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[i]
            i += 1
COMP = str.maketrans('ACGTacgtN', 'TGCAtgcaN')


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for ch in iter(lambda: f.read(1 << 20), b''):
            h.update(ch)
    return h.hexdigest()


def read_fasta(path):
    op = gzip.open if str(path).endswith('.gz') else open
    name, buf = None, []
    with op(path, 'rt') as f:
        for line in f:
            if line[0] == '>':
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf)


def read_fasta_full(path):
    op = gzip.open if str(path).endswith('.gz') else open
    name, buf = None, []
    with op(path, 'rt') as f:
        for line in f:
            if line[0] == '>':
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = line[1:].rstrip('\n'), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf)


def translate(dna):
    return ''.join(CODON.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - len(dna) % 3, 3))


def cds_protein(genome, seqid, strand, cds):
    """cds：[(a,b,phase)] 0 基半开。按转录方向拼接，丢掉首个 CDS 的 phase 碱基。"""
    cds = sorted(cds)
    seq = ''.join(genome[seqid][a:b] for a, b, _ in cds)
    if strand == '-':
        seq = seq.translate(COMP)[::-1]
        ph = int(cds[-1][2]) if str(cds[-1][2]).isdigit() else 0
    else:
        ph = int(cds[0][2]) if str(cds[0][2]).isdigit() else 0
    return translate(seq[ph:])


def write_faa(f, name, seq):
    f.write(f'>{name}\n')
    for i in range(0, len(seq), 80):
        f.write(seq[i:i + 80] + '\n')


def find_panel_dirs():
    gm = json.load(open(P6 / 'genomes/genomes_manifest.json'))
    return {k: Path(v['source']).parent for k, v in gm.items()}


def prep_panel(manifest):
    (OUT / 'panel').mkdir(parents=True, exist_ok=True)
    dirs = find_panel_dirs()
    for sp in PANEL:
        gfa = P6 / f'genomes/{sp}.nuclear.upper.fa'
        genome = dict(read_fasta(gfa))
        seen, rows, n_in = set(), [], 0
        with open(OUT / f'panel/{sp}.faa', 'w') as fo:
            for pk in sorted((P6 / '_refcache').glob('ref_*.pkl')):
                ref = pickle.load(open(pk, 'rb'))
                if ref['species'] != sp:
                    continue
                s = ref['seq']
                for r in ref['refs']:
                    cds = [(int(a), int(b), ph) for a, b, ph in r['CDS']]
                    key = (s, r['strand'], tuple((a, b) for a, b, _ in sorted(cds)))
                    n_in += 1
                    if key in seen:
                        continue
                    seen.add(key)
                    if sum(b - a for a, b, _ in cds) < MIN_CDS:
                        continue
                    prot = cds_protein(genome, s, r['strand'], cds)
                    body = prot.rstrip('*')
                    internal = '*' in body
                    rows.append(dict(ref_id=r['id'], gene_id=r['gene_id'], seqid=s, strand=r['strand'], n_exon=len(cds), cds_bp=sum(b - a for a, b, _ in cds),
                                     aa_len=len(body), partial=int(bool(r.get('partial'))), internal_stop=int(internal), starts_M=int(body[:1] == 'M'),
                                     ends_stop=int(prot.endswith('*'))))
                    write_faa(fo, f'{sp}|{r["id"]}', body.replace('*', 'X'))
        cols = list(rows[0])
        with open(OUT / f'panel/{sp}.tsv', 'w') as f:
            f.write('\t'.join(cols) + '\n')
            for r in rows:
                f.write('\t'.join(str(r[c]) for c in cols) + '\n')
        # 与 NCBI protein.faa 对照：翻译序列精确出现在官方蛋白集中的比例
        pdir = dirs[sp]
        faa = next(pdir.glob('*_protein.faa.gz'))
        official = {q for _, q in read_fasta(faa)}
        mine = [q for _, q in read_fasta(OUT / f'panel/{sp}.faa')]
        exact = sum(q in official for q in mine) / len(mine)
        manifest['panel'][sp] = dict(n_ref_records=n_in, n_unique_chain_ge96=len(rows), n_genes=len({r['gene_id'] for r in rows}),
                                     frac_translation_in_official_faa=round(exact, 4), frac_internal_stop=round(sum(r['internal_stop'] for r in rows) / len(rows), 4),
                                     frac_starts_M=round(sum(r['starts_M'] for r in rows) / len(rows), 4), official_faa=str(faa), official_faa_sha256=sha256(faa),
                                     genome=str(gfa), out_faa_sha256=sha256(OUT / f'panel/{sp}.faa'))
        print(sp, manifest['panel'][sp], flush=True)


def parse_gff_gene_map(gff):
    """protein_id -> (gene_id, seqid)（经 CDS->RNA->gene）。gff 可为 .gz 或明文。"""
    rna_gene, prot_rna, prot_seq = {}, {}, {}
    op = gzip.open if str(gff).endswith('.gz') else open
    with op(gff, 'rt') as f:
        for line in f:
            if line[0] == '#':
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9 or p[2] not in ('mRNA', 'CDS', 'transcript'):
                continue
            at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            if p[2] == 'CDS':
                if 'protein_id' in at:
                    prot_rna[at['protein_id']] = at.get('Parent', '').split(',')[0]
                    prot_seq[at['protein_id']] = p[0]
            else:
                rna_gene[at.get('ID')] = at.get('Parent', '').split(',')[0]
    return {q: (rna_gene.get(r, r), prot_seq[q]) for q, r in prot_rna.items()}


def prep_train(manifest):
    for sub in ('train_full', 'train_primary', 'train_trainchrom'):
        (OUT / sub).mkdir(parents=True, exist_ok=True)
    legacy = M34 / 'raw/legacy_proteins'
    ms = HOME / 'coding-rna/data/m1_screen'
    src = {'arabidopsis_thaliana': (next(legacy.glob('GCF_000001735.4*_protein.faa.gz')), ms / 'arabidopsis_thaliana/reference.gff3'),
           'oryza_sativa': (next(legacy.glob('GCF_034140825.1*_protein.faa.gz')), ms / 'oryza_sativa/reference.full.gff3')}
    acc = {'populus_trichocarpa': 'GCF_000002775.5', 'brachypodium_distachyon': 'GCF_000005505.3', 'solanum_lycopersicum': 'GCF_036512215.1',
           'phoenix_dactylifera': 'GCF_054393675.1', 'phaseolus_vulgaris': 'GCF_000499845.2', 'citrus_sinensis': 'GCF_022201045.2', 'daucus_carota': 'GCF_001625215.2',
           'dioscorea_rotundata': 'GCF_009730915.1'}
    for sp in TRAIN:
        if sp in acc:
            d = next(p for p in (M34 / 'raw').iterdir() if p.name.startswith(acc[sp]))
            faa, gff = next(d.glob('*_protein.faa.gz')), next(d.glob('*_genomic.gff.gz'))
        else:
            faa, gff = src[sp]
        recs = list(read_fasta(faa))
        with open(OUT / f'train_full/{sp}.faa', 'w') as fo:
            for n, s in recs:
                write_faa(fo, f'{sp}|{n}', s)
        info = dict(faa=str(faa), faa_sha256=sha256(faa), n_full=len(recs), gff=str(gff), gff_sha256=sha256(gff))
        gm = parse_gff_gene_map(gff)
        best = {}
        for n, s in recs:
            if n not in gm:
                continue
            g = gm[n][0]
            if g not in best or len(s) > len(best[g][1]):
                best[g] = (n, s)
        info['n_primary'] = len(best)
        info['n_without_gene'] = sum(1 for n, _ in recs if n not in gm)
        with open(OUT / f'train_primary/{sp}.faa', 'w') as fo:
            for g, (n, s) in sorted(best.items()):
                write_faa(fo, f'{sp}|{n}', s)
        info['primary_faa_sha256'] = sha256(OUT / f'train_primary/{sp}.faa')
        # 敏感性库：只含 M34 训练染色体（catalog summary.split_of == train）上的蛋白（全部同工型）
        summ = json.load(open(M34 / 'catalog' / sp / 'summary.json'))
        trc = {c for c, v in summ['split_of'].items() if v == 'train'}
        n = 0
        with open(OUT / f'train_trainchrom/{sp}.faa', 'w') as fo:
            for q, s in recs:
                if q in gm and gm[q][1] in trc:
                    write_faa(fo, f'{sp}|{q}', s)
                    n += 1
        info['train_contigs'] = sorted(trc)
        info['n_trainchrom'] = n
        info['trainchrom_faa_sha256'] = sha256(OUT / f'train_trainchrom/{sp}.faa')
        manifest['train'][sp] = info
        print(sp, info, flush=True)


if __name__ == '__main__':
    manifest = dict(panel={}, train={})
    what = sys.argv[1:] or ['panel', 'train']
    if 'panel' in what:
        prep_panel(manifest)
    if 'train' in what:
        prep_train(manifest)
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(manifest, open(OUT / f'manifest_{"_".join(what)}.json', 'w'), indent=1)
