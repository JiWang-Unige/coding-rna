"""协议 42 §3.2 C5-1 的 GPU 步骤：只在需要的位点（真位点 + 竞争位点的切口两侧各 4 个碱基）抽取 T2 编码器的特征，不存整窗口特征。
编码、朝向、6-bp 均值池化、窗口网格与归属规则与关卡 C / G02 生产推理完全相同（M34 pc2 后端；T2 = model_002304.pt，含它的 LoRA），所以 `pool` 就是 T2 头看到的 token 向量，
`one` 是同一编码器的未池化 1-bp 特征（B2 臂）。`conv` 是 T2 头自带的 DNA 卷积（已训练、冻结）在该碱基的 32 维输出。
用法（所有参数来自环境变量，见 cau/c5_1_rc.sh；本地不运行）：
    M34_BACKEND=pc2 python c5_1_extract.py --repo R --model model.pt --fasta dev_windows.fa --groups groups.json.gz --out DIR [--ids a,b|all|@file] [--shard 100]
输出：DIR/raw/s?????.npz（断点续跑，一个分片 = 一批窗口）、DIR/extract_log.jsonl、DIR/extract_summary.json。
"""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault('M34_BACKEND', 'pc2')
import numpy as np                                        # noqa: E402
import c5_1_common as C                                   # noqa: E402
import hf_common as H                                     # noqa: E402


def read_fasta_subset(path, keep):
    out, cur, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line[0] == '>':
                if cur is not None and cur in keep:
                    out[cur] = ''.join(buf)
                cur, buf = line[1:].strip().split()[0], []
            elif cur in keep:
                buf.append(line.strip())
    if cur is not None and cur in keep:
        out[cur] = ''.join(buf)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', required=True, help='含 experiments/M34-NTV2-SCALEUP 等冻结代码的仓库副本（只读）')
    ap.add_argument('--model', required=True)
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--groups', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--ids', default='all')
    ap.add_argument('--shard', type=int, default=100)
    ap.add_argument('--batch', type=int, default=4)
    args = ap.parse_args()
    R = Path(args.repo)
    sys.path.insert(0, str(R / 'experiments' / 'M34-NTV2-SCALEUP' / 'scripts'))
    import torch                                          # noqa: E402
    import m34_train_common as T                          # noqa: E402  （第一个导入：定后端、设路径）
    import m34_backend as BK                              # noqa: E402
    A, G = T.A, T.G
    import manifest as MF                                 # noqa: E402

    out = Path(args.out)
    (out / 'raw').mkdir(parents=True, exist_ok=True)
    groups = C.load_groups(args.groups)
    plan = C.plan_sites(groups)
    if args.ids == 'all':
        ids = sorted(plan)
    else:
        ids = open(args.ids[1:]).read().split() if args.ids.startswith('@') else args.ids.split(',')
        ids = sorted(i for i in ids if i in plan)
    strand_of = {g['window']: g['strand'] for g in groups}
    seqs = read_fasta_subset(args.fasta, set(ids))
    assert len(seqs) == len(ids), (len(seqs), len(ids))

    st = torch.load(args.model, map_location='cpu', weights_only=False)
    assert st.get('lora'), 'T2 checkpoint is expected to carry its LoRA (pc2 M34)'
    head = BK.new_head(st['config'])
    head.load_state_dict(st['model'])
    dna_conv = head.eval().requires_grad_(False).to('cuda').shared.dna
    ctx = BK.load_for_inference(st)
    torch.cuda.reset_peak_memory_stats()
    dev = 'cuda'
    t_began = time.perf_counter()
    log = open(out / 'extract_log.jsonl', 'a')
    tot = dict(shards=0, windows=0, sites=0, enc_windows=0, enc_s=0.0, gather_s=0.0, write_s=0.0, conv_s=0.0)

    for si in range(0, len(ids), args.shard):
        chunk = ids[si:si + args.shard]
        path = out / 'raw' / f's{si // args.shard:05d}.npz'
        if path.exists():
            continue
        W, CUT, R6, EDGE, POOL, ONE, CONV = [], [], [], [], [], [], []
        row = dict(shard=si // args.shard, windows=len(chunk), sites=0, enc_windows=0, enc_s=0.0, conv_s=0.0, gather_s=0.0)
        for wid in chunk:
            sl = re.sub('[^ACGT]', 'N', seqs[wid])
            L = len(sl)
            strand = strand_of[wid]
            geo = H.Geometry(L)
            cuts = sorted(plan[wid])
            infos = [C.slot_info(c, L, strand, geo) for c in cuts]
            keep = [(c, inf) for c, inf in zip(cuts, infos) if inf is not None]
            if len(keep) != len(cuts):
                raise ValueError(f'slot outside window {wid}')
            used = sorted({w for _, inf in keep for w, _, _, _ in inf})
            gen = [sl[geo.wins[w][0]:geo.wins[w][1]] for w in used]
            t0 = time.perf_counter()
            feats = A.encode_windows(ctx.enc, gen, ctx.layer, batch=args.batch)
            torch.cuda.synchronize()
            t1 = time.perf_counter()
            per = {}
            for k, w in enumerate(used):
                oriented = gen[k] if strand == '+' else MF.rc(gen[k])
                of = A.orient(feats[k], strand)                                    # [n,1536] 定向 1-bp 特征
                pooled = A.pool_tokens(of)                                         # [1366,1536]，与 T2 头的输入相同
                n = len(oriented)
                dna = G.one_hot(oriented, A.HEAD_W)[None].to(dev)
                mask = (torch.arange(A.HEAD_W, device=dev) < n)[None, :, None]
                with torch.no_grad():
                    conv = dna_conv((dna * mask).transpose(1, 2)).transpose(1, 2)[0, :n]   # [n,32]
                per[w] = (of, pooled, conv, n)
            torch.cuda.synchronize()
            t2 = time.perf_counter()
            ns = len(keep)
            one = torch.zeros(ns, C.N_SLOTS, 1536, dtype=torch.float16, device=dev)
            pool = torch.zeros_like(one)
            conv_o = torch.zeros(ns, C.N_SLOTS, 32, dtype=torch.float16, device=dev)
            for w in used:
                of, pooled, conv, n = per[w]
                sel = [(s, k, o, tok) for s, (_, inf) in enumerate(keep) for k, (ww, o, tok, _) in enumerate(inf) if ww == w]
                s_i, k_i, o_i, t_i = (torch.tensor(v, device=dev) for v in zip(*sel))
                one[s_i, k_i] = of[o_i].to(torch.float16)
                pool[s_i, k_i] = pooled[t_i].to(torch.float16)
                conv_o[s_i, k_i] = conv[o_i].to(torch.float16)
            if not (bool(torch.isfinite(one).all()) and bool(torch.isfinite(pool).all()) and bool(torch.isfinite(conv_o).all())):
                raise ValueError(f'non-finite feature in {wid}')
            POOL.append(pool.cpu().numpy()); ONE.append(one.cpu().numpy()); CONV.append(conv_o.cpu().numpy())
            W += [wid] * ns
            CUT += [c for c, _ in keep]
            R6 += [C.cut_residue(inf) for _, inf in keep]
            EDGE += [min(geo.edge_dist(C.gen_pos(c + k, L, strand))[0] for k in (C.SLOT_LO, C.SLOT_HI - 1)) for c, _ in keep]
            torch.cuda.synchronize()
            t3 = time.perf_counter()
            row['sites'] += ns; row['enc_windows'] += len(used); row['enc_s'] += t1 - t0; row['conv_s'] += t2 - t1; row['gather_s'] += t3 - t2
            del feats, per, one, pool, conv_o
        t4 = time.perf_counter()
        np.savez(str(path) + '.tmp.npz', win=np.array(W), cut=np.array(CUT, dtype=np.int32), r=np.array(R6, dtype=np.int8), edge=np.array(EDGE, dtype=np.int32),
                 pool=np.concatenate(POOL), one=np.concatenate(ONE), conv=np.concatenate(CONV))
        os.replace(str(path) + '.tmp.npz', path)
        row['write_s'] = time.perf_counter() - t4
        row['peak_GB'] = round(torch.cuda.max_memory_allocated() / 2**30, 2)
        row['t'] = round(time.perf_counter() - t_began, 1)
        for k in ('windows', 'sites', 'enc_windows', 'enc_s', 'gather_s', 'write_s', 'conv_s'):
            tot[k] += row.get(k, 0)
        tot['shards'] += 1
        log.write(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}) + '\n'); log.flush()
        print(json.dumps(row), flush=True)
    tot['wall_s'] = time.perf_counter() - t_began
    tot['peak_GB'] = torch.cuda.max_memory_allocated() / 2**30
    tot['completed'] = True
    json.dump(tot, open(out / 'extract_summary.json', 'w'), indent=1)
    print(json.dumps(tot), flush=True)


if __name__ == '__main__':
    main()
