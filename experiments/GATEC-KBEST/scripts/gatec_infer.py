"""协议 39 §4：每个窗口编码一次（参考链），得到 top-1（精确 Viterbi，关卡 A 冻结解码器副本，许可全真）与 K 个 FFBS 样本（gatec_ffbs，GPU 批量）。
编码与 gatea_infer.py 相同（M34 region_potentials，pc2，T2 step 2304，tau = 1）。
用法： M34_BACKEND=pc2 gatec_infer.py --model model_002304.pt --windows windows.fa --manifest windows_manifest.json --out DIR
        [--ids c0001,...|all] [--K 64] [--batch 16] [--ckpt 512] [--seed 0] [--decode-workers 4] [--cpus ...]
输出： DIR/res/<id>.json（断点续跑）：top1 = 窗口内全部 Viterbi 基因（基因组坐标），structs = 与参考 CDS 跨度重叠的不同样本结构，
       samples = 每个样本含哪些 structs 下标（按样本顺序）；以及 logZ、Viterbi 得分、种子、批号。DIR/run_summary.json。
"""
import argparse
import json
import multiprocessing as mp
import os
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP / 'M34-NTV2-SCALEUP' / 'scripts'))
import numpy as np                                        # noqa: E402
import torch                                              # noqa: E402
import m34_train_common as T                              # noqa: E402  （第一个导入：定后端、设路径）
import m34_backend as BK                                  # noqa: E402
for p in (HERE, EXP / 'GATEA-LONGGENE' / 'scripts'):
    if str(p) not in sys.path:
        sys.path.append(str(p))

M = T.M


def read_fasta(path, keep):
    out, cur, buf = {}, None, []
    for line in open(path):
        if line[0] == '>':
            if cur is not None and (keep is None or cur in keep):
                out[cur] = ''.join(buf)
            cur, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if cur is not None and (keep is None or cur in keep):
        out[cur] = ''.join(buf)
    return out


def _worker_init(cpus):
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(1)
    import a1_common
    a1_common.repoint()
    import gatea_decode as D
    seq = 'CC' + 'ATG' + 'GCT' * 4 + 'TAA' + 'CC'
    D.decode_masked(seq, torch.zeros((len(seq), 15)), None, 128)


def _to_genomic(chain, L, strand, ws):
    from src.m28.c0_decode import genomic_chain
    return tuple((int(x) + ws, int(y) + ws) for x, y in genomic_chain(chain, 0, L, strand))


def _window_job(rec, oriented, lg, paths, meta, out_dir):
    """CPU：Viterbi（冻结副本）+ 样本路径转结构，写结果。lg float32 [L,15]（定向），paths uint8 [K,L]（定向，已去掉补齐）。"""
    import gatea_decode as D
    import gatec_ffbs as F
    L = len(oriented)
    strand, ws = rec['strand'], rec['ws']
    lo, hi = rec['cds'][0][0], rec['cds'][-1][1]
    t0 = time.perf_counter()
    r = D.decode_masked(oriented, torch.from_numpy(lg), None, 128)
    vit_s = time.perf_counter() - t0
    top1 = [dict(exons=[list(e) for e in _to_genomic(c, L, strand, ws)], gain=float(g)) for c, g in zip(r['chains'], r['chain_gains'])]
    structs, index, samples, scores = [], {}, [], []
    for k in range(paths.shape[0]):
        p = paths[k]
        scores.append(F.path_score(p, lg))
        cur = []
        for c in F.path_to_chains(p):
            g = _to_genomic(c, L, strand, ws)
            if g[0][0] < hi and g[-1][1] > lo:
                if g not in index:
                    index[g] = len(structs)
                    structs.append([list(e) for e in g])
                cur.append(index[g])
        samples.append(cur)
    out = dict(id=rec['id'], strand=strand, start=ws, end=rec['we'], top1=top1, viterbi_score=r['gain'], structs=structs, samples=samples,
               sample_scores=scores, viterbi_seconds=vit_s, **meta)
    outj = Path(out_dir) / 'res' / f"{rec['id']}.json"
    json.dump(out, open(str(outj) + '.tmp', 'w'))
    os.replace(str(outj) + '.tmp', outj)
    return dict(id=rec['id'], L=L, viterbi_s=round(vit_s, 3), extract_s=round(time.perf_counter() - t0 - vit_s, 3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', required=True)
    ap.add_argument('--windows', required=True)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--ids', default='all')
    ap.add_argument('--K', type=int, default=64)
    ap.add_argument('--batch', type=int, default=16)
    ap.add_argument('--ckpt', type=int, default=512)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--decode-workers', type=int, default=4)
    ap.add_argument('--cpus', default='')
    args = ap.parse_args()
    import gatec_ffbs as F
    out = Path(args.out)
    (out / 'res').mkdir(parents=True, exist_ok=True)
    cpus = M.parse_cpus(args.cpus)
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(2)
    recs = {w['id']: w for w in json.load(open(args.manifest))['windows']}
    ids = list(recs) if args.ids == 'all' else args.ids.split(',')
    ids.sort(key=lambda i: (-(recs[i]['we'] - recs[i]['ws']), i))           # 按长度分批，补齐最少；批号与种子由此确定
    batches = [ids[i:i + args.batch] for i in range(0, len(ids), args.batch)]
    seqs = read_fasta(args.windows, set(ids))
    st = torch.load(args.model, map_location='cpu', weights_only=False)
    model = BK.new_head(st['config'])
    model.load_state_dict(st['model'])
    model = model.eval().requires_grad_(False).to('cuda')
    ctx = BK.load_for_inference(st)
    Tb = F.Tables(128, device='cuda')
    torch.cuda.reset_peak_memory_stats()
    pool = mp.get_context('spawn').Pool(args.decode_workers, initializer=_worker_init, initargs=(cpus,))
    began, jobs, log = time.perf_counter(), [], []
    import manifest as MF
    for bi, batch in enumerate(batches):
        todo = [w for w in batch if not (out / 'res' / f'{w}.json').exists()]
        if not todo:
            continue
        while sum(not j.ready() for j in jobs) >= 3 * args.decode_workers:          # 背压
            time.sleep(0.5)
        t0 = time.perf_counter()
        oriented, lgs = [], []
        for wid in batch:                                   # 整批重做（种子与补齐只由批确定）
            rec = recs[wid]
            sl = re.sub('[^ACGT]', 'N', seqs[wid])
            assert len(sl) == rec['we'] - rec['ws'], (wid, len(sl))
            pots, _ = BK.region_potentials(model, ctx, sl, [rec['strand']])
            oriented.append(sl if rec['strand'] == '+' else MF.rc(sl))
            lgs.append(pots[rec['strand']].float())
        torch.cuda.synchronize()
        t1 = time.perf_counter()
        gen = torch.Generator(device='cuda').manual_seed(args.seed * 1_000_003 + bi)
        codes, gain, off = F.prepare_batch(Tb, oriented, lgs)
        cps = F.backward_filter(Tb, codes, gain, ckpt=args.ckpt)
        logz = F.log_partition(cps, Tb).cpu().numpy()
        paths = F.forward_sample(Tb, codes, gain, off, cps, args.K, ckpt=args.ckpt, generator=gen).cpu().numpy()
        del cps, codes, gain
        torch.cuda.synchronize()
        t2 = time.perf_counter()
        offs = off.cpu().numpy()
        for j, wid in enumerate(batch):
            if wid not in todo:
                continue
            meta = dict(logZ=float(logz[j]), K=args.K, seed=args.seed, batch_index=bi, batch_ids=batch)
            jobs.append(pool.apply_async(_window_job, (recs[wid], oriented[j], lgs[j].numpy(), paths[j, :, offs[j]:].copy(), meta, str(out))))
        rowlog = dict(event='batch', bi=bi, n=len(batch), Lmax=int(max(len(s) for s in oriented)), kb=round(sum(len(s) for s in oriented) / 1000, 1),
                      encode_s=round(t1 - t0, 2), ffbs_s=round(t2 - t1, 2), t=round(time.perf_counter() - began, 1),
                      peak_GB=round(torch.cuda.max_memory_allocated() / 2**30, 2))
        log.append(rowlog)
        print(json.dumps(rowlog), flush=True)
    dec = [j.get() for j in jobs]
    pool.close(); pool.join()
    wall = time.perf_counter() - began
    kb = sum(r['kb'] for r in log)
    summary = dict(completed=True, model=args.model, step=st.get('step'), K=args.K, batch=args.batch, ckpt=args.ckpt, seed=args.seed, windows=len(ids),
                   windows_run=len(dec), kb_single_strand=kb, wall_seconds=wall, encode_seconds=sum(r['encode_s'] for r in log),
                   ffbs_seconds=sum(r['ffbs_s'] for r in log), viterbi_seconds=sum(d['viterbi_s'] for d in dec), extract_seconds=sum(d['extract_s'] for d in dec),
                   peak_gpu_alloc_GB=torch.cuda.max_memory_allocated() / 2**30, batches=log)
    json.dump(summary, open(out / 'run_summary.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != 'batches'}), flush=True)


if __name__ == '__main__':
    main()
