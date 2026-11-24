"""协议 38 §4：同一窗口编码一次、解码三次（B / A2 / A1），只解码参考所在链。
编码、拼接、头、15 角色势能全部是 M34 面板推理的代码（m34_backend.region_potentials，pc2 后端，T2 模型，tau = 1 的 MAP 解码，exon 上限 128、检查点 8192），
这里只换掉解码前的一步：势能不改，按条件给解码器一个角色许可掩码（gatea_masks / gatea_decode）。B 条件的许可全真，与冻结解码器逐位相同（单元测试）。
用法： M34_BACKEND=pc2 gatea_infer.py --model model_002304.pt --windows windows.fa --manifest windows_manifest.json --out DIR [--ids w0001,...|all] [--conds B,A2,A1]
        [--decode-workers 4] [--cpus ...]
输出： DIR/chains/<id>_<cond>.json（可断点续跑）、DIR/run_summary.json（每窗口编码/解码耗时）。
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
sys.path.insert(0, str(HERE.parents[1] / 'M34-NTV2-SCALEUP' / 'scripts'))
import numpy as np                                        # noqa: E402
import torch                                              # noqa: E402
import m34_train_common as T                              # noqa: E402  （第一个导入：定后端、设路径）
import m34_backend as BK                                  # noqa: E402
if str(HERE) not in sys.path:
    sys.path.append(str(HERE))

M = T.M
CONDS = ('B', 'A2', 'A1')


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
    t0 = time.perf_counter()                              # JIT 预热（不计入解码耗时）
    seq = 'CC' + 'ATG' + 'GCT' * 4 + 'TAA' + 'CC'
    D.decode_masked(seq, torch.zeros((len(seq), 15)), None, 128)
    print(json.dumps(dict(event='worker_ready', pid=os.getpid(), jit_s=round(time.perf_counter() - t0, 1))), file=sys.stderr, flush=True)


def _window_job(rec, seq, pot_path, out_dir, conds, keep_pot):
    import gatea_decode as D
    import gatea_masks as K
    import manifest as MF
    from src.m28.c0_decode import genomic_chain
    lg = torch.from_numpy(np.load(pot_path))
    L = len(seq)
    assert lg.shape == (L, 15) and lg.dtype == torch.float32
    strand, ws, we = rec['strand'], rec['ws'], rec['we']
    oriented = seq if strand == '+' else MF.rc(seq)
    res = {}
    for cond in conds:
        allow = K.allow_mask(cond, [tuple(e) for e in rec['cds']], ws, we, strand)
        t0 = time.perf_counter()
        infeasible = False
        try:
            r = D.decode_masked(oriented, lg, allow, 128)
        except D.Infeasible:
            infeasible, r = True, dict(chains=(), gain=float('nan'), chain_gains=())
        sec = time.perf_counter() - t0
        chains = []
        for chain, gain in zip(r['chains'], r['chain_gains']):
            g = genomic_chain(chain, 0, L, strand)
            chains.append(dict(exons=[(int(x) + ws, int(y) + ws) for x, y in g], gain=float(gain)))
        outj = Path(out_dir) / 'chains' / f"{rec['id']}_{cond}.json"
        json.dump(dict(id=rec['id'], cond=cond, strand=strand, start=ws, end=we, chains=chains, total_gain=r['gain'], decode_seconds=sec, infeasible=infeasible,
                       masked_positions=0 if allow is None else int((~allow).any(axis=1).sum())), open(str(outj) + '.tmp', 'w'))
        os.replace(str(outj) + '.tmp', outj)
        res[cond] = round(sec, 3)
    if not keep_pot:
        os.remove(pot_path)
    return dict(id=rec['id'], L=L, decode_s=res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', required=True)
    ap.add_argument('--windows', required=True)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--ids', default='all')
    ap.add_argument('--conds', default='B,A2,A1')
    ap.add_argument('--decode-workers', type=int, default=4)
    ap.add_argument('--cpus', default='')
    ap.add_argument('--keep-pot', action='store_true')
    args = ap.parse_args()
    conds = tuple(args.conds.split(','))
    assert set(conds) <= set(CONDS)
    out = Path(args.out)
    for sub in ('pot', 'chains'):
        (out / sub).mkdir(parents=True, exist_ok=True)
    cpus = M.parse_cpus(args.cpus)
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(2)
    recs = {w['id']: w for w in json.load(open(args.manifest))['windows']}
    ids = list(recs) if args.ids == 'all' else args.ids.split(',')
    seqs = read_fasta(args.windows, set(ids))
    st = torch.load(args.model, map_location='cpu', weights_only=False)
    model = BK.new_head(st['config'])
    model.load_state_dict(st['model'])
    model = model.eval().requires_grad_(False).to('cuda')
    ctx = BK.load_for_inference(st)
    torch.cuda.reset_peak_memory_stats()
    pool = mp.get_context('spawn').Pool(args.decode_workers, initializer=_worker_init, initargs=(cpus,))
    began, jobs, enc = time.perf_counter(), [], []
    for wid in ids:
        rec = recs[wid]
        if all((out / 'chains' / f'{wid}_{c}.json').exists() for c in conds):
            continue
        sl = re.sub('[^ACGT]', 'N', seqs[wid])
        assert len(sl) == rec['we'] - rec['ws'], (wid, len(sl))
        while sum(not j.ready() for j in jobs) >= 2 * args.decode_workers + 2:       # 背压：势能文件不无限堆积
            time.sleep(0.5)
        t0 = time.perf_counter()
        pots, nwin = BK.region_potentials(model, ctx, sl, [rec['strand']])
        torch.cuda.synchronize()
        es = time.perf_counter() - t0
        enc.append(dict(id=wid, L=len(sl), encode_s=round(es, 3), windows=nwin))
        pp = out / 'pot' / f'{wid}.npy'
        np.save(str(pp) + '.tmp.npy', pots[rec['strand']].numpy())
        os.replace(str(pp) + '.tmp.npy', pp)
        jobs.append(pool.apply_async(_window_job, (rec, sl, str(pp), str(out), conds, args.keep_pot)))
        print(json.dumps(dict(event='encoded', id=wid, L=len(sl), encode_s=round(es, 2), t=round(time.perf_counter() - began, 1))), flush=True)
    dec = [j.get() for j in jobs]
    pool.close(); pool.join()
    wall = time.perf_counter() - began
    enc_s = sum(e['encode_s'] for e in enc)
    dec_s = {c: sum(d['decode_s'][c] for d in dec) for c in conds}
    kb = sum(e['L'] for e in enc) / 1000
    summary = dict(completed=True, model=args.model, step=st.get('step'), conds=conds, windows=len(ids), windows_run=len(enc), kb_single_strand=kb, wall_seconds=wall,
                   encode_seconds=enc_s, encode_kb_per_s=kb / max(enc_s, 1e-9), decode_seconds_by_cond=dec_s,
                   decode_kb_per_s_by_cond_per_worker={c: kb / max(v, 1e-9) for c, v in dec_s.items()}, decode_workers=args.decode_workers,
                   wall_kb_per_s=kb / wall, peak_gpu_alloc_GB=torch.cuda.max_memory_allocated() / 2**30, per_window_encode=enc, per_window_decode=dec)
    json.dump(summary, open(out / 'run_summary.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if not k.startswith('per_window')}), flush=True)


if __name__ == '__main__':
    main()
