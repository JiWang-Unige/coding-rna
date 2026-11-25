"""协议 41 §4、§5：一个 GPU 作业里先 DEV 调权、再解面板。
编码沿用 M34 面板推理（m34_backend.region_potentials，pc2，T2，tau = 1；pc2 一次前向同时给两条链）；解码用关卡 A 的冻结解码器副本 gatea_decode.decode_masked（许可全真）。
唯一的改动：解码前 logits <- logits + w * H（gateb_hints.build_H；w = 0 时逐位不变）。
阶段：
  dev   DEV 切块（两条链），条件 w0 与网格 GRID；结束后按 §4 规则（gateb_score.choose_w）选 w*，写 OUT/wstar.json。
  test  面板随机块（两条链）+ 长基因窗口（参考链），条件 T2（w = 0）、H（w*）、S（打乱 hint，w*）。打乱偏移在主进程按清单顺序（块在前、长窗口在后；先 '+' 后 '-'）
        用 default_rng(0) 预先抽好（§3.5）。
用法： M34_BACKEND=pc2 gateb_infer.py --model M --data DIR --hints DIR --seqs DIR --out DIR --phase dev|test|both [--ids-dev ..] [--ids-test ..] [--decode-workers N] [--cpus ..]
输出： OUT/chains/<id>_<cond>.json（可断点续跑），OUT/run_summary_<phase>.json，OUT/wstar.json。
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
EXP = HERE.parent
sys.path.insert(0, str(EXP.parent / 'M34-NTV2-SCALEUP' / 'scripts'))
import numpy as np                                        # noqa: E402
import torch                                              # noqa: E402
import m34_train_common as T                              # noqa: E402  （第一个导入：定后端、设路径）
import m34_backend as BK                                  # noqa: E402
for p in (HERE, EXP.parent / 'GATEA-LONGGENE' / 'scripts'):
    if str(p) not in sys.path:
        sys.path.append(str(p))

M = T.M
GRID = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)


def wname(w):
    return f'w{w:g}'


def read_fasta(path, keep):
    out, cur, buf = {}, None, []
    for line in open(path):
        if line[0] == '>':
            if cur is not None and cur in keep:
                out[cur] = ''.join(buf)
            cur, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if cur is not None and cur in keep:
        out[cur] = ''.join(buf)
    return out


def _worker_init(cpus):
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(1)
    import a1_common
    a1_common.repoint()
    import gatea_decode as D
    t0 = time.perf_counter()
    seq = 'CC' + 'ATG' + 'GCT' * 4 + 'TAA' + 'CC'
    D.decode_masked(seq, torch.zeros((len(seq), 15)), None, 128)
    print(json.dumps(dict(event='worker_ready', pid=os.getpid(), jit_s=round(time.perf_counter() - t0, 1))), file=sys.stderr, flush=True)


def _window_job(rec, seq, pot_path, out_dir, conds, hints, shifts, keep_pot):
    """conds：[(名, w, 是否打乱)]；hints：{链: window_hints 输出}；shifts：{链: 偏移}。"""
    import gatea_decode as D
    import gateb_hints as GH
    import manifest as MF
    from src.m28.c0_decode import genomic_chain
    pots = np.load(pot_path)
    L = len(seq)
    ws, we = rec['ws'], rec['we']
    strands = list(hints)
    res = {}
    out = {c[0]: dict(id=rec['id'], cond=c[0], w=c[1], shuffled=c[2], start=ws, end=we, strands={}) for c in conds}
    for st in strands:
        lg0 = pots[st]
        assert lg0.shape == (L, 15) and lg0.dtype == np.float32
        oriented = seq if st == '+' else MF.rc(seq)
        H = GH.build_H(hints[st], ws, we, st)
        for name, w, shuf in conds:
            lg = GH.apply(lg0, H, w, shifts[st] if shuf else 0)
            t0 = time.perf_counter()
            r = D.decode_masked(oriented, torch.from_numpy(np.ascontiguousarray(lg)), None, 128)
            sec = time.perf_counter() - t0
            chains = []
            for chain, gain in zip(r['chains'], r['chain_gains']):
                g = genomic_chain(chain, 0, L, st)
                chains.append(dict(exons=[(int(x) + ws, int(y) + ws) for x, y in g], gain=float(gain)))
            out[name]['strands'][st] = dict(chains=chains, total_gain=r['gain'], decode_seconds=sec, hint_rows=int((H != 0).any(axis=1).sum()))
            res[f'{name}{st}'] = round(sec, 3)
    for name, d in out.items():
        p = Path(out_dir) / 'chains' / f"{rec['id']}_{name}.json"
        json.dump(d, open(str(p) + '.tmp', 'w'))
        os.replace(str(p) + '.tmp', p)
    if not keep_pot:
        os.remove(pot_path)
    return dict(id=rec['id'], L=L, decode_s=res)


def run_phase(tag, items, model, ctx, pool, args, out):
    """items：[(rec, 链列表, conds, hints, shifts)]。"""
    began, jobs, enc = time.perf_counter(), [], []
    seqs = {}
    for code in sorted({r['code'] for r, *_ in items}):
        ids = {r['id'] for r, *_ in items if r['code'] == code}
        seqs.update(read_fasta(Path(args.seqs) / f'{code}.fa', ids))
    for rec, strands, conds, hints, shifts in items:
        wid = rec['id']
        if all((out / 'chains' / f'{wid}_{c[0]}.json').exists() for c in conds):
            continue
        sl = re.sub('[^ACGT]', 'N', seqs[wid].upper())
        assert len(sl) == rec['we'] - rec['ws'], (wid, len(sl))
        while sum(not j.ready() for j in jobs) >= 2 * args.decode_workers + 2:
            time.sleep(0.5)
        t0 = time.perf_counter()
        pots, nwin = BK.region_potentials(model, ctx, sl, strands)
        torch.cuda.synchronize()
        es = time.perf_counter() - t0
        enc.append(dict(id=wid, L=len(sl), strands=len(strands), encode_s=round(es, 3), windows=nwin))
        pp = out / 'pot' / f'{wid}.npz'
        np.savez(str(pp) + '.tmp.npz', **{st: pots[st].numpy() for st in strands})
        os.replace(str(pp) + '.tmp.npz', pp)
        jobs.append(pool.apply_async(_window_job, (rec, sl, str(pp), str(out), conds, hints, shifts, args.keep_pot)))
        print(json.dumps(dict(event='encoded', phase=tag, id=wid, L=len(sl), encode_s=round(es, 2), t=round(time.perf_counter() - began, 1))), flush=True)
    dec = [j.get() for j in jobs]
    wall = time.perf_counter() - began
    kb = sum(e['L'] for e in enc) / 1000
    dsum = {}
    for d in dec:
        for k, v in d['decode_s'].items():
            dsum[k[:-1]] = dsum.get(k[:-1], 0) + v
    summ = dict(completed=True, phase=tag, windows=len(items), windows_run=len(enc), kb_region=kb, wall_seconds=wall,
                encode_seconds=sum(e['encode_s'] for e in enc), decode_seconds_by_cond=dsum, decode_workers=args.decode_workers,
                peak_gpu_alloc_GB=torch.cuda.max_memory_allocated() / 2**30, per_window_encode=enc, per_window_decode=dec)
    json.dump(summ, open(out / f'run_summary_{tag}.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in summ.items() if not k.startswith('per_window')}), flush=True)


def main():
    import gateb_hints as GH
    import gateb_score as SC
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', required=True)
    ap.add_argument('--data', required=True, help='含 blocks/long/dev 清单的目录')
    ap.add_argument('--hints', required=True, help='<code>.tsv.gz 的目录')
    ap.add_argument('--seqs', required=True, help='<code>.fa（窗口序列）的目录')
    ap.add_argument('--out', required=True)
    ap.add_argument('--phase', default='both')
    ap.add_argument('--ids-dev', default='all')
    ap.add_argument('--ids-test', default='all')
    ap.add_argument('--decode-workers', type=int, default=8)
    ap.add_argument('--cpus', default='')
    ap.add_argument('--keep-pot', action='store_true')
    args = ap.parse_args()
    out = Path(args.out)
    for sub in ('pot', 'chains'):
        (out / sub).mkdir(parents=True, exist_ok=True)
    cpus = M.parse_cpus(args.cpus)
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(2)
    data = Path(args.data)
    sel = lambda ws, ids: ws if ids == 'all' else [w for w in ws if w['id'] in set(ids.split(','))]       # noqa: E731
    dev = sel(json.load(open(data / 'dev_manifest.json'))['windows'], args.ids_dev)
    blocks = json.load(open(data / 'blocks_manifest.json'))['windows']
    longs = json.load(open(data / 'long_manifest.json'))['windows']
    tracks = {}

    def hints_for(rec, strands):
        if rec['code'] not in tracks:
            f = Path(args.hints) / f"{rec['code']}.tsv.gz"
            if not f.exists() and os.environ.get('GATEB_ALLOW_MISSING_HINTS') == '1':        # 仅冒烟：该基因组还没比对，用空 hint 走通代码路径
                print(json.dumps(dict(event='missing_hints_smoke', code=rec['code'])), flush=True)
                tracks[rec['code']] = {}
            else:
                tracks[rec['code']] = GH.read_tsv(f)
        return {st: GH.window_hints(tracks[rec['code']], rec['seqid'], rec['ws'], rec['we'], st) for st in strands}

    st = torch.load(args.model, map_location='cpu', weights_only=False)
    model = BK.new_head(st['config'])
    model.load_state_dict(st['model'])
    model = model.eval().requires_grad_(False).to('cuda')
    ctx = BK.load_for_inference(st)
    torch.cuda.reset_peak_memory_stats()
    pool = mp.get_context('spawn').Pool(args.decode_workers, initializer=_worker_init, initargs=(cpus,))
    if args.phase in ('dev', 'both'):
        conds = [('w0', 0.0, False)] + [(wname(w), w, False) for w in GRID]
        items = [(r, ['+', '-'], conds, hints_for(r, '+-'), {'+': 0, '-': 0}) for r in dev]
        run_phase('dev', items, model, ctx, pool, args, out)
        if args.ids_dev == 'all':
            ch = SC.choose_w(dev, out / 'chains', GRID)
            json.dump(ch, open(out / 'wstar.json', 'w'), indent=1)
            print(json.dumps(dict(event='wstar', **{k: v for k, v in ch.items() if k != 'per_species'})), flush=True)
    if args.phase in ('test', 'both'):
        wfile = out / 'wstar.json'
        wstar = json.load(open(wfile))['wstar'] if wfile.exists() else float(os.environ['GATEB_WSTAR_SMOKE'])     # 冒烟（DEV 不全）时由 cfg 给一个占位权重
        conds = [('T2', 0.0, False), ('H', wstar, False), ('S', wstar, True)]
        rng = np.random.default_rng(0)
        allw = [(r, ['+', '-']) for r in blocks] + [(r, [r['strand']]) for r in longs]
        shifts = {}
        for r, strands in allw:                           # 清单顺序、先 '+' 后 '-'，与是否只跑部分 id 无关
            shifts[r['id']] = {s: GH.shuffle_offset(rng, r['we'] - r['ws']) for s in strands}
        keep = None if args.ids_test == 'all' else set(args.ids_test.split(','))
        items = [(r, strands, conds, hints_for(r, strands), shifts[r['id']]) for r, strands in allw if keep is None or r['id'] in keep]
        run_phase('test', items, model, ctx, pool, args, out)
    pool.close()
    pool.join()


if __name__ == '__main__':
    main()
