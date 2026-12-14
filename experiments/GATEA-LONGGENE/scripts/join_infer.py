"""Protocol 47 §3.3-3.4: encode each candidate region once (candidate strand) and decode every segmentation of its run.
Encoding = M34 `m34_backend.region_potentials` (pc2, T2, the GATEA-A code path); decoding = `gatea_decode.decode_masked` (frozen skyline decoder with an
allow mask; unmasked = frozen decoder bit-for-bit, tested).  Sequences are read through the M34 panel registration (panel contigs) on top of the M34 / M30
registration (DEV contigs), exactly as m34_panel_infer.py does.
Segmentation = bitmask over the k-1 seams (1 = join).  For each joined block [gene i .. gene j] the background role is forbidden on
[gene_i.lo, gene_j.hi) (same as the GATEA A1 mask); bitmask 0 = no mask.  Path score S = decoder total gain.
usage: M34_BACKEND=pc2 join_infer.py --model model_002304.pt --runs runs.jsonl --out DIR [--decode-workers 6] [--cpus ...] [--max-runs N]
output: DIR/res/<id>.json {id, segs:[{mask, joins, S, infeasible, chains:[{exons,gain}]}], L, encode_s}   (resumable), DIR/run_summary.json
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
import m34_train_common as T                              # noqa: E402  (first import: backend, paths)
import m34_backend as BK                                  # noqa: E402
import m34_panel_common as PC                             # noqa: E402
if str(HERE) not in sys.path:
    sys.path.append(str(HERE))

M = T.M
from join_prep import seg_intervals             # noqa: E402


def allow_for(intervals, ws, L, strand):
    import gatea_masks as K
    if not intervals:
        return None
    allow = np.ones((L, 15), dtype=np.bool_)
    for g0, g1 in intervals:
        a, b = K.to_oriented(g0, g1, ws, L, strand)
        allow[a:b, K.BACKGROUND_ROLE] = False
    return allow


def _worker_init(cpus):
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(1)
    import a1_common
    a1_common.repoint()
    import gatea_decode as D
    seq = 'CC' + 'ATG' + 'GCT' * 4 + 'TAA' + 'CC'
    D.decode_masked(seq, torch.zeros((len(seq), 15)), None, 128)


def _run_job(rec, seq, pot_path, out_dir, encode_s):
    import gatea_decode as D
    import manifest as MF
    from src.m28.c0_decode import genomic_chain
    lg = torch.from_numpy(np.load(pot_path))
    L = len(seq)
    assert lg.shape == (L, 15) and lg.dtype == torch.float32
    strand, ws = rec['strand'], rec['ws']
    oriented = seq if strand == '+' else MF.rc(seq)
    genes = [[tuple(e) for e in g] for g in rec['genes']]
    segs, t0 = [], time.perf_counter()
    for mask in range(2 ** (rec['k'] - 1)):
        allow = allow_for(seg_intervals(genes, mask), ws, L, strand)
        try:
            r = D.decode_masked(oriented, lg, allow, 128)
            inf = False
        except D.Infeasible:
            r, inf = dict(chains=(), gain=float('nan'), chain_gains=()), True
        chains = [dict(exons=[(int(x) + ws, int(y) + ws) for x, y in genomic_chain(c, 0, L, strand)], gain=float(g)) for c, g in zip(r['chains'], r['chain_gains'])]
        segs.append(dict(mask=mask, joins=bin(mask).count('1'), S=float(r['gain']), infeasible=inf, chains=chains))
    outj = Path(out_dir) / 'res' / f"{rec['id']}.json"
    json.dump(dict(id=rec['id'], L=L, encode_s=encode_s, decode_s=time.perf_counter() - t0, segs=segs), open(str(outj) + '.tmp', 'w'))
    os.replace(str(outj) + '.tmp', outj)
    os.remove(pot_path)
    return dict(id=rec['id'], L=L, nseg=len(segs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', required=True)
    ap.add_argument('--runs', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--decode-workers', type=int, default=6)
    ap.add_argument('--cpus', default='')
    ap.add_argument('--max-runs', type=int, default=0)
    a = ap.parse_args()
    out = Path(a.out)
    for sub in ('pot', 'res'):
        (out / sub).mkdir(parents=True, exist_ok=True)
    cpus = M.parse_cpus(a.cpus)
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    torch.set_num_threads(2)
    MC = PC.register(T.register())
    recs = [json.loads(l) for l in open(a.runs)]
    recs = [r for r in recs if not r['skip']]
    if a.max_runs:
        recs = recs[:a.max_runs]
    todo = [r for r in recs if not (out / 'res' / f"{r['id']}.json").exists()]
    todo.sort(key=lambda r: (r['seq'], r['ws']))
    st = torch.load(a.model, map_location='cpu', weights_only=False)
    model = BK.new_head(st['config'])
    model.load_state_dict(st['model'])
    model = model.eval().requires_grad_(False).to('cuda')
    ctx = BK.load_for_inference(st)
    torch.cuda.reset_peak_memory_stats()
    pool = mp.get_context('spawn').Pool(a.decode_workers, initializer=_worker_init, initargs=(cpus,))
    began, jobs, enc_s, kb, cur_seq, full = time.perf_counter(), [], 0.0, 0.0, None, None
    for rec in todo:
        if rec['seq'] != cur_seq:
            full, cur_seq = re.sub('[^ACGT]', 'N', MC.read_sequence(rec['seq'])), rec['seq']
        sl = full[rec['ws']:rec['we']]
        assert len(sl) == rec['we'] - rec['ws']
        while sum(not j.ready() for j in jobs) >= 2 * a.decode_workers + 2:
            time.sleep(0.2)
        t0 = time.perf_counter()
        pots, _ = BK.region_potentials(model, ctx, sl, [rec['strand']])
        torch.cuda.synchronize()
        es = time.perf_counter() - t0
        enc_s += es
        kb += len(sl) / 1000
        pp = out / 'pot' / f"{rec['id']}.npy"
        np.save(str(pp) + '.tmp.npy', pots[rec['strand']].numpy())
        os.replace(str(pp) + '.tmp.npy', pp)
        jobs.append(pool.apply_async(_run_job, (rec, sl, str(pp), str(out), round(es, 3))))
        jobs = [j for j in jobs if not j.ready() or j.get() is None]
        if len(todo) < 50 or int(kb) % 1000 < len(sl) / 1000:
            print(json.dumps(dict(event='progress', id=rec['id'], kb=round(kb), enc_kb_s=round(kb / max(enc_s, 1e-9), 1), t=round(time.perf_counter() - began))), flush=True)
    for j in jobs:
        j.get()
    pool.close(); pool.join()
    wall = time.perf_counter() - began
    json.dump(dict(completed=True, model=a.model, step=st.get('step'), runs=len(recs), runs_done_now=len(todo), kb=kb, encode_seconds=enc_s,
                   encode_kb_per_s=kb / max(enc_s, 1e-9), wall_seconds=wall, peak_gpu_alloc_GB=torch.cuda.max_memory_allocated() / 2**30),
              open(out / 'run_summary.json', 'w'), indent=1)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
