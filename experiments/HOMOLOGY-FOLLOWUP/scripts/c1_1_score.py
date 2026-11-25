"""协议 42 C1-1：蛋白语言模型打分（CAU 4090；参数全部来自环境变量，由 run.sh 从 cfg 读入）。
MODES（逗号分隔）：
  reel    ReelProtein（GeneCAD src/reelprotein.py 的 generate_embeddings + score_proteins；ProtT5-XL 均值嵌入，LOCO XGBoost 三个模型，取连续分数 Mean_Score）
  esm     ESM-2 650M 纯蛋白分数：esm_wt（一次不加掩码的前向，平均 log p(真实氨基酸)）与 esm_m5（5 遍，第 r 遍掩码 位置 % 5 == r 的残基，平均 log p）
  esmx    ESM-2 精确伪对数似然（每个残基单独掩码一遍；只在冒烟用于校准近似）
  local:S 局部窗口 PLL（DNA–蛋白联合特征，单独保存为 local_sS.tsv）：中心 ±25 aa 的窗口，上下文裁成中心 ±LOCAL_CTX aa，窗口（51 个位置）共 S 遍，第 r 遍掩码窗口内 (位置-窗口起点) % S == r 的位置；S=51 即每个位置单独掩码（精确），S=1 即一遍掩码整个窗口（不可取）
长于 1022 aa 的蛋白：esm 系列按 1022 aa、步长 511 的重叠窗口分块，每个残基取它离窗口边缘最远的窗口里的分数（并列取靠前的窗口）。
输出 OUT/<name>.tsv（protein_id 与分数列）和 OUT/<name>.meta.json（耗时、显存峰值、条数）。可续跑：已有 TSV 里的蛋白跳过。
必需环境变量：IN_FA（gz 或普通 fasta）  OUT  MODES  G11（GeneCAD 环境目录，只读）  ESM_DIR
可选：SAMPLE_N（随机抽样条数，种子 SEED）  SAMPLE_LONG（额外强制含的 >1022 aa 条数）  EXACT_N  LOCAL_TASKS  LOCAL_N  LOCAL_CTX  LOCAL_STRIDE  TOK_BUDGET  CHUNK
"""
import gzip, json, os, random, sys, time
from pathlib import Path
import numpy as np

E = os.environ
OUT = Path(E['OUT']); OUT.mkdir(parents=True, exist_ok=True)
MODES = E['MODES'].split(',')
SEED = int(E.get('SEED', 0))
WIN, STRIDE_W, M = 1022, 511, 5
TOK_BUDGET = int(E.get('TOK_BUDGET', 24000))
CHUNK = int(E.get('CHUNK', 20000))


def read_fa(p):
    op = gzip.open if str(p).endswith('.gz') else open
    out, cur = {}, None
    with op(p, 'rt') as f:
        for l in f:
            l = l.rstrip('\n')
            if l.startswith('>'):
                cur = l[1:].split()[0]; out[cur] = []
            else:
                out[cur].append(l)
    return {k: ''.join(v) for k, v in out.items()}


def done_ids(p):
    return {l.split('\t')[0] for l in open(p)} if Path(p).exists() else set()


def meta(name, **kw):
    json.dump(kw, open(OUT / f'{name}.meta.json', 'w'), indent=1)


def peak_gb():
    import torch
    return torch.cuda.max_memory_allocated() / 2**30


prots = read_fa(E['IN_FA'])
ids = sorted(prots)
if E.get('SAMPLE_N'):
    rng = random.Random(SEED)
    longs = [k for k in ids if len(prots[k]) > WIN]
    pick = set(rng.sample(longs, int(E.get('SAMPLE_LONG', 0))))
    rest = [k for k in ids if k not in pick]
    pick |= set(rng.sample(rest, int(E['SAMPLE_N']) - len(pick)))
    ids = sorted(pick)
print('proteins', len(ids), 'residues', sum(len(prots[k]) for k in ids), flush=True)


# ------------------------------------------------------------------ ReelProtein
def run_reel():
    sys.path.insert(0, E['G11'] + '/repo')
    import torch, pandas as pd
    from src import reelprotein as R
    fp = OUT / 'reel.tsv'
    todo = [k for k in ids if k not in done_ids(fp)]
    seqs = {k: prots[k].replace('U', 'X').replace('Z', 'X').replace('O', 'X') for k in todo}   # 与 GeneCAD 的 prot_clean 相同的清洗；不带终止符
    t0 = time.time(); torch.cuda.reset_peak_memory_stats()
    n_done = 0
    for i in range(0, len(todo), CHUNK):
        ch = {k: seqs[k] for k in todo[i:i + CHUNK]}
        t1 = time.time()
        emb = R.generate_embeddings(ch, gpus=[0])
        t2 = time.time()
        sc = R.score_proteins(emb, 'plantcad/reelprotein')
        t3 = time.time()
        new = not fp.exists()
        with open(fp, 'a') as f:
            if new:
                f.write('\t'.join(['protein_id'] + [c for c in sc.columns if c not in ('ProteinID', 'Predicted_Label')]) + '\n')
            cols = [c for c in sc.columns if c not in ('ProteinID', 'Predicted_Label')]
            for _, r in sc.iterrows():
                f.write('\t'.join([r['ProteinID']] + [f'{r[c]:.6g}' for c in cols]) + '\n')
        n_done += len(ch)
        print(f'reel chunk {i} n={len(ch)} embed {t2 - t1:.0f}s xgb {t3 - t2:.0f}s', flush=True)
    meta('reel', n=n_done, residues=sum(len(v) for v in seqs.values()), seconds=time.time() - t0, peak_gb=peak_gb(),
         embed_note='ProtT5 加载时间含在每个 chunk 内；见日志')


# ------------------------------------------------------------------ ESM
def load_esm():
    import torch
    from transformers import AutoTokenizer, EsmForMaskedLM
    tok = AutoTokenizer.from_pretrained(E['ESM_DIR'])
    model = EsmForMaskedLM.from_pretrained(E['ESM_DIR'], torch_dtype=torch.float16).cuda().eval()
    return tok, model


def segments(L):
    if L <= WIN:
        return [(0, L)]
    st = list(range(0, L - WIN + 1, STRIDE_W))
    if st[-1] != L - WIN:
        st.append(L - WIN)
    return [(a, a + WIN) for a in st]


def owners(L, segs):
    best = np.full(L, -1.0); own = np.zeros(L, int)
    for i, (a, b) in enumerate(segs):
        pos = np.arange(a, b)
        d = np.minimum(pos - a, b - 1 - pos).astype(float)
        upd = d > best[a:b]
        best[a:b][upd] = d[upd]; own[a:b][upd] = i
    return own


def batched_logp(tok, model, units, name):
    """units：列表 (key, token_ids 列表(含 cls/eos), mask_positions 列表(在 token_ids 里的下标), record_positions 列表)；
    返回 {key: {token下标: logp}}。按长度排序，按 token 预算分批。"""
    import torch
    mask_id, pad_id = tok.mask_token_id, tok.pad_token_id
    order = sorted(range(len(units)), key=lambda i: len(units[i][1]))
    res = {}
    i = 0
    while i < len(order):
        j = i; mx = 0
        while j < len(order) and max(mx, len(units[order[j]][1])) * (j - i + 1) <= TOK_BUDGET:
            mx = max(mx, len(units[order[j]][1])); j += 1
        j = max(j, i + 1)
        b = [units[k] for k in order[i:j]]
        L = max(len(u[1]) for u in b)
        x = torch.full((len(b), L), pad_id, dtype=torch.long); att = torch.zeros((len(b), L), dtype=torch.long)
        for r, u in enumerate(b):
            ids_ = torch.tensor(u[1])
            if u[2]:
                ids_[u[2]] = mask_id
            x[r, :len(ids_)] = ids_; att[r, :len(ids_)] = 1
        with torch.no_grad():
            lg = model(input_ids=x.cuda(), attention_mask=att.cuda()).logits
        for r, u in enumerate(b):
            pos = torch.tensor(u[3]).cuda()
            lp = torch.log_softmax(lg[r, pos].float(), -1)
            tgt = torch.tensor(u[1]).cuda()[pos]
            v = lp.gather(1, tgt[:, None])[:, 0].cpu().numpy()
            res[u[0]] = dict(zip(u[3], v.tolist()))
        i = j
    return res


def enc(tok, s):
    return tok(s, add_special_tokens=True)['input_ids']          # <cls> s <eos>


def run_esm(exact=False):
    import torch
    tok, model = load_esm()
    name = 'esmx' if exact else 'esm'
    fp = OUT / f'{name}.tsv'
    todo = [k for k in ids if k not in done_ids(fp)]
    if exact:
        todo = [k for k in todo if len(prots[k]) <= 400][:int(E['EXACT_N'])]
    torch.cuda.reset_peak_memory_stats(); t0 = time.time(); ntok = 0
    for c in range(0, len(todo), CHUNK):
        chunk = todo[c:c + CHUNK]
        units, info = [], {}
        for k in chunk:
            s = prots[k]; L = len(s); segs = segments(L); own = owners(L, segs); info[k] = (L, segs, own)
            for si, (a, b) in enumerate(segs):
                t = enc(tok, s[a:b]); ntok += len(t)
                rec_all = [p - a + 1 for p in range(a, b) if own[p] == si]            # token 下标 = 残基号 - a + 1
                if exact:
                    for p in rec_all:
                        units.append(((k, si, p), t, [p], [p]))
                else:
                    units.append(((k, si, 'wt'), t, [], rec_all))
                    for r in range(M):
                        mk = [p - a + 1 for p in range(a, b) if p % M == r]
                        rec = [p for p in mk if own[p - 1 + a] == si]
                        units.append(((k, si, r), t, mk, rec))
        res = batched_logp(tok, model, units, name)
        with open(fp, 'a') as f:
            if not fp.exists() or fp.stat().st_size == 0:
                f.write('protein_id\t' + ('esmx_pll\tlen\n' if exact else 'esm_wt\tesm_m5\tlen\n'))
            for k in chunk:
                L, segs, own = info[k]
                if exact:
                    tot = sum(v for (kk, si, p), d in res.items() if kk == k for v in d.values())
                    f.write(f'{k}\t{tot / L:.6g}\t{L}\n')
                else:
                    wt = m5 = 0.0
                    for si, (a, b) in enumerate(segs):
                        wt += sum(res[(k, si, 'wt')].values())
                        for r in range(M):
                            m5 += sum(res[(k, si, r)].values())
                    f.write(f'{k}\t{wt / L:.6g}\t{m5 / L:.6g}\t{L}\n')
        print(f'{name} {c + len(chunk)}/{len(todo)} {time.time() - t0:.0f}s', flush=True)
    meta(name, n=len(todo), residues=sum(len(prots[k]) for k in todo), tokens_fwd=ntok, seconds=time.time() - t0, peak_gb=peak_gb())


def run_local(stride):
    import torch
    tok, model = load_esm()
    ctx, half = int(E.get('LOCAL_CTX', 128)), 25
    tasks = [l.split() for l in open(E['LOCAL_TASKS'])]
    rng = random.Random(SEED)
    if E.get('LOCAL_N'):
        tasks = rng.sample(tasks, int(E['LOCAL_N']))
    fp = OUT / f'local_s{stride}.tsv'
    dn = done_ids(fp)
    tasks = [(k, int(m)) for k, m in tasks if f'{k}:{m}' not in dn and k in prots]
    torch.cuda.reset_peak_memory_stats(); t0 = time.time(); ntok = 0
    for c in range(0, len(tasks), CHUNK):
        chunk = tasks[c:c + CHUNK]; units = []
        for k, m in chunk:
            s = prots[k]; L = len(s)
            w0, w1 = max(0, m - half), min(L, m + half + 1)                  # 窗口 [w0, w1)
            a, b = max(0, m - ctx), min(L, m + ctx + 1)                      # 上下文 [a, b)
            t = enc(tok, s[a:b]); ntok += len(t)
            for r in range(stride):
                mk = [p - a + 1 for p in range(w0, w1) if (p - w0) % stride == r]
                if mk:
                    units.append(((k, m, r), t, mk, mk))
        res = batched_logp(tok, model, units, 'local')
        with open(fp, 'a') as f:
            if fp.stat().st_size == 0 if fp.exists() else True:
                f.write('task\tlocal_pll\tn_pos\n')
            for k, m in chunk:
                vals = [v for r in range(stride) for v in res.get((k, m, r), {}).values()]
                f.write(f'{k}:{m}\t{np.mean(vals):.6g}\t{len(vals)}\n')
        print(f'local s{stride} {c + len(chunk)}/{len(tasks)} {time.time() - t0:.0f}s', flush=True)
    meta(f'local_s{stride}', n=len(tasks), tokens_fwd=ntok, seconds=time.time() - t0, peak_gb=peak_gb(), ctx=ctx, stride=stride)


for m in MODES:
    t = time.time()
    if m.startswith('local:'):
        run_local(int(m.split(':')[1]))
    else:
        {'reel': run_reel, 'esm': run_esm, 'esmx': lambda: run_esm(True)}[m]()
    print('MODE', m, 'done', f'{time.time() - t:.0f}s', flush=True)
