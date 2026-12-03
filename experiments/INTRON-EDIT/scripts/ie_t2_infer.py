"""T2 on the edited windows: `m34_infer.py` (imported, not edited), M34 pc2 backend, argmax decoding, with the window records registered in the frozen M29 helpers
(main process and spawned decode workers; same pattern as m34_panel_infer.py).  env: IE_FASTA (upper-case records), IE_SPECIES; M34_BACKEND=pc2 (python of ~/envs/plantcad2).
usage: ie_t2_infer.py --model model_002304.pt --regions REC,REC,... --out DIR [--decode-workers 4] [--cpus ...]   (identical to m34_infer.py)"""
import os
import sys
from pathlib import Path

M34S = Path(__file__).resolve().parents[2] / 'M34-NTV2-SCALEUP' / 'scripts'      # = ~/coding-rna-reorg/experiments/... on ont
sys.path.insert(0, str(M34S))
os.environ.setdefault('M34_BACKEND', 'pc2')
import m34_train_common as T                                 # noqa: E402  (first: loads the backend adapter)

_SEQS = {}


def _load():
    if _SEQS:
        return
    name, buf = None, []
    with open(os.environ['IE_FASTA']) as f:
        for line in f:
            if line[0] == '>':
                if name:
                    _SEQS[name] = ''.join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        _SEQS[name] = ''.join(buf).upper()


def register_windows(MC):
    if getattr(MC, '_ie_done', False):
        return MC
    _load()
    sp = os.environ['IE_SPECIES']
    for n, s in _SEQS.items():
        MC.SEQ2SPECIES[n] = sp
        MC.LENGTH[n] = len(s)
    orig = MC.read_sequence
    MC.read_sequence = lambda seq: _SEQS[seq] if seq in _SEQS else orig(seq)
    MC._ie_done = True
    return MC


_register_m34 = T.register
T.register = lambda: register_windows(_register_m34())      # m34_infer calls T.register() at run time (main, _decode_init, _decode_job)
import m34_infer as X                                        # noqa: E402

if __name__ == '__main__':
    X.main()
