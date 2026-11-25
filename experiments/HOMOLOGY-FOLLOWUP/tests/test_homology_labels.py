import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import homology_03_labels as L


def test_classify():
    assert L.classify([('a', 75, .9, .85, 1e-30, 200)])[0] == 'high'
    assert L.classify([('a', 75, .9, .79, 1e-30, 200)])[0] == 'mid'      # 一侧覆盖 < 80%
    assert L.classify([('a', 69.9, .9, .9, 1e-30, 200)])[0] == 'mid'     # 一致度 < 70%
    assert L.classify([('a', 30, .4, .4, 1e-6, 50)])[0] == 'none'        # 覆盖 < 50%
    assert L.classify([('a', 80, .9, .9, 1e-3, 50)])[0] == 'none'        # E > 1e-5
    assert L.classify([])[0] == 'none'
