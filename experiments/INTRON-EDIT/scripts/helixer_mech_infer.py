"""INTRON-EDIT helixer_mech (protocol 46 section 7): run Helixer.py main() unchanged (same arguments as ie_run.sh) but keep the temporary directory (genome h5 + predictions h5).
Runs INSIDE the Helixer-0.3.7 SIF:   python3 helixer_mech_infer.py <helixer args ...>     (cwd /home/helixer_user/Helixer)
The default HelixerPost call inside main() still runs (edge 0.1) and writes --gff-output-path."""
import os
import sys
import tempfile
import types

sys.path.insert(0, '/home/helixer_user/Helixer')
import Helixer                                                # noqa: E402


class Keep:
    def __init__(self, dir=None, **kw):
        self.d = tempfile.mkdtemp(dir=dir)

    def __enter__(self):
        return self.d

    def __exit__(self, *a):
        return False


Helixer.tempfile = types.SimpleNamespace(TemporaryDirectory=Keep, mkdtemp=tempfile.mkdtemp)
Helixer.main()
