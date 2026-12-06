"""Run every symbolic derivation; each one asserts its own results.  pytest -q tests/"""
import os, subprocess, sys, glob
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = sorted(glob.glob(os.path.join(ROOT, 'derivations', 'd*.py')))


@pytest.mark.parametrize('script', SCRIPTS, ids=[os.path.basename(s) for s in SCRIPTS])
def test_derivation(script):
    out = subprocess.run([sys.executable, script], capture_output=True, text=True, timeout=900)
    assert out.returncode == 0, out.stderr
    assert 'OK' in out.stdout.splitlines()[-1]
