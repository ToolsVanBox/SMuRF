#!/usr/bin/env python3
"""
Make PyVCF 0.6.8 (the VCF library of SMuRF <= v3.0.3) importable on a current Python, for tests/run_legacy.py.

    python tests/setup_legacy_pyvcf.py <dir>        # then: PYTHONPATH=<dir> python tests/run_legacy.py ...

PyVCF 0.6.8 does not install on Python >= 3.12 (its setup.py needs `use_2to3`). This script downloads the
original source from PyPI (sha256 checked), converts it with fissix (= lib2to3, what `use_2to3` ran at install
time) and leaves out the optional Cython module (PyVCF then uses its pure-Python parser, as without Cython).
Needs: pip install fissix
"""
import hashlib
import io
import os
import shutil
import ssl
import sys
import tarfile
import time
import urllib.request

SDIST = "https://files.pythonhosted.org/packages/source/P/PyVCF/PyVCF-0.6.8.tar.gz"
SHA256 = "e9d872513d179d229ab61da47a33f42726e9613784d1cb2bac3f8e2642f6f9d9"


def download():
    try:
        from pip._vendor import certifi
        ctx = ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        ctx = ssl.create_default_context()
    for _ in range(15):
        try:
            data = urllib.request.urlopen(SDIST, context=ctx, timeout=30).read()
            if hashlib.sha256(data).hexdigest() == SHA256:
                return data
        except Exception:
            pass
        time.sleep(1)
    sys.exit("Could not download " + SDIST)


def main(out_dir):
    from fissix.main import main as fissix_main
    target = os.path.join(out_dir, "vcf")
    shutil.rmtree(target, ignore_errors=True)
    os.makedirs(out_dir, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(download()), mode="r:gz") as tar:
        members = [m for m in tar.getmembers() if m.name.startswith("PyVCF-0.6.8/vcf/")]
        for m in members:
            m.name = m.name[len("PyVCF-0.6.8/"):]
        tar.extractall(out_dir, members=members, filter="data")
    os.remove(os.path.join(target, "cparse.pyx"))
    rc = fissix_main("fissix.fixes", ["-w", "-n", "--no-diffs", target])
    if rc:
        sys.exit("fissix failed")
    print("PyVCF 0.6.8 ready: PYTHONPATH=" + os.path.abspath(out_dir))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
