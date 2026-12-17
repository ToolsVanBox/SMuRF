#!/usr/bin/env python3
"""
Run an old (PyVCF-based) SMuRF.py on a current Python, to make the reference output for the equivalence test.

    PYTHONPATH=<dir from setup_legacy_pyvcf.py> python tests/run_legacy.py <legacy SMuRF.py> <SMuRF arguments...>

Shims, none of which changes SMuRF's filtering:
- `configparser.SafeConfigParser` = ConfigParser (removed in Python 3.12);
- multiprocessing start method `fork` (the Linux default SMuRF was written for; macOS uses `spawn`);
- np.roots in the VAF plot gets plain floats (NumPy 2 rejects the scalar/array mix NumPy 1.19 accepted);
- PyVCF's Writer passes csv quotechar '' (with QUOTE_NONE), which Python >= 3.13 rejects: None, same output;
- the one GNU `grep -P` call (select PASS lines) is done in Python with the same regex (macOS grep has no -P).
"""
import configparser
import multiprocessing
import os
import re
import runpy
import shlex
import sys

import numpy as np
import vcf

if vcf.VERSION != "0.6.8":
    sys.exit("Expected PyVCF 0.6.8 (see tests/setup_legacy_pyvcf.py), found " + vcf.VERSION)

configparser.SafeConfigParser = configparser.ConfigParser
multiprocessing.set_start_method("fork")

_roots = np.roots
np.roots = lambda p: _roots(np.array([float(np.ravel(x)[0]) for x in p]))

import csv

_csv_writer = csv.writer


def _csv_writer_shim(*args, **kwargs):
    if kwargs.get("quotechar") == "":       # PyVCF's Writer: quotechar='' with QUOTE_NONE, rejected by Python >= 3.13
        kwargs["quotechar"] = None
    return _csv_writer(*args, **kwargs)


csv.writer = _csv_writer_shim

_system = os.system


def _system_shim(cmd):
    if cmd.startswith("grep -P "):
        parts = shlex.split(cmd)               # grep -P <regex> <in> > <out>
        regex, src, dst = re.compile(parts[2]), parts[3], parts[5]
        with open(src) as fin, open(dst, "w") as fout:
            fout.writelines(line for line in fin if regex.search(line))
        return 0
    return _system(cmd)


os.system = _system_shim

script = sys.argv[1]
sys.argv = [script] + sys.argv[2:]
runpy.run_path(script, run_name="__main__")
