# ----------------------------------------------------------------------------
# Copyright (c) 2016-2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

# TEMPORARY: diagnostics for the osx-arm64 iqtree `-nt AUTO` failures
# (OMP Error #34 / System error #35). Never fails; the report is emitted as
# a warning so it shows up in pytest's warnings summary in the CI log.
# Remove before merging.

import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
import unittest
import warnings

import psutil
from qiime2.plugin.testing import TestPluginBase

SYSCTL_KEYS = ['hw.ncpu', 'hw.logicalcpu', 'hw.physicalcpu', 'hw.activecpu',
               'hw.perflevel0.logicalcpu', 'hw.perflevel1.logicalcpu',
               'kern.num_taskthreads', 'kern.num_threads', 'kern.maxproc',
               'kern.maxprocperuid', 'hw.memsize']

OMP_PROBE = '''
import ctypes, ctypes.util, os, sys
names = ['libomp.dylib', 'libomp.so', 'libgomp.so.1']
paths = [os.path.join(sys.prefix, 'lib', n) for n in names]
for p in paths:
    if os.path.exists(p):
        lib = ctypes.CDLL(p)
        print(p, 'omp_get_max_threads =', lib.omp_get_max_threads(),
              'omp_get_num_procs =', lib.omp_get_num_procs())
        break
else:
    print('no OpenMP runtime found in', os.path.join(sys.prefix, 'lib'))
'''

IQTREE_RUNS = [
    ['-nt', 'AUTO'],
    ['-nt', 'AUTO', '--threads-max', '2'],
    ['-nt', '3'],
    ['-nt', '2'],
]

# lines worth keeping from iqtree's output (OMP_DISPLAY_ENV is very verbose)
IQTREE_KEEP = ('OMP: ', "_OPENMP", 'OMP_NUM_THREADS', 'OMP_THREAD_LIMIT',
               'OMP_DYNAMIC', 'OMP_STACKSIZE', 'Kernel:', 'BEST NUMBER',
               'threads', 'ERROR', 'Error')


def _run(cmd, env=None, timeout=60):
    try:
        res = subprocess.run(cmd, capture_output=True, text=True,
                             env=env, timeout=timeout)
        return res.returncode, res.stdout + res.stderr
    except Exception as e:
        return None, '%s: %s' % (type(e).__name__, e)


class ThreadDiagnosticsTests(TestPluginBase):
    package = 'q2_phylogeny.tests'

    def test_thread_diagnostics(self):
        out = ['', '=' * 30 + ' THREAD DIAGNOSTICS ' + '=' * 30]

        out.append('platform: %s %s' % (platform.platform(),
                                        platform.machine()))
        out.append('python: %s' % sys.version.split()[0])
        out.append('os.cpu_count: %s' % os.cpu_count())
        out.append('psutil.cpu_count(logical=True): %s'
                   % psutil.cpu_count())
        out.append('psutil.cpu_count(logical=False): %s'
                   % psutil.cpu_count(logical=False))
        out.append('pytest process threads: %s'
                   % psutil.Process().num_threads())

        for key in SYSCTL_KEYS:
            rc, txt = _run(['sysctl', '-n', key])
            out.append('sysctl %s: %s' % (key, txt.strip()))

        for name in ['RLIMIT_NPROC', 'RLIMIT_STACK']:
            out.append('%s: %s' % (name, resource.getrlimit(
                getattr(resource, name))))

        rc, txt = _run(['ps', '-A', '-M'])
        out.append('system thread count (ps -A -M lines): %s'
                   % (len(txt.splitlines()) - 1 if rc == 0 else txt))

        for k, v in sorted(os.environ.items()):
            if k.startswith(('OMP_', 'KMP_', 'MKL_', 'OPENBLAS_',
                             'CONDA_SUBDIR')):
                out.append('env %s=%s' % (k, v))

        rc, txt = _run([sys.executable, '-c', OMP_PROBE])
        out.append('libomp probe (rc=%s): %s' % (rc, txt.strip()))

        rc, txt = _run(['iqtree', '--version'])
        out.append('iqtree --version: %s'
                   % (txt.strip().splitlines() or ['?'])[0])

        aln = self.get_data_path('aligned-dna-sequences-3.fasta')
        env = {**os.environ, 'OMP_DISPLAY_ENV': 'VERBOSE'}
        for args in IQTREE_RUNS:
            with tempfile.TemporaryDirectory() as tmp:
                cmd = ['iqtree', '-st', 'DNA', '-s', aln, '-m', 'MFP',
                       '-pre', os.path.join(tmp, 'diag'), '-seed', '1234'
                       ] + args
                start = time.time()
                rc, txt = _run(cmd, env=env, timeout=600)
                lines = txt.splitlines()
                interesting = [ln for ln in lines if any(
                    s in ln for s in IQTREE_KEEP)]
                out.append('-' * 80)
                out.append('iqtree %s -> rc=%s (%.1fs)'
                           % (' '.join(args), rc, time.time() - start))
                out.extend('    ' + ln for ln in interesting[:60])
                if rc != 0:
                    out.append('    --- last 25 lines ---')
                    out.extend('    ' + ln for ln in lines[-25:])

        out.append('=' * 80)
        warnings.warn('\n'.join(out))


if __name__ == '__main__':
    unittest.main()
