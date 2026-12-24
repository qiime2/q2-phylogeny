# ----------------------------------------------------------------------------
# Copyright (c) 2016-2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import os
import platform
import tempfile
import subprocess

from random import randint

from q2_types.feature_data import AlignedDNAFASTAFormat
from q2_types.tree import NewickFormat
from qiime2.plugin import get_available_cores

# Multithreaded raxml (raxmlHPC-PTHREADS*) can produce incorrect trees on
# non-x86 (arm) machines. Its threads signal each other through shared flags
# without memory barriers, which works under x86's memory ordering but not
# under arm (so a thread can act on old/stale data).
# Until a patched raxml build is available, only single-threaded RAxML is
# supported on arm.
# TODO: remove flag when raxml/bioconda PRs are merged
# https://github.com/stamatak/standard-RAxML/pull/90
# https://github.com/bioconda/bioconda-recipes/pull/73882
_IS_ARM = platform.machine().lower() not in ('x86_64', 'amd64')

_RAXML_THREADS_NOTE = (
    'NOTE: On this platform (%s), multithreaded RAxML can produce incorrect '
    'trees, so only `n_threads=1` is supported. See: '
    'https://github.com/bioconda/bioconda-recipes/pull/73882'
    % platform.machine())

# AVX2 is an x86-only instruction set, so it will never be available on arm
# TODO: remove SSE3 when raxml/bioconda PRs are merged
_RAXML_UNAVAILABLE_VERSIONS = {
    'SSE3': ('The SSE3 version of RAxML is not yet available on this '
             'platform (%s). Please use raxml_version="Standard". See: '
             'https://github.com/bioconda/bioconda-recipes/pull/73882'),
    'AVX2': ('The AVX2 version of RAxML is only available on x86 '
             'processors, not on this platform (%s). Please use '
             'raxml_version="Standard".'),
} if _IS_ARM else {}

_raxml_versions = {
                   'Standard': '',
                   'SSE3': '-SSE3',
                   'AVX2': '-AVX2'
                   }


def run_command(cmd, verbose=True):
    if verbose:
        print("Running external command line application. This may print "
              "messages to stdout and/or stderr.")
        print("The command being run is below. This command cannot "
              "be manually re-run as it will depend on temporary files that "
              "no longer exist.")
        print("\nCommand:", end=' ')
        print(" ".join(cmd), end='\n\n')
    subprocess.run(cmd, check=True)


def _set_raxml_version(raxml_version='Standard', n_threads=1):
    if n_threads == 0:
        n_threads = get_available_cores()

    if raxml_version in _RAXML_UNAVAILABLE_VERSIONS:
        raise ValueError(_RAXML_UNAVAILABLE_VERSIONS[raxml_version]
                         % platform.machine())

    # TODO: remove when raxml/bioconda PRs (linked above) are merged
    if n_threads != 1 and _IS_ARM:
        raise ValueError(
            'Multithreaded RAxML was requested (n_threads=%i), but it can '
            'produce incorrect trees on this platform (%s). Please re-run '
            'with n_threads=1. See: '
            'https://github.com/bioconda/bioconda-recipes/pull/73882'
            % (n_threads, platform.machine()))

    if n_threads == 1:
        cmd = ['raxmlHPC' + _raxml_versions[raxml_version]]
        return cmd
    else:
        cmd = ['raxmlHPC-PTHREADS' + _raxml_versions[raxml_version],
               '-T %i' % n_threads]
        return cmd


def raxml(alignment: AlignedDNAFASTAFormat,
          seed: int = None,
          n_searches: int = 1,
          n_threads: int = 1,
          raxml_version: str = 'Standard',
          substitution_model: str = 'GTRGAMMA') -> NewickFormat:
    result = NewickFormat()

    cmd = _set_raxml_version(raxml_version=raxml_version, n_threads=n_threads)

    if seed is None:
        seed = randint(1000, 10000)

    runname = 'q2'
    with tempfile.TemporaryDirectory() as temp_dir:
        cmd += ['-m', str(substitution_model),
                '-p', str(seed),
                '-N', str(n_searches),
                '-s', str(alignment),
                '-w', temp_dir,
                '-n', runname]
        run_command(cmd)

        tree_tmp_fp = os.path.join(temp_dir, 'RAxML_bestTree.%s' % runname)
        os.rename(tree_tmp_fp, str(result))

    return result


def _build_rapid_bootstrap_command(alignment, seed, rapid_bootstrap_seed,
                                   bootstrap_replicates, substitution_model,
                                   temp_dir, runname):
    cmd = ['-f', 'a',  # always set, rapid bootstrapping
           '-m', str(substitution_model),
           '-p', str(seed),
           '-x', str(rapid_bootstrap_seed),
           '-N', str(bootstrap_replicates),
           '-s', str(alignment),
           '-w', temp_dir,
           '-n', runname]
    return cmd


def raxml_rapid_bootstrap(alignment: AlignedDNAFASTAFormat,
                          seed: int = None, rapid_bootstrap_seed: int = None,
                          bootstrap_replicates: int = 100, n_threads: int = 1,
                          raxml_version: str = 'Standard',
                          substitution_model: str = 'GTRGAMMA'
                          ) -> NewickFormat:
    result = NewickFormat()
    cmd = _set_raxml_version(raxml_version=raxml_version, n_threads=n_threads)

    if seed is None:
        seed = randint(1000, 10000)

    if rapid_bootstrap_seed is None:
        rapid_bootstrap_seed = randint(1000, 10000)

    runname = 'q2bootstrap'
    with tempfile.TemporaryDirectory() as temp_dir:
        cmd += _build_rapid_bootstrap_command(alignment, seed,
                                              rapid_bootstrap_seed,
                                              bootstrap_replicates,
                                              substitution_model, temp_dir,
                                              runname)
        run_command(cmd)

        tree_tmp_fp = os.path.join(temp_dir, 'RAxML_bipartitions.%s' % runname)
        os.rename(tree_tmp_fp, str(result))

    return result
