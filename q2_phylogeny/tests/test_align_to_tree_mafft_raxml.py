# ----------------------------------------------------------------------------
# Copyright (c) 2016-2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import unittest
from unittest import mock

from qiime2.plugin.testing import TestPluginBase
from qiime2 import Artifact

from q2_phylogeny._raxml import _set_raxml_version


class AlignToTreeMafftRaxmlPipelineTest(TestPluginBase):
    package = 'q2_phylogeny.tests'

    def setUp(self):
        super().setUp()
        self.align_to_tree_mafft_raxml = self.plugin.pipelines[
                                    'align_to_tree_mafft_raxml']

        input_sequences_fp = self.get_data_path('dna-sequences-1.fasta')
        self.input_sequences = Artifact.import_data('FeatureData[Sequence]',
                                                    input_sequences_fp)

    def test_outputs(self):
        result = self.align_to_tree_mafft_raxml(self.input_sequences)
        self.assertEqual(4, len(result))
        aligned_seq, masked_seq, unrooted_tree, rooted_tree = result
        self.assertEqual('FeatureData[AlignedSequence]', str(aligned_seq.type))
        self.assertEqual('FeatureData[AlignedSequence]', str(masked_seq.type)),
        self.assertEqual('Phylogeny[Unrooted]', str(unrooted_tree.type)),
        self.assertEqual('Phylogeny[Rooted]', str(rooted_tree.type))

    # just testing that multiple threads set in the pipeline are converted
    # to a single thread when raxml is called
    # TODO: remove flag when raxml/bioconda PRs are merged
    # https://github.com/stamatak/standard-RAxML/pull/90
    # https://github.com/bioconda/bioconda-recipes/pull/73882
    @mock.patch('q2_phylogeny._align_to_tree_mafft_raxml.'
                '_IS_ARM', True)
    def test_raxml_single_threaded_when_unsafe(self):
        with mock.patch('q2_phylogeny._raxml._set_raxml_version',
                        wraps=_set_raxml_version) as set_version:
            self.align_to_tree_mafft_raxml(self.input_sequences, n_threads=2)
        set_version.assert_called_once_with(raxml_version='Standard',
                                            n_threads=1)


if __name__ == '__main__':
    unittest.main()
