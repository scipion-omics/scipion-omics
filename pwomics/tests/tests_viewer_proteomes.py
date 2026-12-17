"""Tests for the data the set-of-proteomes viewer shows."""

import os
import tempfile
import unittest

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.viewers.viewer_proteomes import (PROTEOME_COLUMNS, SetOfProteomesViewer, fileLabel,
                                             humanSize, plotProteinCounts, proteomeRows)


class TestProteomeViewerData(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)

        self.proteinFile = os.path.join(self.directory.name, 'protein.faa')
        with open(self.proteinFile, 'w', encoding='utf-8') as handle:
            handle.write('>P1 a protein\nMKTA\n')

        self.proteome = Proteome()
        self.proteome.setScientificName('Escherichia coli')
        self.proteome.setAccession('GCF_000005845.2')
        self.proteome.setAssembly('ASM584v2')
        self.proteome.setSource('RefSeq')
        self.proteome.setProteinCount(4298)
        self.proteome.setProteinFile(self.proteinFile)

    def testRowHoldsEveryColumn(self):
        rows = proteomeRows([self.proteome])
        self.assertEqual(len(rows), 1)
        self.assertEqual(len(rows[0]), len(PROTEOME_COLUMNS))
        self.assertEqual(rows[0][:6], ('Escherichia coli', 'GCF_000005845.2', 'ASM584v2',
                                       'RefSeq', 4298, '-'))
        self.assertTrue(rows[0][6].startswith('protein.faa ('))
        # No annotation downloaded for this organism.
        self.assertEqual(rows[0][7], '-')

    def testFilteredProteomeShowsItsStep(self):
        self.proteome.setFilterStep('topology')
        self.assertEqual(proteomeRows([self.proteome])[0][5], 'topology')

    def testMissingAndAbsentFilesAreTold(self):
        self.assertEqual(fileLabel(None), '-')
        self.assertEqual(fileLabel('/nowhere/protein.faa'), 'protein.faa (missing)')
        self.assertEqual(fileLabel(self.proteinFile), 'protein.faa (19 B)')

    def testSizesAreReadable(self):
        self.assertEqual(humanSize(0), '0 B')
        self.assertEqual(humanSize(2048), '2.0 KB')
        self.assertEqual(humanSize(3 * 1024 ** 2), '3.0 MB')
        self.assertEqual(humanSize(5 * 1024 ** 3), '5.0 GB')

    def testPlotPutsTheLargestProteomeFirst(self):
        other = Proteome()
        other.setScientificName('Klebsiella pneumoniae')
        other.setProteinCount(5126)

        ax = plotProteinCounts(plt.subplots()[1], [self.proteome, other])
        self.addCleanup(plt.close, 'all')
        # Largest first, whatever the order of the set.
        self.assertEqual([label.get_text() for label in ax.get_yticklabels()],
                         ['Klebsiella pneumoniae', 'Escherichia coli'])

    def testViewerOpensSetsAndSingleProteomes(self):
        self.assertEqual([target.__name__ for target in SetOfProteomesViewer._targets],
                         ['SetOfProteomes', 'Proteome', 'ProtDownloadProteome', 'ProtDownloadDEG'])

        # Built without a project: the viewer only needs the object it opens on.
        viewer = SetOfProteomesViewer.__new__(SetOfProteomesViewer)
        viewer.protocol = self.proteome
        self.assertEqual(viewer._proteomes(), [self.proteome])

        proteomes = SetOfProteomes().create(outputPath=self.directory.name)
        self.addCleanup(proteomes.close)
        proteomes.append(self.proteome)
        viewer.protocol = proteomes
        self.assertEqual([proteome.getAccession() for proteome in viewer._proteomes()],
                         ['GCF_000005845.2'])

    def testViewerOpensTheOutputOfADownloadProtocol(self):
        proteomes = SetOfProteomes().create(outputPath=self.directory.name)
        self.addCleanup(proteomes.close)
        proteomes.append(self.proteome)

        class Download:
            outputProteomes = proteomes

        viewer = SetOfProteomesViewer.__new__(SetOfProteomesViewer)
        viewer.protocol = Download()
        self.assertEqual([proteome.getAccession() for proteome in viewer._proteomes()],
                         ['GCF_000005845.2'])

        # A download that has not produced its output yet.
        viewer.protocol = object()
        self.assertEqual(viewer._proteomes(), [])


if __name__ == '__main__':
    unittest.main()
