"""Tests for the antimicrobial target prioritisation protocol, its scoring and its viewer data."""

import copy
import json
import os
import tempfile
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from pwem.objects import Sequence, SetOfSequences
from pyworkflow.object import Integer, String

from pwomics.protocols.proteomics.protocol_prioritize_targets import ProtPrioritizeTargets
from pwomics.utils.utilsProteome import (DEFAULT_SCORING, assignPriorities, parseScoringTables,
                                        readStats, scoreCandidate)
from pwomics.viewers.viewer_targets import (candidateTableRows, plotPriorityCounts,
                                           plotScoreComposition, readCandidates)

# (id, name, GOs, KEGG_Pathway) as eggNOG-mapper annotates them; scores worked out by hand.
PROTEINS = [
    ('ORG|ABC', 'malK', 'GO:0055085,GO:0016020,GO:0005524', 'ko02010,map02010'),  # 5 + 0 + 3 = 8
    ('ORG|SENSOR', 'cpxA', 'GO:0055085,GO:0015075,GO:0005886',
     'ko02020,map02020,map00190'),                                                # 8 + 3 + 4 = 15
    ('ORG|ION', 'kdpA', 'GO:0015075,GO:0071944', ''),                             # 5
    ('ORG|MEMBRANE', 'yfiB', 'GO:0016020', 'map02010'),                           # GO 2: left out
    ('ORG|UNKNOWN', '', '', ''),                                                  # GO 0: left out
    ('ORG|WALL', 'murJ', 'GO:0005215,GO:0016020', 'map00550'),                    # 5 + 0 + 2 = 7
    ('ORG|WALL2', 'mrdA', 'GO:0005215,GO:0005886', 'map00550'),                   # 7, after WALL
]


class TestScoring(unittest.TestCase):
    def testOriginalScoringTables(self):
        scores, matched = scoreCandidate('GO:0055085,GO:0015075,GO:0005886',
                                         'ko02020,map02020,map00190', DEFAULT_SCORING)
        self.assertEqual(scores, {'GO': 8, 'ko': 3, 'map': 4, 'total': 15})
        self.assertEqual(matched, ['GO:transport', 'GO:ion_transport', 'GO:membrane_localization',
                                   'ko:adaptation', 'map:adaptation', 'map:energy'])
        # A category scores once, however many of its terms are present.
        self.assertEqual(scoreCandidate('GO:0055085,GO:0005215', '', DEFAULT_SCORING)[0]['GO'], 3)
        # ko02010 has no ko category in the original tables, only map02010 scores.
        self.assertEqual(scoreCandidate('', 'ko02010,map02010', DEFAULT_SCORING)[0],
                         {'GO': 0, 'ko': 0, 'map': 3, 'total': 3})
        self.assertEqual(scoreCandidate('-', '-', DEFAULT_SCORING)[0]['total'], 0)

    def testPrioritiesAreRelativeToTheBestScore(self):
        self.assertEqual(assignPriorities([15, 10.5, 10, 6, 5.9]),
                         ['HIGH', 'HIGH', 'MEDIUM', 'MEDIUM', 'LOW'])
        self.assertEqual(assignPriorities([4, 2], 0.5, 0.25), ['HIGH', 'HIGH'])
        self.assertEqual(assignPriorities([]), [])

    def testScoringTablesAreChecked(self):
        self.assertEqual(parseScoringTables(json.dumps(DEFAULT_SCORING)), DEFAULT_SCORING)
        for text, message in (('{', 'not valid JSON'),
                              ('{"GO": {}}', 'exactly the keys'),
                              ('{"GO": {"x": {"terms": [], "score": 1}}, "ko": {}, "map": {}}',
                               'non-empty "terms"'),
                              ('{"GO": {"x": {"terms": ["GO:1"], "score": "3"}}, "ko": {}, "map": {}}',
                               'numeric "score"'),
                              ('{"GO": {}, "ko": {"x": {"terms": ["map1"], "score": 1}}, "map": {}}',
                               'must start with ko')):
            with self.assertRaisesRegex(ValueError, message):
                parseScoringTables(text)


class TestPrioritizeTargets(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtPrioritizeTargets()
        self.protocol.setWorkingDir(os.path.join(self.directory.name, 'run'))
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.sequences = self._buildSet(PROTEINS)
        self.protocol.inputSequences.set(self.sequences)

    def _buildSet(self, proteins, annotated=True, suffix='input'):
        sequences = SetOfSequences.create(self.directory.name, suffix=suffix)
        self.addCleanup(sequences.close)
        for i, (proteinId, name, gos, pathways) in enumerate(proteins, start=1):
            sequence = Sequence(id=proteinId, name=proteinId.split('|')[1], sequence='MKV' * 10)
            sequence._clusterId = Integer(i)
            if annotated:
                sequence._GOs = String(gos)
                sequence._KEGG_Pathway = String(pathways)
                sequence._preferredName = String(name)
                sequence._eggnogDescription = String('{} protein'.format(name) if name else '')
            sequences.append(sequence)
        return sequences

    def _run(self):
        self.protocol.prioritizeStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputSequences']
        self.addCleanup(output.close)
        return list(output.iterItems(iterate=False))

    def testRankingAsTheOriginalWorkflow(self):
        ranked = self._run()
        self.assertEqual([s.getId() for s in ranked],
                         ['ORG|SENSOR', 'ORG|ABC', 'ORG|WALL', 'ORG|WALL2', 'ORG|ION'])
        self.assertEqual([s._totalScore.get() for s in ranked], [15, 8, 7, 7, 5])
        self.assertEqual([s._priority.get() for s in ranked], ['HIGH', 'MEDIUM', 'MEDIUM', 'MEDIUM', 'LOW'])
        self.assertEqual([s._rank.get() for s in ranked], [1, 2, 3, 4, 5])
        best = ranked[0]
        self.assertEqual((best._goScore.get(), best._koScore.get(), best._mapScore.get()), (8, 3, 4))
        self.assertIn('map:energy', best._scoredCategories.get())
        # Input attributes travel with the candidates.
        self.assertEqual(best._clusterId.get(), 2)
        self.assertEqual(best._preferredName.get(), 'cpxA')

        stats = readStats(self.protocol._statsPath())
        self.assertEqual((stats['scored'], stats['candidates'], stats['bestScore']), (7, 5, 15))
        self.assertEqual(stats['priorities'], {'HIGH': 1, 'MEDIUM': 3, 'LOW': 1})
        self.assertIn('5 of 7 proteins reach a GO score of 5', self.protocol._summary()[0])

    def testCandidatesTableAndViewerData(self):
        self._run()
        candidates = readCandidates(self.protocol.getCandidatesFile())
        self.assertEqual(candidateTableRows(candidates)[0],
                         (1, 'ORG|SENSOR', 'cpxA', 'cpxA protein', '8', '3', '4', '15', 'HIGH',
                          'GO:transport,GO:ion_transport,GO:membrane_localization,ko:adaptation,'
                          'map:adaptation,map:energy'))
        figure, (left, right) = plt.subplots(1, 2)
        self.addCleanup(plt.close, figure)
        self.assertEqual([bar.get_height() for bar in plotPriorityCounts(left, candidates)], [1, 3, 1])
        self.assertEqual(plotScoreComposition(right, candidates, top=2).tolist(), [15, 8])

    def testThresholdsAndCustomTables(self):
        self.protocol.goThreshold.set(2)
        self.protocol.highFraction.set(0.5)
        ranked = self._run()
        self.assertEqual(len(ranked), 6)
        self.assertEqual(ranked[-1].getId(), 'ORG|MEMBRANE')
        self.assertEqual([s._priority.get() for s in ranked].count('HIGH'), 2)  # 15 and 8 >= 7.5

        tables = copy.deepcopy(DEFAULT_SCORING)
        tables['ko']['ABC_transport'] = {'terms': ['ko02010'], 'score': 10}
        self.protocol.scoringTables.set(json.dumps(tables))
        self.protocol.goThreshold.set(5)
        self.protocol.highFraction.set(0.7)
        ranked = self._run()
        self.assertEqual(ranked[0].getId(), 'ORG|ABC')
        self.assertEqual(ranked[0]._totalScore.get(), 18)

    def testNoCandidateFailsCleanly(self):
        self.protocol.goThreshold.set(9)
        self.protocol.prioritizeStep()
        with patch.object(self.protocol, '_defineOutputs') as define:
            with self.assertRaisesRegex(RuntimeError, 'No protein reaches a GO score of 9'):
                self.protocol.createOutputStep()
            define.assert_not_called()

    def testValidation(self):
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.mediumFraction.set(0.8)
        self.assertTrue(any('MEDIUM <= HIGH' in e for e in self.protocol._validate()))
        self.protocol.mediumFraction.set(0.4)
        self.protocol.scoringTables.set('{"GO": {}}')
        self.assertTrue(any('exactly the keys' in e for e in self.protocol._validate()))
        self.protocol.scoringTables.set(json.dumps(DEFAULT_SCORING))
        self.protocol.inputSequences.set(self._buildSet(PROTEINS[:1], annotated=False, suffix='raw'))
        self.assertTrue(any('annotate them with eggNOG-mapper' in e for e in self.protocol._validate()))

    def testMissingInputIsReported(self):
        """The scheduler only waits for an input the protocol says is missing."""
        self.protocol.inputSequences.set(None)
        self.assertTrue(any('Select the input set of sequences' in e
                            for e in self.protocol._validate()))
        self.protocol.inputSequences.set(self._buildSet([], suffix='empty'))
        self.assertTrue(any('input set of sequences is empty' in e
                            for e in self.protocol._validate()))


if __name__ == '__main__':
    unittest.main()
