# **************************************************************************
# *
# * Scipion-Omics: rank annotated proteins as antimicrobial targets from
# * their GO terms and KEGG pathways.
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * All comments concerning this program package may be sent to
# * scipion@cnb.csic.es.
# *
# **************************************************************************

import csv
import json
import os
from collections import Counter

from pwem.objects import SetOfSequences
from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.object import Float, Integer, String
from pyworkflow.protocol.params import FloatParam, PointerParam, TextParam

from pwomics.utils.utilsProteome import (DEFAULT_SCORING, PRIORITIES, assignPriorities,
                                        parseScoringTables, readStats, scoreCandidate, writeStats)

CANDIDATE_COLUMNS = ('rank', 'protein_id', 'preferred_name', 'description', 'go_score', 'ko_score',
                     'map_score', 'total_score', 'priority', 'categories')


class ProtPrioritizeTargets(OmicsProtocol):
    """Rank annotated proteins as antimicrobial targets from their GO terms and KEGG pathways.

    Last step of the antimicrobial target workflow. Each protein scores the
    functional categories its annotation matches, as in the original
    workflow:

    GO terms
        transport (3), ion transport (3) and membrane localisation (2).
    KEGG pathways, ko identifiers
        environmental adaptation (3), nutrient uptake (3) and secretion (2).
    KEGG pathways, map identifiers
        ABC transporters (3), adaptation (3), secretion (2), cell wall
        (2) and energy (1).

    A category scores once when any of its terms is present; terms are
    compared exactly, with no GO hierarchy. Both ko and map scores come
    from the KEGG pathway column of eggNOG-mapper (ko02010, map02010), as in
    the original workflow, not from the KEGG orthology column. The tables
    can be edited, as JSON.

    Only proteins whose GO score reaches the threshold (5 by default:
    transport plus membrane, for instance) are ranked. Their total score is
    GO + ko + map, and their priority is HIGH from 70 % of the best total,
    MEDIUM from 40 % and LOW below.

    Input
    -----
    Sequences annotated by eggNOG-mapper, or any set of sequences with the
    ``_GOs`` and ``_KEGG_Pathway`` attributes (comma separated terms).

    Output
    ------
    outputSequences : SetOfSequences
        The ranked candidates, best first, keeping their attributes, plus
        ``_rank``, ``_goScore``, ``_koScore``, ``_mapScore``, ``_totalScore``,
        ``_priority`` and ``_scoredCategories``.
    extra/candidates.tsv
        The ranking as a table.
    extra/prioritization_stats.json
        Proteins scored, passing the GO threshold, and per priority.
    """

    _label = 'prioritize antimicrobial targets'
    _possibleOutputs = {'outputSequences': SetOfSequences}

    REQUIRED_ATTRIBUTES = ('_GOs', '_KEGG_Pathway')

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputSequences', PointerParam, pointerClass='SetOfSequences',
                      label='Annotated sequences: ',
                      help='Output of the eggNOG-mapper annotation, or sequences with the _GOs '
                           'and _KEGG_Pathway attributes.')

        form.addSection(label='Scoring')
        form.addParam('goThreshold', FloatParam, default=5, label='Minimum GO score: ',
                      help='Proteins with a lower GO score are not ranked. With the default '
                           'tables the GO score goes from 0 to 8.')
        form.addParam('highFraction', FloatParam, default=0.7, label='HIGH from (fraction of best): ',
                      help='Candidates whose total score reaches this fraction of the best one '
                           'are HIGH priority.')
        form.addParam('mediumFraction', FloatParam, default=0.4, label='MEDIUM from (fraction of best): ',
                      help='Candidates below HIGH that reach this fraction of the best total '
                           'score are MEDIUM priority; the rest are LOW.')
        form.addParam('scoringTables', TextParam, default=json.dumps(DEFAULT_SCORING, indent=2),
                      label='Scoring tables (JSON): ', expertLevel=1,
                      help='Categories of each kind (GO, ko, map), with their terms and score. '
                           'The default ones are those of the original workflow.')

    def _insertAllSteps(self):
        self._insertFunctionStep('prioritizeStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Paths
    # ---------------------------------------------------------------------

    def _statsPath(self):
        return self._getExtraPath('prioritization_stats.json')

    def _rankingPath(self):
        return self._getExtraPath('ranking.json')

    def getCandidatesFile(self):
        return self._getExtraPath('candidates.tsv')

    # ---------------------------------------------------------------------
    # Steps
    # ---------------------------------------------------------------------

    @staticmethod
    def _attribute(sequence, name):
        value = getattr(sequence, name, None)
        return (value.get() if value is not None else '') or ''

    def prioritizeStep(self):
        tables = parseScoringTables(self.scoringTables.get())
        scored, candidates = 0, []
        for sequence in self.inputSequences.get().iterItems(iterate=False):
            scored += 1
            scores, matched = scoreCandidate(self._attribute(sequence, '_GOs'),
                                             self._attribute(sequence, '_KEGG_Pathway'), tables)
            if scores['GO'] >= self.goThreshold.get():
                candidates.append(dict(objId=sequence.getObjId(), proteinId=sequence.getId(),
                                       name=self._attribute(sequence, '_preferredName'),
                                       description=self._attribute(sequence, '_eggnogDescription'),
                                       scores=scores, categories=matched))

        # Stable: candidates with the same total keep their input order, as in the original.
        candidates.sort(key=lambda candidate: -candidate['scores']['total'])
        priorities = assignPriorities([c['scores']['total'] for c in candidates],
                                      self.highFraction.get(), self.mediumFraction.get())
        for rank, (candidate, priority) in enumerate(zip(candidates, priorities), start=1):
            candidate.update(rank=rank, priority=priority)

        temporary = self.getCandidatesFile() + '.part'
        with open(temporary, 'w', encoding='utf-8', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(CANDIDATE_COLUMNS)
            for c in candidates:
                writer.writerow((c['rank'], c['proteinId'], c['name'], c['description'],
                                 c['scores']['GO'], c['scores']['ko'], c['scores']['map'],
                                 c['scores']['total'], c['priority'], ','.join(c['categories'])))
        os.replace(temporary, self.getCandidatesFile())

        counts = Counter(c['priority'] for c in candidates)
        writeStats(self._rankingPath(), candidates)
        writeStats(self._statsPath(), dict(
            scored=scored, candidates=len(candidates),
            bestScore=candidates[0]['scores']['total'] if candidates else None,
            priorities={priority: counts.get(priority, 0) for priority in PRIORITIES}))

    def createOutputStep(self):
        candidates = readStats(self._rankingPath())
        if not candidates:
            raise RuntimeError('No protein reaches a GO score of {}: none can be ranked. Lower the '
                               'minimum GO score or review the scoring tables.'.format(
                                   self.goThreshold.get()))

        inputSequences = self.inputSequences.get()
        outputSequences = SetOfSequences().create(outputPath=self._getPath())
        outputSequences.copyInfo(inputSequences)
        for candidate in candidates:
            sequence = inputSequences[candidate['objId']].clone()
            sequence.setObjId(None)
            sequence._rank = Integer(candidate['rank'])
            sequence._goScore = Float(candidate['scores']['GO'])
            sequence._koScore = Float(candidate['scores']['ko'])
            sequence._mapScore = Float(candidate['scores']['map'])
            sequence._totalScore = Float(candidate['scores']['total'])
            sequence._priority = String(candidate['priority'])
            sequence._scoredCategories = String(','.join(candidate['categories']))
            outputSequences.append(sequence)

        counts = readStats(self._statsPath())['priorities']
        outputSequences.setObjLabel('Ranked targets ({} HIGH, {} MEDIUM, {} LOW)'.format(
            counts['HIGH'], counts['MEDIUM'], counts['LOW']))
        self._defineOutputs(outputSequences=outputSequences)
        self._defineSourceRelation(self.inputSequences, outputSequences)

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        errors = []
        try:
            parseScoringTables(self.scoringTables.get() or '')
        except ValueError as exc:
            errors.append(str(exc))
        high, medium = self.highFraction.get(), self.mediumFraction.get()
        if high is None or medium is None or not 0 <= medium <= high <= 1:
            errors.append('The priority fractions must satisfy 0 <= MEDIUM <= HIGH <= 1.')
        if self.goThreshold.get() is None or self.goThreshold.get() < 0:
            errors.append('The minimum GO score cannot be negative.')

        inputSequences = self.inputSequences.get()
        if inputSequences is None:
            errors.append('Select the input set of sequences.')
        elif not len(inputSequences):
            errors.append('The input set of sequences is empty.')
        else:
            first = inputSequences.getFirstItem()
            missing = [name for name in self.REQUIRED_ATTRIBUTES
                       if first is not None and not hasattr(first, name)]
            if missing:
                errors.append('The input sequences have no {} attributes: annotate them with '
                              'eggNOG-mapper first.'.format(', '.join(missing)))
        return errors

    def _summary(self):
        try:
            stats = readStats(self._statsPath())
        except (OSError, ValueError):
            return ['No proteins ranked yet.']
        return ['{candidates} of {scored} proteins reach a GO score of {threshold} and are ranked '
                '(best total score {bestScore}): {high} HIGH, {medium} MEDIUM, {low} LOW.'.format(
                    threshold=self.goThreshold.get(), high=stats['priorities']['HIGH'],
                    medium=stats['priorities']['MEDIUM'], low=stats['priorities']['LOW'], **stats)]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []
        return ['Candidates were scored on GO terms and KEGG pathways related to transport, '
                'membrane localisation, adaptation, secretion, cell wall and energy; proteins '
                'with a GO score of at least {} were ranked and classified as HIGH (>= {}% of the '
                'best score), MEDIUM (>= {}%) or LOW priority.'.format(
                    self.goThreshold.get(), round(self.highFraction.get() * 100),
                    round(self.mediumFraction.get() * 100))]
