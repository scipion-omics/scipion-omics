# **************************************************************************
# *
# * Shared helpers for the antimicrobial target workflow: protein FASTA
# * filtering, per-organism filtering statistics and NCBI GFF3 parsing.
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

import json
import os
import re
from urllib.parse import unquote

GFF_REGION = 'region'
GFF_CDS = 'CDS'
PLASMID_GENOME = 'plasmid'


# ---------------------------------------------------------------------
# Protein FASTA handling
# ---------------------------------------------------------------------

def iterFastaRecords(fastaFile):
    """Yield ``(header, lines)`` per record, without loading the whole file.

    ``header`` is the description line without its leading '>' and without
    the trailing newline. ``lines`` are the raw sequence lines, newlines
    included, so a record can be written back out unchanged.
    """
    header, lines = None, []

    with open(fastaFile, encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    yield header, lines
                header, lines = line[1:].rstrip('\n'), []
            elif header is not None and line.strip():
                lines.append(line)

    if header is not None:
        yield header, lines


def getRecordId(header):
    """Return the identifier of a FASTA header: its first blank-free token."""
    parts = header.split()
    return parts[0] if parts else ''


def countFastaRecords(fastaFile):
    """Return how many records a protein FASTA holds."""
    return sum(1 for _ in iterFastaRecords(fastaFile))


def getFastaIds(fastaFile):
    """Return the identifiers of every record in a protein FASTA."""
    return [getRecordId(header) for header, _ in iterFastaRecords(fastaFile)]


def writeFastaRecords(records, outputFile):
    """Write ``(header, lines)`` records, leaving no partial file behind."""
    temporary = outputFile + '.part'

    try:
        with open(temporary, 'w', encoding='utf-8') as handle:
            for header, lines in records:
                handle.write('>{}\n'.format(header))
                handle.writelines(lines)
        os.replace(temporary, outputFile)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


def filterFastaByIds(inputFile, outputFile, selectedIds, keepSelected=True):
    """Filter a protein FASTA by identifier.

    With ``keepSelected`` the records in ``selectedIds`` are written out;
    otherwise they are the ones removed. Returns the filtering statistics.
    """
    selectedIds = set(selectedIds)
    total, kept = 0, 0

    def records():
        nonlocal total, kept
        for header, lines in iterFastaRecords(inputFile):
            total += 1
            if (getRecordId(header) in selectedIds) == keepSelected:
                kept += 1
                yield header, lines

    writeFastaRecords(records(), outputFile)
    return total, kept


# ---------------------------------------------------------------------
# Filtering statistics
# ---------------------------------------------------------------------

def buildFilterStats(name, total, kept, **extra):
    """Summarise one organism's filtering step, as the workflow reports it."""
    stats = {
        'name': name,
        'total': total,
        'kept': kept,
        'removed': total - kept,
        'percentageKept': round(kept / total * 100, 2) if total else 0.0,
    }
    stats.update(extra)
    return stats


def writeStats(statsFile, stats):
    """Store per-organism statistics as JSON, atomically."""
    temporary = statsFile + '.part'

    try:
        with open(temporary, 'w', encoding='utf-8') as handle:
            json.dump(stats, handle, indent=2)
        os.replace(temporary, statsFile)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


def readStats(statsFile):
    """Read back statistics written by :func:`writeStats`."""
    with open(statsFile, encoding='utf-8') as handle:
        return json.load(handle)


# ---------------------------------------------------------------------
# NCBI GFF3 parsing
# ---------------------------------------------------------------------

def parseGffAttributes(column):
    """Parse a GFF3 attribute column, undoing its percent-encoding."""
    attributes = {}

    for field in column.strip().split(';'):
        if '=' not in field:
            continue
        key, _, value = field.partition('=')
        attributes[unquote(key.strip())] = unquote(value.strip())

    return attributes


def iterGffFeatures(gffFile, featureTypes=None):
    """Yield ``(seqId, featureType, attributes)`` for the requested features."""
    with open(gffFile, encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue

            columns = line.rstrip('\n').split('\t')
            if len(columns) < 9:
                continue

            if featureTypes is None or columns[2] in featureTypes:
                yield columns[0], columns[2], parseGffAttributes(columns[8])


def getPlasmidSeqIds(gffFile):
    """Return the sequence identifiers annotated as plasmids.

    NCBI marks every replicon with a ``region`` feature carrying
    ``genome=plasmid`` (plus ``plasmid-name``) or ``genome=chromosome``.
    """
    plasmids = set()

    for seqId, _, attributes in iterGffFeatures(gffFile, (GFF_REGION,)):
        if attributes.get('genome', '').lower() == PLASMID_GENOME:
            plasmids.add(seqId)

    return plasmids


def mapProteinsToSeqIds(gffFile):
    """Map each annotated protein to the replicons that encode it."""
    proteins = {}

    for seqId, _, attributes in iterGffFeatures(gffFile, (GFF_CDS,)):
        proteinId = attributes.get('protein_id')
        if proteinId:
            proteins.setdefault(proteinId, set()).add(seqId)

    return proteins


def getPlasmidProteinIds(gffFile):
    """Return the proteins encoded exclusively on plasmids.

    A protein with identical copies on a plasmid and on the chromosome is
    not plasmid-borne, so it is kept out of this set.
    """
    plasmids = getPlasmidSeqIds(gffFile)

    if not plasmids:
        return set()

    return {proteinId for proteinId, seqIds in mapProteinsToSeqIds(gffFile).items()
            if seqIds and seqIds.issubset(plasmids)}


# ---------------------------------------------------------------------
# Membrane topology prediction (TMbed, DeepTMHMM)
# ---------------------------------------------------------------------

# Protein classes, as DeepTMHMM names them. TMbed labels residues instead, so its
# predictions are reduced to these same classes to keep both engines comparable.
TOPOLOGY_CLASSES = ('TM', 'SP+TM', 'SP', 'GLOB', 'BETA')
TOPOLOGY_HELIX = 'M'

# TMbed residue labels (--out-format=4): alpha helices, beta strands, signal peptide.
TMBED_HELICES = 'Hh'
TMBED_STRANDS = 'Bb'
TMBED_SIGNAL = 'S'


def splitFastaChunks(fastaFile, outputDir, chunkSize):
    """Split a protein FASTA into ``chunk_<i>.fasta`` files of ``chunkSize`` records.

    Headers are reduced to the record identifier, so the predictor reports
    exactly the identifiers used to filter the FASTA back. Chunking is
    deterministic, which lets an interrupted prediction resume from the
    chunks already processed. Returns the chunk paths in order.
    """
    if chunkSize < 1:
        raise ValueError('Chunk size must be at least 1')
    os.makedirs(outputDir, exist_ok=True)

    chunks, current = [], []

    def flush():
        path = os.path.join(outputDir, 'chunk_{}.fasta'.format(len(chunks)))
        writeFastaRecords(current, path)
        chunks.append(path)

    for header, lines in iterFastaRecords(fastaFile):
        current.append((getRecordId(header), lines))
        if len(current) == chunkSize:
            flush()
            current = []

    if current:
        flush()

    return chunks


def iterThreeLine(threeLineFile):
    """Yield ``(proteinId, topologyClass, sequence, topology)`` from a DeepTMHMM 3line file.

    Each record is a ``>id | CLASS`` header followed by the sequence and by
    its per-residue topology (I inside, O outside, M membrane helix, B beta
    strand, S signal peptide, P periplasm).
    """
    with open(threeLineFile, encoding='utf-8') as handle:
        lines = [line.strip() for line in handle if line.strip()]

    for i in range(0, len(lines), 3):
        header = lines[i]
        if not header.startswith('>') or i + 2 >= len(lines):
            raise ValueError('Malformed DeepTMHMM 3line record near line {} of {}'.format(
                i + 1, threeLineFile))
        left, separator, tag = header[1:].rpartition('|')
        if not separator:
            raise ValueError('DeepTMHMM header without topology class: {}'.format(header))
        yield getRecordId(left), tag.strip().upper(), lines[i + 1], lines[i + 2]


def countTopologySegments(topology, letters=TOPOLOGY_HELIX):
    """Count the segments made of any of ``letters`` in a topology string.

    A segment ends where a residue outside ``letters`` appears, and also where
    the label itself changes: TMbed writes the orientation of each membrane
    segment in its case, so ``HHhh`` is two helices and not one.
    """
    count, previous = 0, None
    for state in topology:
        if state in letters and (previous is None or previous not in letters or state != previous):
            count += 1
        previous = state
    return count


def iterTmbedPredictions(predictionFile):
    """Yield ``(proteinId, sequence, labels)`` from a TMbed ``--out-format=4`` file.

    TMbed writes the same three lines per protein as DeepTMHMM (header,
    sequence, per-residue labels) but puts no class in the header: the class
    has to be derived from the labels, with :func:`classifyTmbedLabels`.
    """
    with open(predictionFile, encoding='utf-8') as handle:
        lines = [line.strip() for line in handle if line.strip()]

    for i in range(0, len(lines), 3):
        header = lines[i]
        if not header.startswith('>') or i + 2 >= len(lines):
            raise ValueError('Malformed TMbed record near line {} of {}'.format(
                i + 1, predictionFile))
        sequence, labels = lines[i + 1], lines[i + 2]
        if len(sequence) != len(labels):
            raise ValueError('TMbed labelled {} residues of the {} of {}'.format(
                len(labels), len(sequence), getRecordId(header[1:])))
        yield getRecordId(header[1:]), sequence, labels


def classifyTmbedLabels(labels):
    """Reduce TMbed residue labels to a DeepTMHMM class and a helix count.

    A protein with alpha helices is TM, or SP+TM when it also carries a signal
    peptide; one with only beta strands is a BETA barrel; one with only a
    signal peptide is SP; anything else is globular. Beta barrels keep their
    class whether or not they have a signal peptide, as DeepTMHMM reports them.
    """
    helices = countTopologySegments(labels, TMBED_HELICES)
    hasSignal = TMBED_SIGNAL in labels

    if helices:
        return ('SP+TM' if hasSignal else 'TM'), helices
    if any(label in TMBED_STRANDS for label in labels):
        return 'BETA', 0
    return ('SP' if hasSignal else 'GLOB'), 0


# ---------------------------------------------------------------------
# BLASTP homology filtering
# ---------------------------------------------------------------------

# Tabular columns requested from blastp: the 12 of -outfmt 6, as the original
# workflow reads them, plus the query coverage, which it did not use.
BLAST_COLUMNS = ('qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
                 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'qcovs')
BLAST_OUTFMT = '6 ' + ' '.join(BLAST_COLUMNS)
BLAST_FLOATS = ('pident', 'evalue', 'bitscore', 'qcovs')


def iterBlastHits(tabularFile):
    """Yield one dict per hit of a blastp ``BLAST_OUTFMT`` tabular file.

    Identity, e-value, bit score and query coverage are floats; the rest stay
    as text. A row with a different number of columns is rejected, since it
    means the file was not written with ``BLAST_OUTFMT``.
    """
    with open(tabularFile, encoding='utf-8') as handle:
        for number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith('#'):
                continue
            values = line.rstrip('\n').split('\t')
            if len(values) != len(BLAST_COLUMNS):
                raise ValueError('Line {} of {} has {} columns, expected {}'.format(
                    number, tabularFile, len(values), len(BLAST_COLUMNS)))
            hit = dict(zip(BLAST_COLUMNS, values))
            for column in BLAST_FLOATS:
                hit[column] = float(hit[column])
            yield hit


def isHomologousHit(hit, minIdentity, minCoverage=0):
    """Whether a hit meets the identity and, if set, query coverage thresholds."""
    return hit['pident'] >= minIdentity and (not minCoverage or hit['qcovs'] >= minCoverage)


def getHomologousIds(tabularFile, minIdentity, minCoverage=0):
    """Return the query proteins with at least one hit over the thresholds."""
    return {hit['qseqid'] for hit in iterBlastHits(tabularFile)
            if isHomologousHit(hit, minIdentity, minCoverage)}


def getBestHits(tabularFile):
    """Return the best hit of each query protein, by bit score, in file order."""
    best = {}
    for hit in iterBlastHits(tabularFile):
        current = best.get(hit['qseqid'])
        if current is None or hit['bitscore'] > current['bitscore']:
            best[hit['qseqid']] = hit
    return best


# ---------------------------------------------------------------------
# CD-HIT conservation clustering
# ---------------------------------------------------------------------

# Separates the organism from the protein in the identifiers given to CD-HIT,
# as the original workflow does. Organism names never contain it; protein
# identifiers may (sp|P0A6Y8|DNAK_ECOLI), so only the first one splits.
ORGANISM_SEPARATOR = '|'
CDHIT_MEMBER = re.compile(r'^\d+\s+(?P<length>\d+)(?:aa|nt),\s+>(?P<id>.+?)\.\.\.\s*'
                          r'(?:(?P<representative>\*)|at\s+(?:[+-]/)?(?P<identity>[\d.]+)%)\s*$')


def joinOrganismId(organism, proteinId):
    return '{}{}{}'.format(organism, ORGANISM_SEPARATOR, proteinId)


def splitOrganismId(memberId):
    """Return ``(organism, proteinId)`` of an identifier made by :func:`joinOrganismId`."""
    organism, separator, proteinId = memberId.partition(ORGANISM_SEPARATOR)
    if not separator:
        raise ValueError('Identifier without organism: {}'.format(memberId))
    return organism, proteinId


def cdhitWordSize(identity):
    """Word size CD-HIT recommends for a protein identity threshold (0.4 to 1)."""
    if identity >= 0.7:
        return 5
    if identity >= 0.6:
        return 4
    if identity >= 0.5:
        return 3
    if identity >= 0.4:
        return 2
    raise ValueError('CD-HIT clusters proteins from 40% identity on, not at {}'.format(identity))


def parseCdHitClusters(clstrFile):
    """Read a CD-HIT ``.clstr`` file, written with ``-d 0``.

    Returns one dict per cluster, in file order, with its number
    (``clusterId``) and its ``members``: dicts with ``id``, ``length``,
    ``representative`` and ``identity`` to the representative (100 for it).
    """
    clusters = []

    with open(clstrFile, encoding='utf-8') as handle:
        for number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith('>Cluster'):
                clusters.append({'clusterId': int(line.split()[1]), 'members': []})
                continue
            match = CDHIT_MEMBER.match(line)
            if not clusters or not match:
                raise ValueError('Unexpected line {} in {}: {}'.format(number, clstrFile, line))
            representative = bool(match.group('representative'))
            clusters[-1]['members'].append({
                'id': match.group('id'), 'length': int(match.group('length')),
                'representative': representative,
                'identity': 100.0 if representative else float(match.group('identity'))})

    for cluster in clusters:
        if sum(member['representative'] for member in cluster['members']) != 1:
            raise ValueError('Cluster {} of {} has no single representative'.format(
                cluster['clusterId'], clstrFile))
    return clusters


def summariseCluster(cluster):
    """Return the representative, size and organisms of a parsed CD-HIT cluster."""
    representative = next(member for member in cluster['members'] if member['representative'])
    organisms = []
    for member in cluster['members']:
        organism = splitOrganismId(member['id'])[0]
        if organism not in organisms:
            organisms.append(organism)
    return representative, len(cluster['members']), organisms


# ---------------------------------------------------------------------
# eggNOG-mapper functional annotation
# ---------------------------------------------------------------------

EGGNOG_MISSING = '-'


def iterEggnogAnnotations(annotationsFile):
    """Yield one dict per annotated protein of an ``.emapper.annotations`` file.

    Comment lines start with ``##``; the column names come from the
    ``#query`` header line, so the reader follows the eggNOG-mapper version
    that wrote the file. Empty values (``-``) are returned as ''.
    """
    columns = None
    with open(annotationsFile, encoding='utf-8') as handle:
        for number, line in enumerate(handle, start=1):
            line = line.rstrip('\n')
            if not line or line.startswith('##'):
                continue
            if line.startswith('#'):
                columns = line[1:].split('\t')
                continue
            if columns is None:
                raise ValueError('{} has no #query header before line {}'.format(annotationsFile, number))
            values = line.split('\t')
            if len(values) != len(columns):
                raise ValueError('Line {} of {} has {} columns, expected {}'.format(
                    number, annotationsFile, len(values), len(columns)))
            yield {column: '' if value == EGGNOG_MISSING else value
                   for column, value in zip(columns, values)}


def splitEggnogTerms(value):
    """Split a comma separated eggNOG column (GOs, KEGG_ko, ...) into its terms."""
    return [term.strip() for term in (value or '').split(',')
            if term.strip() and term.strip() != EGGNOG_MISSING]


# ---------------------------------------------------------------------
# Target prioritisation
# ---------------------------------------------------------------------

# Scoring tables of the original workflow (prioritization.py). Each category adds its
# score once when any of its terms is present. "ko" and "map" are the two kinds of
# pathway identifiers eggNOG-mapper writes in KEGG_Pathway (ko02010 and map02010),
# not the KEGG orthology column (ko:K02003).
DEFAULT_SCORING = {
    'GO': {
        'transport': {'terms': ['GO:0055085', 'GO:0005215'], 'score': 3},
        'ion_transport': {'terms': ['GO:0015075'], 'score': 3},
        'membrane_localization': {'terms': ['GO:0016020', 'GO:0005886', 'GO:0071944'], 'score': 2},
    },
    'ko': {
        'adaptation': {'terms': ['ko02024', 'ko02020'], 'score': 3},
        'nutrient_uptake': {'terms': ['ko02060'], 'score': 3},
        'secretion': {'terms': ['ko03060', 'ko03070'], 'score': 2},
    },
    'map': {
        'ABC_transport': {'terms': ['map02010'], 'score': 3},
        'adaptation': {'terms': ['map02024', 'map02020', 'map02060'], 'score': 3},
        'secretion': {'terms': ['map03060', 'map03070'], 'score': 2},
        'cell_wall': {'terms': ['map00550'], 'score': 2},
        'energy': {'terms': ['map00190'], 'score': 1},
    },
}
SCORING_KINDS = ('GO', 'ko', 'map')
PRIORITIES = ('HIGH', 'MEDIUM', 'LOW')


def parseScoringTables(text):
    """Read and check scoring tables written as JSON, in the layout of DEFAULT_SCORING."""
    try:
        tables = json.loads(text)
    except ValueError as exc:
        raise ValueError('The scoring tables are not valid JSON: {}'.format(exc))
    if not isinstance(tables, dict) or set(tables) != set(SCORING_KINDS):
        raise ValueError('The scoring tables need exactly the keys {}'.format(', '.join(SCORING_KINDS)))
    for kind, categories in tables.items():
        if not isinstance(categories, dict):
            raise ValueError('"{}" must map category names to terms and scores'.format(kind))
        for name, category in categories.items():
            if (not isinstance(category, dict) or not isinstance(category.get('terms'), list)
                    or not category['terms'] or not isinstance(category.get('score'), (int, float))
                    or isinstance(category.get('score'), bool)):
                raise ValueError('Category "{}" of "{}" needs a non-empty "terms" list and a '
                                 'numeric "score"'.format(name, kind))
            prefix = {'GO': 'GO:', 'ko': 'ko', 'map': 'map'}[kind]
            wrong = [term for term in category['terms'] if not str(term).startswith(prefix)]
            if wrong:
                raise ValueError('Terms of "{}" must start with {}: {}'.format(kind, prefix, wrong[0]))
    return tables


def scoreTerms(terms, categories):
    """Score the categories with any term present; return the score and their names."""
    terms, score, matched = set(terms), 0, []
    for name, category in categories.items():
        if terms.intersection(category['terms']):
            score += category['score']
            matched.append(name)
    return score, matched


def scoreCandidate(gos, keggPathways, tables):
    """GO, ko and map scores of one protein, from its eggNOG GOs and KEGG_Pathway columns."""
    pathways = splitEggnogTerms(keggPathways)
    scores, matched = {}, []
    for kind, terms in (('GO', splitEggnogTerms(gos)),
                        ('ko', [term for term in pathways if term.startswith('ko')]),
                        ('map', [term for term in pathways if term.startswith('map')])):
        scores[kind], names = scoreTerms(terms, tables[kind])
        matched += ['{}:{}'.format(kind, name) for name in names]
    scores['total'] = scores['GO'] + scores['ko'] + scores['map']
    return scores, matched


def assignPriorities(scores, highFraction=0.7, mediumFraction=0.4):
    """HIGH, MEDIUM or LOW for each total score, relative to the best one."""
    if not scores:
        return []
    best = max(scores)
    return ['HIGH' if score >= highFraction * best else
            'MEDIUM' if score >= mediumFraction * best else 'LOW' for score in scores]


def iterSequenceRecords(sequenceSet, prefix='sequence'):
    """Yield one ``(header, lines)`` FASTA record per item of a SetOfSequences.

    Identifiers are kept as they are but for whitespace, which BLAST, CD-HIT
    and eggNOG-mapper all cut the identifier at; items without one are
    numbered. Sequences with no residues are skipped, as they would break
    every downstream tool.
    """
    for i, sequence in enumerate(sequenceSet, start=1):
        residues = (sequence.getSequence() or '').strip()
        if not residues:
            continue

        name = sequence.getId() or sequence.getSeqName() or '{}_{}'.format(prefix, i)
        description = sequence.getDescription()
        header = '_'.join(str(name).split())
        if description:
            header += ' ' + str(description).replace('\n', ' ')

        yield header, [residues + '\n']
