# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import json
import os
import shutil
import subprocess
import tempfile

from pyworkflow.protocol.constants import MODE_RESUME
from pyworkflow.tests import BaseTest, setupTestProject

from pwomics import Plugin
from pwomics.constants import RNASEQ_DIC
from pwomics.protocols import ProtBCFToolsIsec, ProtImportVCF
from pwomics.protocols.protocol_base import OmicsProtocol


def _writeVcf(path, sample, genotype):
    with open(path, 'w') as handle:
        handle.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n'.format(sample))
        handle.write('1\t10\t.\tA\tC\t.\tPASS\t.\tGT\t{}\n'.format(genotype))


class TestContinueAfterInputChange(BaseTest):
    """Continue must repeat the steps of a run whose inputs were changed."""

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.data = tempfile.mkdtemp(prefix='test_protocol_base_')
        cls.imports = []
        for sample, genotype in (('first', '0/1'), ('second', '1/1')):
            path = os.path.join(cls.data, sample + '.vcf')
            _writeVcf(path, sample, genotype)
            bgzip = cls._runBcftools(['view', '-Oz', '-o', path + '.gz', path])
            vcf = path + '.gz' if bgzip else path
            protocol = cls.newProtocol(ProtImportVCF, objLabel='import ' + sample, vcfsData=json.dumps([
                {'scientificName': 'Mus musculus', 'assembly': 'GRCm39', 'vcfFile': vcf}]))
            cls.launchProtocol(protocol)
            cls.imports.append(protocol)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.data, ignore_errors=True)

    @staticmethod
    def _bcftools():
        searchPath = os.pathsep.join(filter(None, (
            os.environ.get('RNASEQ_TEST_BIN'), Plugin.getEnvPath(RNASEQ_DIC, 'bin'), os.environ.get('PATH'))))
        return shutil.which('bcftools', path=searchPath)

    @classmethod
    def _runBcftools(cls, args):
        program = cls._bcftools()
        if program:
            subprocess.run([program] + args, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return bool(program)

    def _pointTo(self, pointer, importProtocol):
        item = next(iter(importProtocol.outputVCFs))
        pointer.set(importProtocol)
        pointer.setExtended('outputVCFs.{}'.format(item.getObjId()))

    def _sample(self, protocol, partition):
        with open(os.path.join(protocol._getExtraPath('partitions'), partition)) as handle:
            return next(line for line in handle if line.startswith('#CHROM')).rstrip('\n').split('\t')[9:]

    def testSignatureIgnoresExecutionSettings(self):
        protocol = self.newProtocol(ProtBCFToolsIsec)
        self._pointTo(protocol.inputFirst, self.imports[0])
        self._pointTo(protocol.inputSecond, self.imports[1])
        self.assertIsInstance(protocol, OmicsProtocol)
        before = protocol._getInputSignature()
        protocol.numberOfThreads.set(protocol.numberOfThreads.get() + 3)
        self.assertEqual(protocol._getInputSignature(), before)
        self._pointTo(protocol.inputFirst, self.imports[1])
        self._pointTo(protocol.inputSecond, self.imports[0])
        self.assertNotEqual(protocol._getInputSignature(), before)
        protocol._insertAllSteps()
        step = protocol._steps[0]
        self.assertEqual(step._args, ())  # the step function still gets only its own arguments
        self.assertEqual(json.loads(step.argsStr.get())['inputs'], protocol._getInputSignature())

    def testContinueRerunsSwappedInputs(self):
        if not self._bcftools():
            self.skipTest('bcftools not available; install the RNA-seq environment or set RNASEQ_TEST_BIN.')
        protocol = self.newProtocol(ProtBCFToolsIsec, objLabel='isec swapped on continue')
        self._pointTo(protocol.inputFirst, self.imports[0])
        self._pointTo(protocol.inputSecond, self.imports[1])
        self.launchProtocol(protocol)
        self.assertEqual(self._sample(protocol, '0003.vcf'), ['second'])

        protocol = self.proj.getProtocol(protocol.getObjId())
        self._pointTo(protocol.inputFirst, self.imports[1])
        self._pointTo(protocol.inputSecond, self.imports[0])
        protocol.runMode.set(MODE_RESUME)
        self.launchProtocol(protocol)
        protocol = self.proj.getProtocol(protocol.getObjId())
        self.assertEqual(self._sample(protocol, '0003.vcf'), ['first'])

        # Continue with nothing changed still skips the finished steps.
        protocol.runMode.set(MODE_RESUME)
        self.launchProtocol(protocol)
        with open(protocol.getLogPaths()[0]) as handle:
            self.assertIn('nothing to be done', handle.read())
