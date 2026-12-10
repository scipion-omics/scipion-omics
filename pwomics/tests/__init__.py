# **************************************************************************
# *
# * Authors:     Laura Perez Liens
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

from .tests_import_fastq import *
from .tests_fastp import *
from .tests_rnaseq_align import *
from .tests_download_genomes import *
from .tests_import_genomes import *
from .tests_picard import *
from .tests_gatk_mutect2 import *
from .tests_download_vcf import *
from .tests_import_vcf import *
from .tests_bcftools_isec import *
from .tests_vep import *
from .tests_vep_to_aminoacids import *
from .tests_cufflinks import *
from .tests_download_proteome import *
from .tests_download_deg import *
from .tests_filter_plasmid_proteins import *
from .tests_topology_filter import *
from .tests_blastp_filter import *
from .tests_cluster_proteomes import *
from .tests_eggnog_mapper import *
from .tests_prioritize_targets import *
from .tests_proteome_inputs import *
from .tests_viewer_proteomes import *

from enum import Enum
from pyworkflow.tests import DataSet

class DataSetGenomics(Enum):
    # Human
    humanDir = 'human'
    humanGtfFile = 'human/Homo_sapiens.GRCh38.116.chr1.gtf'
    humanGenomeFile = 'human/Homo_sapiens.GRCh38.chr1.fa'
    humanVcfFile = 'human/Homo_sapiens.GRCh38.116.chr1.clinically_associated.vcf.gz'
    humanVcfIndex = 'human/Homo_sapiens.GRCh38.116.chr1.clinically_associated.vcf.gz.csi'
    humanFastqR1 = 'human/SRR390728_1.fastq.gz'
    humanFastqR2 = 'human/SRR390728_2.fastq.gz'

    # Mouse
    mouseDir = 'mouse'
    mouseGtfFile = 'mouse/Mus_musculus.GRCm39.116.chr1.gtf'
    mouseGenomeFile = 'mouse/Mus_musculus.GRCm39.chr1.fa'
    mouseVcfFile = 'mouse/Mus_musculus.GRCm39.116.chr1.vcf.gz'
    mouseVcfIndex = 'mouse/Mus_musculus.GRCm39.116.chr1.vcf.gz.csi'
    mouseFastq = 'mouse/SRR1552445.fastq.gz'


DataSet(name='genomics', folder='genomics', files={el.name: el.value for el in DataSetGenomics})
