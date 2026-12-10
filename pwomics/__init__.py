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

"""
scipion-omics: Scipion plugin for genomics, transcriptomics and proteomics.
"""

import os
import subprocess
from subprocess import run

from scipion.install.funcs import InstallHelper
import pwem

from .constants import *
from . import version

_logo = None
__version__ = version.__version__


class Plugin(pwem.Plugin):
    @classmethod
    def _defineVariables(cls):
        cls._defineEmVar(RNASEQ_DIC['home'], cls.getEnvName(RNASEQ_DIC))
        cls._defineEmVar(CUFFLINKS_DIC['home'], cls.getEnvName(CUFFLINKS_DIC))
        cls._defineEmVar(ARRIBA_DIC['home'], cls.getEnvName(ARRIBA_DIC))
        cls._defineEmVar(PVACTOOLS_DIC['home'], cls.getEnvName(PVACTOOLS_DIC))

    @classmethod
    def defineBinaries(cls, env):
        cls.addRNASeqPackage(env)
        cls.addCufflinksPackage(env)
        cls.addArribaPackage(env)
        cls.addPVACtoolsPackage(env)

    ##################### ENVIRONMENT HELPERS ######################
    @classmethod
    def getEnvName(cls, packageDictionary):
        """ This function returns the name of the conda environment for a given package. """
        return '{}-{}'.format(packageDictionary['name'], packageDictionary['version'])

    @classmethod
    def getEnvActivationCommand(cls, packageDictionary, condaHook=True):
        """ This function returns the conda enviroment activation command for a given package. """
        return '{}conda activate {}'.format(cls.getCondaActivationCmd() if condaHook else '', cls.getEnvName(packageDictionary))

    @classmethod
    def getEnvPath(cls, packageDictionary=None, innerPath=None):
        """ This function returns the root path for the env given it's dictionary. """
        # Command to extract the base path
        condaCmd = f'{cls.getCondaActivationCmd()} conda activate && echo $CONDA_PREFIX'

        # Getting the base path
        basePath = subprocess.run(condaCmd, shell=True, stdout=subprocess.PIPE).stdout.strip().decode('utf-8')

        # Getting env base path
        envBasePath = os.path.join(basePath, 'envs', cls.getEnvName(packageDictionary)) if packageDictionary else basePath

        # Returning env path
        return os.path.join(envBasePath, innerPath) if innerPath else envBasePath

    ##################### PACKAGES ######################
    @classmethod
    def addRNASeqPackage(cls, env, default=True):
        installer = InstallHelper(
            RNASEQ_DIC['name'],
            packageHome=cls.getVar(RNASEQ_DIC['home']),
            packageVersion=RNASEQ_DIC['version']
        )

        rnaseqEnvName = cls.getEnvName(RNASEQ_DIC)

        installer.addCommand(
            f'conda create -y -n {rnaseqEnvName} '
            f'-c conda-forge -c bioconda '
            f'fastqc={FASTQC_DIC["version"]} '
            f'fastp={FASTP_DIC["version"]} '
            f'star={STAR_DIC["version"]} '
            f'hisat2={HISAT2_DIC["version"]} '
            f'samtools={SAMTOOLS_DIC["version"]} '
            f'picard={PICARD_DIC["version"]} '
            f'gatk4={GATK_DIC["version"]} '
            f'igv={IGV_DIC["version"]} '
            f'igvtools={IGVTOOLS_DIC["version"]} '
            f'ncbi-datasets-cli={NCBI_DATASETS_DIC["version"]}',
            'RNASEQ_ENV_CREATED'
        ).addCommand(
            f'conda install -y -n {rnaseqEnvName} '
            f'-c conda-forge -c bioconda '
            f'bcftools={BCFTOOLS_DIC["version"]}',
            'RNASEQ_BCFTOOLS_INSTALLED'
        ).addCommand(
            f'conda install -y -n {rnaseqEnvName} '
            f'-c conda-forge -c bioconda '
            f'ensembl-vep={VEP_DIC["version"]}',
            'RNASEQ_VARIANT_ANNOTATION_TOOLS_INSTALLED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    @classmethod
    def addCufflinksPackage(cls, env, default=True):
        installer = InstallHelper(
            CUFFLINKS_DIC['name'],
            packageHome=cls.getVar(CUFFLINKS_DIC['home']),
            packageVersion=CUFFLINKS_DIC['version']
        )

        installer.addCommand(
            f'conda create -y -n cufflinks-{CUFFLINKS_DIC["version"]} '
            f'-c conda-forge -c bioconda '
            f'python=3.6 '
            f'cufflinks={CUFFLINKS_DIC["version"]}',
            'CUFFLINKS_ENV_CREATED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    ##################### RUN CALLS ######################
    @classmethod
    def runCondaCommand(cls, protocol, args, condaDic, program, cwd=None, popen=False,
                        silent=True, retOut=False, gpuIdx=None):
        """ General function to run conda commands """
        result = None
        gpuStr = f'CUDA_VISIBLE_DEVICES={gpuIdx}' if gpuIdx else ''
        fullProgram = f'{cls.getEnvActivationCommand(condaDic)} && {gpuStr} {program} '
        if not popen and not retOut:
            protocol.runJob(fullProgram, args, env=cls.getEnviron(), cwd=cwd, numberOfThreads=1)
        else:
            if not retOut:
                kwargs = {}
                if silent:
                    kwargs = {"stdout": subprocess.DEVNULL, "stderr": subprocess.DEVNULL}
                run(fullProgram + args, env=cls.getEnviron(), cwd=cwd, shell=True, **kwargs)
            else:
                result = subprocess.check_output(fullProgram + args, cwd=cwd, shell=True, text=True)
        return result

    @classmethod
    def addArribaPackage(cls, env, default=True):
        # Arriba cannot be solved together with the RNA-seq environment
        # (zlib/openssl pins), so it has its own environment.
        installer = InstallHelper(
            ARRIBA_DIC['name'],
            packageHome=cls.getVar(ARRIBA_DIC['home']),
            packageVersion=ARRIBA_DIC['version']
        )

        installer.addCommand(
            f'conda create -y -n {cls.getEnvName(ARRIBA_DIC)} '
            f'-c conda-forge -c bioconda '
            f'arriba={ARRIBA_DIC["version"]} samtools={SAMTOOLS_DIC["version"]}',
            'ARRIBA_ENV_CREATED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    @classmethod
    def addPVACtoolsPackage(cls, env, default=True):
        # pVACtools brings TensorFlow/MHCflurry (~9 GB) and is kept apart from
        # the RNA-seq tools. VEP itself runs in the RNA-seq environment with the
        # Frameshift and Wildtype plugins installed by pvacseq.
        installer = InstallHelper(
            PVACTOOLS_DIC['name'],
            packageHome=cls.getVar(PVACTOOLS_DIC['home']),
            packageVersion=PVACTOOLS_DIC['version']
        )

        installer.addCommand(
            f'conda create -y -n {cls.getEnvName(PVACTOOLS_DIC)} '
            f'-c conda-forge -c bioconda '
            f'pvactools={PVACTOOLS_DIC["version"]}',
            'PVACTOOLS_ENV_CREATED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )
