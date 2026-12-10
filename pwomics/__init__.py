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
        cls._defineEmVar(TMBED_DIC['home'], cls.getEnvName(TMBED_DIC))
        cls._defineEmVar(AMRTARGETS_DIC['home'], cls.getEnvName(AMRTARGETS_DIC))
        cls._defineEmVar(DEEPTMHMM_DIC['home'], cls.getEnvName(DEEPTMHMM_DIC))
        cls._defineVar(DEEPTMHMM_PREDICTOR, '',
                       description='Folder of the academic DeepTMHMM package, holding predict.py. '
                                   'It is licensed by DTU Health Tech and must be downloaded by the '
                                   'user. Only needed to run DeepTMHMM locally: TMbed needs no licence.')
        cls._defineVar(EGGNOG_DATA_DIR,
                       os.path.join(pwem.Config.EM_ROOT, 'eggnog-data-{}'.format(EGGNOG_DB_VERSION)),
                       description='Folder holding the eggNOG database (eggnog.db, '
                                   'eggnog_proteins.dmnd, eggnog.taxa.db). About 50 GB, so it is '
                                   'downloaded on demand by the eggNOG annotation protocol.')

    @classmethod
    def defineBinaries(cls, env):
        cls.addRNASeqPackage(env)
        cls.addCufflinksPackage(env)
        cls.addArribaPackage(env)
        cls.addPVACtoolsPackage(env)
        cls.addTMbedPackage(env)
        cls.addAMRTargetsPackage(env)
        cls.addDeepTMHMMPackage(env, default=False)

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

    @classmethod
    def addTMbedPackage(cls, env, default=True):
        """TMbed: membrane topology prediction from protein language model embeddings.

        Apache-2.0 and run locally, so the antimicrobial target workflow needs no
        licensed predictor. The ProtT5-XL-U50 encoder (2.25 GB) is downloaded at
        install time, which keeps later predictions offline. pybiolib goes in the
        same environment, to run DeepTMHMM through BioLib as an alternative.
        """
        installer = InstallHelper(TMBED_DIC['name'], packageHome=cls.getVar(TMBED_DIC['home']),
                                  packageVersion=TMBED_DIC['version'])
        envName = cls.getEnvName(TMBED_DIC)

        installer.addCommand(f'conda create -y -n {envName} -c conda-forge '
                             f'python=3.10 pip', 'TMBED_ENV_CREATED')\
            .addCommand(f'{cls.getEnvActivationCommand(TMBED_DIC)} && '
                        f'pip install torch --index-url https://download.pytorch.org/whl/cpu && '
                        # transformers 4.39+ reads the ProtT5 sentencepiece tokenizer as a
                        # tiktoken one and refuses to load it, so it is pinned below that.
                        f'pip install pybiolib "transformers==4.38.2" "numpy<2" '
                        f'git+https://github.com/BernhoferM/TMbed.git@v{TMBED_DIC["version"]}',
                        'TMBED_INSTALLED')\
            .addCommand(f'{cls.getEnvActivationCommand(TMBED_DIC)} && '
                        f'tmbed download --model-dir {cls.getTMbedModelDir()}',
                        'TMBED_T5_MODEL_DOWNLOADED')\
            .addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def getTMbedModelDir(cls):
        """Folder holding the ProtT5 encoder TMbed embeds sequences with."""
        return os.path.join(cls.getVar(TMBED_DIC['home']), 'models', 't5')

    @classmethod
    def addAMRTargetsPackage(cls, env, default=True):
        """Homology search, clustering and functional annotation of candidate targets.

        One environment for the whole second half of the antimicrobial target
        workflow: BLAST+ (human non-homology and essentiality), CD-HIT
        (conservation clustering), DIAMOND and eggNOG-mapper (functional
        annotation). The eggNOG database itself is not installed here: it is
        about 50 GB and is fetched on demand.
        """
        installer = InstallHelper(AMRTARGETS_DIC['name'], packageHome=cls.getVar(AMRTARGETS_DIC['home']),
                                  packageVersion=AMRTARGETS_DIC['version'])

        installer.addCommand(
            f'conda create -y -n {cls.getEnvName(AMRTARGETS_DIC)} '
            f'-c conda-forge -c bioconda '
            f'{BLAST_DIC["name"]}={BLAST_DIC["version"]} '
            f'{CDHIT_DIC["name"]}={CDHIT_DIC["version"]} '
            f'{DIAMOND_DIC["name"]}={DIAMOND_DIC["version"]} '
            f'{EGGNOG_DIC["name"]}={EGGNOG_DIC["version"]}',
            'AMRTARGETS_ENV_CREATED'
        ).addCommand(
            # eggNOG-mapper looks for its search programs inside its own package folder,
            # not on the PATH, so the ones conda installed are linked into it.
            f'{cls.getEnvActivationCommand(AMRTARGETS_DIC)} && '
            f'EGGNOG_BIN=$(python -c "import eggnogmapper, os; '
            f'print(os.path.join(os.path.dirname(eggnogmapper.__file__), \'bin\'))") && '
            f'mkdir -p $EGGNOG_BIN && '
            f'ln -sf $CONDA_PREFIX/bin/diamond $EGGNOG_BIN/diamond && '
            f'ln -sf $CONDA_PREFIX/bin/mmseqs $EGGNOG_BIN/mmseqs',
            'AMRTARGETS_EGGNOG_PROGRAMS_LINKED'
        ).addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def addDeepTMHMMPackage(cls, env, default=False):
        """Python environment for DeepTMHMM topology prediction.

        DeepTMHMM itself is licensed and is not installed here: download it from
        DTU Health Tech and point DEEPTMHMM_PREDICTOR at its folder. The
        environment also carries pybiolib, to run DeepTMHMM on BioLib instead.
        """
        installer = InstallHelper(DEEPTMHMM_DIC['name'], packageHome=cls.getVar(DEEPTMHMM_DIC['home']),
                                  packageVersion=DEEPTMHMM_DIC['version'])
        installer.addCommand(f'conda create -y -n {cls.getEnvName(DEEPTMHMM_DIC)} python=3.10',
                             'DEEPTMHMM_ENV_CREATED')\
            .addCommand(f'{cls.getEnvActivationCommand(DEEPTMHMM_DIC)} && '
                        f'pip install -r {cls.getEnvSpecsPath("deeptmhmm")}',
                        'DEEPTMHMM_REQUIREMENTS_INSTALLED')\
            .addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def getEnvSpecsPath(cls, env):
        """ Path of the pip requirements file of an environment, inside pwomics/envs. """
        envsDir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'envs')
        return os.path.join(envsDir, '{}_env_spec.txt'.format(env)) if env else envsDir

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
