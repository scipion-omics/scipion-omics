"""Every protocol of the plugin, grouped by omics as the protocol menu is.

The classes are re-exported here, so ``from pwomics.protocols import ProtX``
keeps working wherever the module of ProtX lives.
"""

from .protocol_base import OmicsProtocol

from .transcriptomics import (ProtImportFastq, ProtFastpFilter, ProtRNASeqAlignment,
                              ProtDownloadGenomes, ProtPicard, ProtGATK, ProtDownloadVCF,
                              ProtImportGenomes, ProtImportVCF, ProtGATKMutect2,
                              ProtCufflinks, ProtBCFToolsIsec, ProtVEP,
                              ProtDownloadVEPCache, ProtImportVEPCache,
                              ProtVEPToAminoacids, ProtPVACSeq)

from .proteomics import (ProtDownloadProteome, ProtFilterPlasmidProteins,
                         ProtTopologyFilter, ProtDownloadDEG, ProtBlastpFilter,
                         ProtClusterProteomes, ProtEggNOGMapper, ProtPrioritizeTargets)
