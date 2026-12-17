"""Protocols that work on whole proteomes, for the antimicrobial target search."""

from .protocol_download_proteome import ProtDownloadProteome
from .protocol_filter_plasmid_proteins import ProtFilterPlasmidProteins
from .protocol_topology_filter import ProtTopologyFilter
from .protocol_download_deg import ProtDownloadDEG
from .protocol_blastp_filter import ProtBlastpFilter
from .protocol_cluster_proteomes import ProtClusterProteomes
from .protocol_eggnog_mapper import ProtEggNOGMapper
from .protocol_prioritize_targets import ProtPrioritizeTargets
