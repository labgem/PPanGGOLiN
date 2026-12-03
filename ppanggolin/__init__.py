from importlib.metadata import distribution
import ppanggolin.nem.rarefaction
import ppanggolin.nem.partition
import ppanggolin.graph
import ppanggolin.annotate
import ppanggolin.cluster
import ppanggolin.figures
import ppanggolin.formats
import ppanggolin.metrics
import ppanggolin.align
import ppanggolin.RGP
import ppanggolin.mod
import ppanggolin.context
import ppanggolin.workflow
import ppanggolin.projection
import ppanggolin.meta
import ppanggolin.info

SUBCOMMAND_TO_SUBPARSER = {
    "annotate": ppanggolin.annotate.subparser,
    "cluster": ppanggolin.cluster.subparser,
    "graph": ppanggolin.graph.subparser,
    "partition": ppanggolin.nem.partition.subparser,
    "rarefaction": ppanggolin.nem.rarefaction.subparser,
    "workflow": ppanggolin.workflow.workflow.subparser,
    "panrgp": ppanggolin.workflow.panRGP.subparser,
    "panmodule": ppanggolin.workflow.panModule.subparser,
    "all": ppanggolin.workflow.all.subparser,
    "draw": ppanggolin.figures.subparser,
    "write_pangenome": ppanggolin.formats.writeFlatPangenome.subparser,
    "write_genomes": ppanggolin.formats.writeFlatGenomes.subparser,
    "write_metadata": ppanggolin.formats.writeFlatMetadata.subparser,
    "fasta": ppanggolin.formats.writeSequences.subparser,
    "msa": ppanggolin.formats.writeMSA.subparser,
    "metrics": ppanggolin.metrics.metrics.subparser,
    "align": ppanggolin.align.subparser,
    "info": ppanggolin.info.subparser,
    "rgp": ppanggolin.RGP.genomicIsland.subparser,
    "spot": ppanggolin.RGP.spot.subparser,
    "module": ppanggolin.mod.subparser,
    "context": ppanggolin.context.subparser,
    "projection": ppanggolin.projection.subparser,
    "rgp_cluster": ppanggolin.RGP.rgp_cluster.subparser,
    "metadata": ppanggolin.meta.subparser,
}

# The utility command lives in its own module, so we import it only after the
# package is initialized and register it here to keep the CLI subcommand registry
# in one place. This is the canonical list consumed by build_parser().
import ppanggolin.utility

SUBCOMMAND_TO_SUBPARSER["utils"] = ppanggolin.utility.utils.subparser


version = distribution("ppanggolin").version
__version__ = version

epilog = f"""
PPanGGOLiN ({version}) is an open-source bioinformatics tool developed by the
LABGeM team, and distributed under the CeCILL Free Software License Agreement.
"""

pan_epilog = """
If you use PPanGGOLiN, please cite:
  • PPanGGOLiN: Gautreau G et al. (2020) PLOS Comput Biol 16(3): e1007732.
    → https://doi.org/10.1371/journal.pcbi.1007732
  • PPanGGOLiN V2: Arnoux J et al. (2026) JOSS 11(127): 11101.
    → https://doi.org/10.21105/joss.11101
"""

rgp_epilog = """
If you used genomic island (RGP) or spot predictions, please also cite:
  • panRGP: Bazin A et al. (2020) Bioinformatics 36(S2): i651–i658.
    → https://doi.org/10.1093/bioinformatics/btaa792
"""

mod_epilog = """
If you used module predictions, please also cite:
  • panModule: Bazin A et al. (2021) bioRxiv.
    → https://doi.org/10.1101/2021.12.06.471380
"""
