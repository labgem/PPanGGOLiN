#!/usr/bin/env python3

# default libraries
import logging
import os
import tempfile
from io import TextIOWrapper
from multiprocessing import Value
from subprocess import Popen, PIPE
from collections import defaultdict, Counter
from typing import Dict, List, Optional, Union, Generator, Tuple
from pathlib import Path
import shutil

# install libraries
from pyrodigal import GeneFinder, Sequence
from pyaragorn import RNAFinder

# local libraries
from ppanggolin.genome import Organism, Gene, RNA, Contig
from ppanggolin.utils import (
    is_compressed,
    read_compressed_or_not,
    check_tools_availability,
)

contig_counter: Value = Value("i", 0)


def init_contig_counter(value: Value):
    """Initialize the contig counter for later use"""
    global contig_counter
    contig_counter = value


def reverse_complement(seq: str):
    """reverse complement the given dna sequence

    :param seq: sequence which need to be reversed

    :return: reverse sequence
    """
    seq = seq.upper()
    complement = {
        "A": "T",
        "C": "G",
        "G": "C",
        "T": "A",
        "N": "N",
        "R": "Y",
        "Y": "R",
        "S": "S",
        "W": "W",
        "K": "M",
        "M": "K",
        "B": "V",
        "V": "B",
        "D": "H",
        "H": "D",
    }
    # see https://www.bioinformatics.org/sms/iupac.html for the code.
    rcseq = ""
    for i in reversed(seq):
        rcseq += complement[i]
    return rcseq


def launch_aragorn(
    contig_sequences: Dict[str, str], org: Organism, contig_to_length: Dict[str, int]
) -> defaultdict:
    """
    Launches Aragorn to annotate tRNAs using pyaragorn.

    :param contig_sequences: Dict containing contig sequences
    :param org: Organism which will be annotated
    :param contig_to_length: Dict mapping contig names to their lengths

    :return: Annotated genes in a list of gene objects
    """
    locustag = org.name
    rna_finder = RNAFinder(
        translation_table=11,
        trna=True,
        tmrna=False,
        linear=True,
    )

    gene_objs = defaultdict(set)
    c = 0
    for contig_name, sequence in contig_sequences.items():
        contig_length = contig_to_length[contig_name]
        genes = rna_finder.find_rna(sequence)
        for g in genes:
            start = g.begin
            stop = g.end
            if start < 1 or stop < 1:
                # In some case aragorn gives non valid coordinates. This case is just ignored.
                logging.warning(
                    f"Aragorn gives non valid coordinates for a RNA gene in contig {contig_name}: "
                    f"begin={g.begin} end={g.end} strand={g.strand}. This RNA is ignored."
                )
                continue
            if start > contig_length or stop > contig_length:
                logging.warning(
                    f"Aragorn gives non valide coordinates for a RNA gene in contig {contig_name}. "
                    f"Gene coordinates exceed contig length ({contig_length}): "
                    f"begin={g.begin} end={g.end}. This RNA is ignored."
                )
                continue
            c += 1
            gene = RNA(rna_id=locustag + "_tRNA_" + str(c).zfill(4))
            gene.fill_annotations(
                start=start,
                stop=stop,
                strand="-" if g.strand == -1 else "+",
                gene_type=g.type,
                product=f"{g.type}-{g.amino_acid}({g.anticodon})",
            )
            gene_objs[contig_name].add(gene)
    return gene_objs


def launch_prodigal(
    contig_sequences: Dict[str, str],
    org: Organism,
    code: int = 11,
    use_meta: bool = False,
) -> defaultdict:
    """
    Launches Prodigal to annotate CDS. Takes a fna file name and a locustag to give an ID to the pred genes.

    :param contig_sequences: Dict containing contig sequences for pyrodigal
    :param org: Organism which will be annotated
    :param code: Translation table (genetic code) to use.
    :param use_meta: use meta procedure in Prodigal

    :return: Annotated genes in a list of gene objects
    """
    gene_objs = defaultdict(set)
    sequences = {
        contig_name: Sequence(sequence)
        for contig_name, sequence in contig_sequences.items()
    }
    gene_finder = GeneFinder(
        meta=use_meta,  # '-p meta' if meta is true else '-p single'
        closed=True,  # -c: Closed ends. Do not allow genes to run off edges.
        mask=True,  # -m: Treat runs of N as masked sequence; don't build genes across them.
        min_gene=120,  # This is to prevent error with mmseqs translatenucs that cut too short sequences
        min_mask=9,  # Minimum length of masked sequence to trigger masking (default 50).
    )

    if not use_meta:
        gene_finder.train(
            *contig_sequences.values(), force_nonsd=False, translation_table=code
        )  # -g: Specify a translation table to use (default 11).
    gene_counter = 1

    genetic_code_count = Counter()

    for contig_name, sequence in sequences.items():

        genes = gene_finder.find_genes(sequence)
        translation_table = genes.training_info.translation_table
        genetic_code_count[translation_table] += 1

        for pred in genes:
            gene = Gene(gene_id=f"{org.name}_CDS_{str(gene_counter).zfill(4)}")
            gene.fill_annotations(
                start=pred.begin,
                stop=pred.end,
                strand="-" if pred.strand == -1 else "+",
                gene_type="CDS",
                genetic_code=translation_table,
            )
            gene_counter += 1
            gene_objs[contig_name].add(gene)

    if len(genetic_code_count) > 1:
        logging.getLogger("PPanGGOLiN").warning(
            f"Pyrodigal used multiple translation tables for genome '{org.name}' "
            f"using mode {'meta' if use_meta else 'single'}, which is unexpected. "
            f"A genome is expected to have a single genetic code. "
            f"Translation table distribution across contigs: {dict(genetic_code_count)}"
        )
    return gene_objs


def launch_infernal(
    fna_file: str, org: Organism, tmpdir: str, kingdom: str = "bacteria"
) -> defaultdict:
    """
    Launches Infernal in hmmer-only mode to annotate rRNAs.

    :param fna_file: file-like object containing the uncompressed fasta sequences
    :param org: Organism which will be annotated
    :param kingdom: Kingdom to which the prokaryota belongs to, to know which models to use for rRNA annotation.
    :param tmpdir: Path to temporary directory

    :return: Annotated genes in a list of gene objects.
    """
    locustag = org.name
    modelfile = ""
    if kingdom == "bacteria":
        modelfile = (
            os.path.dirname(os.path.realpath(__file__)) + "/rRNA_DB/rRNA_bact.cm"
        )
    elif kingdom == "archaea":
        modelfile = (
            os.path.dirname(os.path.realpath(__file__)) + "/rRNA_DB/rRNA_arch.cm"
        )

    tmp_file = tempfile.NamedTemporaryFile(mode="r", dir=tmpdir)
    cmd = [
        "cmscan",
        "--tblout",
        tmp_file.name,
        "--hmmonly",
        "--cpu",
        str(1),
        "--noali",
        modelfile,
        fna_file,
    ]
    logging.getLogger("PPanGGOLiN").debug(f"infernal command : {' '.join(cmd)}")
    if shutil.which("cmscan") is None:
        raise FileNotFoundError(
            f"Command 'cmscan' from the tool Infernal is not found. Please install it and try again."
        )

    p = Popen(cmd, stdout=open(os.devnull, "w"), stderr=PIPE)
    err = p.communicate()[1].decode().split()
    if err:
        if err[0] == "Error: ":
            raise Exception(
                f"Infernal (cmscan) failed with error:  '{' '.join(err)}'. If you never used this script,"
                f" you should press the .cm file using cmpress executable from Infernal. "
                f"You should find the file in '{os.path.dirname(os.path.realpath(__file__))}/rRNA_DB/'."
            )
        raise Exception(
            f"An error occurred with Infernal. Error is:  '{' '.join(err)}'."
        )
    # never managed to test what happens if the .cm files are compressed with a 'bad' version of infernal,
    # so if that happens you are on your own.

    gene_objs = defaultdict(set)
    c = 0
    for line in tmp_file:
        if not line.startswith("#"):
            c += 1
            line_data = line.split()
            strand = line_data[9]
            start, stop = map(
                int,
                (
                    (line_data[8], line_data[7])
                    if strand == "-"
                    else (line_data[7], line_data[8])
                ),
            )
            gene = RNA(rna_id=locustag + "_rRNA_" + str(c).zfill(4))
            gene.fill_annotations(
                start=start,
                stop=stop,
                strand=strand,
                gene_type="rRNA",
                product=" ".join(line_data[17:]),
            )
            gene_objs[line_data[2]].add(gene)
    return gene_objs


def parse_fasta(
    fna_file: Union[TextIOWrapper, list],
) -> Generator[Tuple[str, str], None, None]:
    """Yields each sequence name and sequence from a FASTA file or stream as a tuple.

    :param fna_file: Input FASTA file or list of lines as sequences.
    :yield: Tuple with contig header (without '>') and sequence.
    :raises ValueError: If the file does not contain valid FASTA format.
    """
    source_name = getattr(fna_file, "name", None)

    def validate_sequence(name: str, sequence: str):
        if not name:
            if source_name:
                raise ValueError(
                    f"Malformed FASTA header in '{source_name}': a contig name is empty. "
                    "Each FASTA header must start with '>' and contain a contig name."
                )
            raise ValueError(
                "Malformed FASTA header: a contig name is empty. "
                "Each FASTA header must start with '>' and contain a contig name."
            )

        if not sequence:
            if source_name:
                raise ValueError(
                    f"Malformed FASTA record for contig '{name}' in '{source_name}': the sequence is empty. "
                    "Each contig entry must contain at least one nucleotide or amino-acid base."
                )
            raise ValueError(
                f"Malformed FASTA record for contig '{name}': the sequence is empty. "
                "Each contig entry must contain at least one nucleotide or amino-acid base."
            )

        return name, sequence

    name = None
    sequence = ""
    saw_header = False

    for line_number, line in enumerate(fna_file, start=1):
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if name is not None:
                yield validate_sequence(name, sequence)
            raw_name = line[1:].strip()
            if not raw_name:
                if source_name:
                    raise ValueError(
                        f"Malformed FASTA header in '{source_name}' on line {line_number}: header is empty. "
                        "Each record must start with '>' followed by a contig name."
                    )
                raise ValueError(
                    f"Malformed FASTA header on line {line_number}: header is empty. "
                    "Each record must start with '>' followed by a contig name."
                )
            name = raw_name.split()[0]
            if not name:
                if source_name:
                    raise ValueError(
                        f"Malformed FASTA header in '{source_name}' on line {line_number}: the contig name is empty or blank. "
                        "Please provide a valid header such as '>contig_1'."
                    )
                raise ValueError(
                    f"Malformed FASTA header on line {line_number}: the contig name is empty or blank. "
                    "Please provide a valid header such as '>contig_1'."
                )
            saw_header = True
            sequence = ""
            continue

        if name is None and line.startswith(";"):
            # Comment lines (';') before the first header are allowed in FASTA
            continue

        if name is None:
            if source_name:
                raise ValueError(
                    f"Malformed FASTA content in '{source_name}' on line {line_number}: found sequence data before any '>' header. "
                    "FASTA records must begin with a header such as '>contig_1'."
                )
            raise ValueError(
                f"Malformed FASTA content on line {line_number}: found sequence data before any '>' header. "
                "FASTA records must begin with a header such as '>contig_1'."
            )

        sequence += line

    if name is not None:
        yield validate_sequence(name, sequence)

    if not saw_header:
        if source_name:
            raise ValueError(
                f"The file '{source_name}' does not contain any valid FASTA content. "
                "Expected at least one header line starting with '>'."
            )
        raise ValueError(
            f"The file '{source_name}' does not contain any valid FASTA content. "
            "Expected at least one header line starting with '>'."
        )


def get_contigs_from_fasta_file(
    org: Organism, fna_file: Union[TextIOWrapper, list]
) -> Dict[str, str]:
    """Processes contigs from a parsed FASTA generator and stores in a dictionary.

    :param org: Organism instance to update with contig info.
    :param fna_file: Input FASTA file or list of lines as sequences.
    :return: Dictionary with contig names as keys and sequences as values.
    """

    global contig_counter
    contigs = {}

    for contig_name, sequence in parse_fasta(fna_file):

        # Retrieve or create the contig
        try:
            contig = org.get(contig_name)
        except KeyError:
            with contig_counter.get_lock():
                contig = Contig(contig_counter.value, contig_name)
                contig_counter.value += 1
            org.add(contig)

        # Update contig information
        if contig.length is not None and contig.length != len(sequence):
            raise ValueError(
                f"Length mismatch for contig {contig_name}: expected {contig.length}, found {len(sequence)} from the fasta sequence."
            )

        contig.length = len(sequence)
        contigs[contig_name] = sequence.upper()

    return contigs


def write_tmp_fasta(contigs: dict, tmpdir: str) -> tempfile._TemporaryFileWrapper:
    """
     Writes a temporary fna formatted file and returns the file-like object. Useful in case of  compressed input file.
     The file will be deleted when close() is called.

    :param contigs: Contigs sequences of each contig
    :param tmpdir: path to temporary directory

    :return: fasta file
    """

    tmp_file = tempfile.NamedTemporaryFile(mode="w", dir=tmpdir)
    for header in contigs.keys():
        tmp_file.write(f">{header}\n")
        j = 0
        while j < len(contigs[header]):
            tmp_file.write(contigs[header][j : j + 60] + "\n")
            j += 60
    tmp_file.flush()  # force write what remains in the buffer.
    return tmp_file


def syntaxic_annotation(
    org: Organism,
    fasta_file: TextIOWrapper,
    contig_sequences: Dict[str, str],
    tmpdir: str,
    norna: bool = False,
    kingdom: str = "bacteria",
    code: int = 11,
    use_meta: bool = False,
) -> defaultdict:
    """
    Runs the different software for the syntaxic annotation.

    :param org: Organism which will be annotated
    :param fasta_file: file-like object containing the uncompressed fasta sequences
    :param contig_sequences: Dict containing contig sequences for pyrodigal
    :param tmpdir: Path to temporary directory
    :param norna: Use to avoid annotating RNA features.
    :param kingdom: Kingdom to which the prokaryota belongs to, to know which models to use for rRNA annotation.
    :param code: Translation table (genetic code) to use.
    :param use_meta: Use meta prodigal procedure

    :return: list of genes in the organism
    """

    # launching tools for syntaxic annotation
    genes = defaultdict(list)
    for contig_name, genes_from_contig in launch_prodigal(
        contig_sequences=contig_sequences, org=org, code=code, use_meta=use_meta
    ).items():
        genes[contig_name].extend(genes_from_contig)
    if not norna:
        contig_to_length = {
            contig_name: len(contig_seq)
            for contig_name, contig_seq in contig_sequences.items()
        }

        for contig_name, genes_from_contig in launch_aragorn(
            contig_sequences=contig_sequences,
            org=org,
            contig_to_length=contig_to_length,
        ).items():
            genes[contig_name].extend(genes_from_contig)
        for contig_name, genes_from_contig in launch_infernal(
            fna_file=fasta_file.name, org=org, kingdom=kingdom, tmpdir=tmpdir
        ).items():
            genes[contig_name].extend(genes_from_contig)
    fasta_file.close()  # closing either tmp file or original fasta file.
    return genes


def overlap_filter(all_genes: defaultdict, allow_overlap: bool = False) -> defaultdict:
    """
    Removes the CDS that overlap with RNA genes.

    :param all_genes: Dictionary with complete list of genes
    :param allow_overlap: Use to not remove genes overlapping with RNA features

    :return: Dictionary with genes filtered
    """

    sorted_genes = defaultdict(list)
    for key, genes in all_genes.items():
        tmp_genes = sorted(genes, key=lambda x: x.start)
        rm_genes = set()
        if not allow_overlap:
            for i, gene_i in enumerate(tmp_genes):
                if i + 1 < len(tmp_genes):
                    gene_j = tmp_genes[i + 1]
                    if (
                        gene_i.type != "CDS"
                        and gene_j.type == "CDS"
                        and gene_i.stop > gene_j.start
                    ):
                        rm_genes.add(gene_j)
                    elif (
                        gene_i.type == "CDS"
                        and gene_j.type != "CDS"
                        and gene_i.stop > gene_j.start
                    ):
                        rm_genes.add(gene_i)

        for gene in rm_genes:
            tmp_genes.remove(gene)
        cds_counter = 0
        for gene in tmp_genes:
            if gene.type == "CDS":
                gene.position = cds_counter
                cds_counter += 1
        sorted_genes[key] = tmp_genes
    return sorted_genes


def get_dna_sequence(contig_seq: str, gene: Union[Gene, RNA]) -> str:
    """Return the gene sequence

    :param contig_seq: Contig sequence
    :param gene: Gene

    :return: str
    """

    # check contig coordinate is in scope of contig seq length
    highest_position = max((stop for _, stop in gene.coordinates))
    assert highest_position <= len(
        contig_seq
    ), f"Coordinates of gene {gene} exceed length of the contig. Gene coordinates {gene.coordinates} vs contig length {len(contig_seq)}"

    # Extract gene seq
    seq = "".join([contig_seq[start - 1 : stop] for start, stop in gene.coordinates])

    # check length of extracted seq
    assert len(seq) == len(gene), (
        f"The gene sequence of {gene} extracted from the contig does not have the expected length: "
        f"extracted seq length {len(seq)}nt vs expected length based on gene coordinates ({gene.coordinates}) {len(gene)}nt "
    )

    if gene.strand == "+":
        return seq
    elif gene.strand == "-":
        return reverse_complement(seq)


def annotate_organism(
    org_name: str,
    file_name: Path,
    circular_contigs: List[str],
    tmpdir: str,
    code: int = 11,
    norna: bool = False,
    kingdom: str = "bacteria",
    allow_overlap: bool = False,
    procedure: Optional[str] = None,
) -> Organism:
    """
    Function to annotate a single organism

    :param org_name: Name of the organism / genome
    :param file_name: Path to the fasta file containing organism sequences
    :param circular_contigs: list of contigs
    :param code: Translation table (genetic code) to use.
    :param kingdom: Kingdom to which the prokaryota belongs to, to know which models to use for rRNA annotation.
    :param norna: Use to avoid annotating RNA features.
    :param tmpdir: Path to temporary directory
    :param allow_overlap: Use to not remove genes overlapping with RNA features
    :param procedure: prodigal procedure used

    :return: Complete organism object for pangenome
    """

    if not norna:
        check_tools_availability({"cmscan": " from the tool Infernal"})

    org = Organism(org_name)

    fasta_file = read_compressed_or_not(file_name)

    contig_sequences = get_contigs_from_fasta_file(org, fasta_file)
    if is_compressed(file_name):  # TODO simply copy file with shutil.copyfileobj
        fasta_file = write_tmp_fasta(contig_sequences, tmpdir)

    if procedure is None:  # prodigal procedure is not force by user
        sum_contig_len = sum(len(contig) for contig in org.contigs)
        if sum_contig_len < 20000:  # case of short sequence
            use_meta = True
            logging.getLogger("PPanGGOLiN").info(
                f"Using metagenomic mode for {org_name} (total contig length: {sum_contig_len}bp < 20kb threshold)"
            )
        else:
            use_meta = False
    else:
        use_meta = True if procedure == "meta" else False

    genes = syntaxic_annotation(
        org, fasta_file, contig_sequences, tmpdir, norna, kingdom, code, use_meta
    )
    genes = overlap_filter(genes, allow_overlap=allow_overlap)

    for contig_name, genes in genes.items():
        contig = org.get(contig_name)
        contig.is_circular = True if contig.name in circular_contigs else False
        for gene in genes:
            gene.add_sequence(get_dna_sequence(contig_sequences[contig.name], gene))
            gene.fill_parents(org, contig)
            if isinstance(gene, Gene):
                contig.add(gene)
            elif isinstance(gene, RNA):
                contig.add_rna(gene)
    return org
