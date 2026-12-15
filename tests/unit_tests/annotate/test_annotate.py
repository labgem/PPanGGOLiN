import logging
import pytest
from pathlib import Path
from typing import List
import gb_io

from ppanggolin.genome import Contig
from ppanggolin.annotate.annotate import (
    extract_positions,
    read_anno_file,
    read_org_gbff,
    combine_contigs_metadata,
    fix_partial_gene_coordinates,
    shift_start_coordinates,
    shift_end_coordinates,
)

from ppanggolin.annotate.synta import parse_fasta


@pytest.mark.parametrize(
    "input_string, expected_positions, expected_complement, expected_partialgene_start, expected_partialgene_end",
    [
        (
            gb_io.Join(
                [
                    gb_io.Range(189, 7695),
                    gb_io.Range(7694, 12071),
                ]
            ),
            [(190, 7695), (7695, 12071)],
            False,
            False,
            False,
        ),
        (
            gb_io.Order(
                [
                    gb_io.Range(189, 7695),
                    gb_io.Range(7994, 12071),
                ]
            ),
            [(190, 7695), (7995, 12071)],
            False,
            False,
            False,
        ),
        (
            gb_io.Complement(
                gb_io.Join(
                    [
                        gb_io.Range(4359799, 4360707),
                        gb_io.Range(4360706, 4360962),
                        gb_io.Range(0, 100),
                    ]
                )
            ),
            [(4359800, 4360707), (4360707, 4360962), (1, 100)],
            True,
            False,
            False,
        ),
        (
            gb_io.Complement(
                gb_io.Join(
                    [
                        gb_io.Range(4359799, 4360707),
                        gb_io.Range(4360706, 4360962),
                        gb_io.Range(0, 100),
                    ]
                )
            ),
            [(4359800, 4360707), (4360707, 4360962), (1, 100)],
            True,
            False,
            False,
        ),
        (
            gb_io.Join(
                [
                    gb_io.Range(6835404, 6835731),
                    gb_io.Range(0, 1218),
                ]
            ),
            [(6835405, 6835731), (1, 1218)],
            False,
            False,
            False,
        ),
        (
            gb_io.Join(
                [
                    gb_io.Range(1375483, 1375555),
                    gb_io.Range(1375556, 1376579),
                ]
            ),
            [(1375484, 1375555), (1375557, 1376579)],
            False,
            False,
            False,
        ),
        (
            gb_io.Complement(gb_io.Range(6815491, 6816265)),
            [(6815492, 6816265)],
            True,
            False,
            False,
        ),
        (gb_io.Range(6811500, 6812109), [(6811501, 6812109)], False, False, False),
        (
            gb_io.Complement(gb_io.Range(6792572, 6795461, after=True)),
            [(6792573, 6795461)],
            True,
            False,
            True,
        ),
        (
            gb_io.Complement(gb_io.Range(6792572, 6795461, before=True)),
            [(6792573, 6795461)],
            True,
            True,
            False,
        ),
        (
            gb_io.Complement(gb_io.Range(6792572, 6795461, before=True, after=True)),
            [(6792573, 6795461)],
            True,
            True,
            True,
        ),
        (
            gb_io.Join([gb_io.Range(1038312, 1038313), gb_io.Range(0, 1016)]),
            [(1038313, 1038313), (1, 1016)],
            False,
            False,
            False,
        ),
        (gb_io.Range(1038312, 1038313), [(1038313, 1038313)], False, False, False),
    ],
)
def test_extract_positions(
    input_string,
    expected_positions,
    expected_complement,
    expected_partialgene_start,
    expected_partialgene_end,
):
    positions, is_complement, has_partial_start, has_partial_end = extract_positions(
        input_string
    )
    assert positions == expected_positions
    assert is_complement == expected_complement
    assert has_partial_start == expected_partialgene_start
    assert has_partial_end == expected_partialgene_end


def test_extract_positions_with_wrong_positions_format():
    with pytest.raises(ValueError):
        extract_positions("join(1038313..1016")  # string instead of object
    with pytest.raises(ValueError):
        extract_positions(None)  # None instead of object
    with pytest.raises(ValueError):
        extract_positions([1, 4])  # list instead of object


@pytest.fixture
def genome_data():
    """
    Fixture providing common data for the tests.
    """
    script_path = Path(__file__).resolve()
    ppanggolin_main_dir = script_path.parent.parent.parent.parent

    genome_path = (
        ppanggolin_main_dir
        / "testingDataset/GBFF/GCF_000026905.1_ASM2690v1_genomic.gbff.gz"
    )
    circular_contigs = []
    genome_name = "GCF_000026905"
    return genome_name, genome_path, circular_contigs


@pytest.fixture
def genome_data_with_joined_genes():
    """
    Fixture providing gbff file with joined genes
    """
    script_path = Path(__file__).resolve()
    ppanggolin_main_dir = script_path.parent.parent.parent.parent

    genome_path = (
        ppanggolin_main_dir
        / "testingDataset/GBFF/GCF_002776845.1_ASM277684v1_genomic.gbff.gz"
    )
    circular_contigs = []
    genome_name = "GCF_002776845"
    return genome_name, genome_path, circular_contigs


def test_read_anno_file(genome_data):
    """
    Test reading annotation file without considering pseudogenes.
    """
    genome_name, genome_path, circular_contigs = genome_data
    use_pseudogene = False

    genome, has_sequence = read_anno_file(
        genome_name, genome_path, circular_contigs, use_pseudogene
    )

    assert has_sequence is True
    assert genome.name == genome_name
    assert genome.number_of_genes() == 905
    assert genome.number_of_contigs == 1


def test_read_anno_file_with_pseudo_enable(genome_data):
    """
    Test reading annotation file considering pseudogenes.
    """
    genome_name, genome_path, circular_contigs = genome_data
    use_pseudogene = True

    genome, has_sequence = read_anno_file(
        genome_name, genome_path, circular_contigs, use_pseudogene
    )

    assert has_sequence is True
    assert genome.name == genome_name
    assert genome.number_of_genes() == 928
    assert genome.number_of_contigs == 1


def test_with_joined_genes(genome_data_with_joined_genes):
    genome_name, genome_path, circular_contigs = genome_data_with_joined_genes
    use_pseudogene = True
    genome, _ = read_anno_file(
        genome_name, genome_path, circular_contigs, use_pseudogene
    )

    # this genome has 2 genes that are joined.
    assert genome.number_of_genes() == 917


def test_read_org_gbff(genome_data_with_joined_genes):
    genome_name, genome_path, circular_contigs = genome_data_with_joined_genes
    genome, _ = read_org_gbff(
        genome_name, genome_path, circular_contigs, use_pseudogenes=True
    )

    # this genome has 2 genes that are joined.
    assert genome.number_of_genes() == 917


# ---------------------------------------------------------------------------
# read_org_gbff on small synthetic GenBank files
#
# Each test writes a minimal GBFF record to a temporary file so that a single
# parsing behaviour (transl_except, pseudogenes, partial genes, metadata...)
# can be checked in isolation.
# ---------------------------------------------------------------------------

# 120 bp sequence. CDS used in tests are made of full codons starting with ATG.
SEQUENCE = (
    "ATGAAACCCGGGTTTTAA"  # 1-18   : CDS ATG AAA CCC GGG TTT TAA
    "CCCCCCCCCCCC"  # 19-30
    "ATGTGAAAATAA"  # 31-42  : CDS with an internal TGA (selenocysteine)
    "GGGGGGGGGGGGGGGGGG"  # 43-60
    "TTATTTCCCGGGAAACAT"  # 61-78  : reverse complement of the first CDS
    "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"  # 79-120
)
assert len(SEQUENCE) == 120


def format_feature(kind: str, location: str, qualifiers: List[str]) -> str:
    lines = [f"     {kind:<16}{location}"]
    lines += [f"{'':21}/{qualifier}" for qualifier in qualifiers]
    return "\n".join(lines)


def format_origin(sequence: str) -> str:
    lines = ["ORIGIN"]
    for i in range(0, len(sequence), 60):
        chunk = sequence[i : i + 60].lower()
        blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9} {blocks}")
    lines.append("//")
    return "\n".join(lines)


def make_gbff(
    features: List[str],
    name: str = "CONTIG1",
    version: str = "CONTIG1.1",
    topology: str = "linear",
    source_qualifiers: List[str] = None,
    sequence: str = SEQUENCE,
) -> str:
    source_qualifiers = (
        source_qualifiers
        if source_qualifiers is not None
        else ['organism="Test organism"', 'strain="T1"']
    )
    header = "\n".join(
        [
            f"LOCUS       {name:<16}{len(sequence):>12} bp    DNA     {topology:<8} BCT 01-JAN-2024",
            "DEFINITION  Synthetic test record.",
            f"ACCESSION   {name}",
            f"VERSION     {version}" if version else f"VERSION     {name}",
            "FEATURES             Location/Qualifiers",
        ]
    )
    if not version:
        header = header.replace(f"VERSION     {name}\n", "")
    body = [format_feature("source", f"1..{len(sequence)}", source_qualifiers)]
    body += features
    return "\n".join([header, *body, format_origin(sequence)]) + "\n"


@pytest.fixture
def write_gbff(tmp_path: Path):
    def _write(content: str, file_name: str = "genome.gbff") -> Path:
        path = tmp_path / file_name
        path.write_text(content)
        return path

    return _write


CDS_PLAIN = format_feature(
    "CDS",
    "1..18",
    ['locus_tag="GENE_0001"', 'product="plain protein"', 'protein_id="PROT_1.1"'],
)

CDS_TRANSL_EXCEPT = format_feature(
    "CDS",
    "31..42",
    [
        'locus_tag="GENE_SEC"',
        "transl_except=(pos:34..36,aa:Sec)",
        'product="selenoprotein"',
    ],
)

CDS_PSEUDO = format_feature(
    "CDS",
    "43..60",
    ['locus_tag="GENE_PSEUDO"', "pseudo", 'product="pseudo protein"'],
)


def genes_by_locus_tag(genome):
    return {gene.local_identifier: gene for gene in genome.genes}


# ---------------------------------------------------------------------------
# transl_except
# ---------------------------------------------------------------------------


def test_transl_except_is_logged_and_gene_kept(write_gbff, caplog):
    """
    A CDS with a transl_except qualifier must not crash the parsing, must be
    reported in the log with its locus_tag and transl_except value, and must
    still be added to the genome.
    """
    gbff = write_gbff(make_gbff([CDS_PLAIN, CDS_TRANSL_EXCEPT]))

    with caplog.at_level(logging.INFO, logger="PPanGGOLiN"):
        genome, has_sequence = read_org_gbff("genome", gbff, [])

    assert has_sequence is True
    genes = genes_by_locus_tag(genome)
    assert set(genes) == {"GENE_0001", "GENE_SEC"}

    sec_gene = genes["GENE_SEC"]
    assert (sec_gene.start, sec_gene.stop) == (31, 42)
    assert sec_gene.dna == "ATGTGAAAATAA"

    transl_except_logs = [
        record.getMessage()
        for record in caplog.records
        if "transl_except" in record.getMessage()
    ]
    assert len(transl_except_logs) == 1
    assert "GENE_SEC" in transl_except_logs[0]
    assert "(pos:34..36,aa:Sec)" in transl_except_logs[0]
    assert str(gbff) in transl_except_logs[0]


def test_transl_except_not_logged_when_using_pseudogenes(write_gbff, caplog):
    """
    With use_pseudogenes=True the transl_except branch is skipped: no log, and
    the gene is still kept.
    """
    gbff = write_gbff(make_gbff([CDS_TRANSL_EXCEPT]))

    with caplog.at_level(logging.INFO, logger="PPanGGOLiN"):
        genome, _ = read_org_gbff("genome", gbff, [], use_pseudogenes=True)

    assert set(genes_by_locus_tag(genome)) == {"GENE_SEC"}
    assert not any("transl_except" in record.getMessage() for record in caplog.records)


def test_transl_except_without_locus_tag(write_gbff, caplog):
    """
    A transl_except CDS without locus_tag must not crash the logging
    (missing qualifiers default to an empty string).
    """
    cds = format_feature(
        "CDS",
        "31..42",
        ["transl_except=(pos:34..36,aa:Sec)", 'protein_id="PROT_SEC.1"'],
    )
    gbff = write_gbff(make_gbff([cds]))

    with caplog.at_level(logging.INFO, logger="PPanGGOLiN"):
        genome, _ = read_org_gbff("genome", gbff, [])

    # create_gene falls back on protein_id when locus_tag is missing.
    assert set(genes_by_locus_tag(genome)) == {"PROT_SEC.1"}
    assert any("transl_except" in record.getMessage() for record in caplog.records)


# ---------------------------------------------------------------------------
# pseudogenes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "use_pseudogenes, expected_genes",
    [
        (False, {"GENE_0001"}),
        (True, {"GENE_0001", "GENE_PSEUDO"}),
    ],
)
def test_pseudogenes(write_gbff, use_pseudogenes, expected_genes):
    gbff = write_gbff(make_gbff([CDS_PLAIN, CDS_PSEUDO]))

    genome, _ = read_org_gbff("genome", gbff, [], use_pseudogenes=use_pseudogenes)

    assert set(genes_by_locus_tag(genome)) == expected_genes


# ---------------------------------------------------------------------------
# gene annotations
# ---------------------------------------------------------------------------


def test_cds_annotations(write_gbff):
    cds = format_feature(
        "CDS",
        "1..18",
        [
            'locus_tag="GENE_0001"',
            'gene="abcD"',
            'product="a protein with a long\n' + " " * 21 + 'product name"',
            'protein_id="PROT_1.1"',
            "transl_table=4",
        ],
    )
    gbff = write_gbff(make_gbff([cds]))

    genome, _ = read_org_gbff("genome", gbff, [])

    gene = genes_by_locus_tag(genome)["GENE_0001"]
    assert gene.name == "abcD"
    assert "\n" not in gene.product
    assert gene.genetic_code == 4
    assert gene.strand == "+"
    assert gene.coordinates == [(1, 18)]
    assert gene.dna == "ATGAAACCCGGGTTTTAA"
    assert gene.position == 0


def test_cds_without_transl_table_has_unspecified_genetic_code(write_gbff):
    gbff = write_gbff(make_gbff([CDS_PLAIN]))

    genome, _ = read_org_gbff("genome", gbff, [])

    assert genes_by_locus_tag(genome)["GENE_0001"].genetic_code == 0


def test_complement_cds(write_gbff):
    cds = format_feature("CDS", "complement(61..78)", ['locus_tag="GENE_REV"'])
    gbff = write_gbff(make_gbff([cds]))

    genome, _ = read_org_gbff("genome", gbff, [])

    gene = genes_by_locus_tag(genome)["GENE_REV"]
    assert gene.strand == "-"
    assert (gene.start, gene.stop) == (61, 78)
    assert gene.dna == "ATGTTTCCCGGGAAATAA"


def test_non_ascii_product_and_gene_name_are_replaced(write_gbff, caplog):
    cds = format_feature(
        "CDS",
        "1..18",
        ['locus_tag="GENE_0001"', 'gene="abcΔ"', 'product="protéine"'],
    )
    gbff = write_gbff(make_gbff([cds]))

    with caplog.at_level(logging.WARNING, logger="PPanGGOLiN"):
        genome, _ = read_org_gbff("genome", gbff, [])

    gene = genes_by_locus_tag(genome)["GENE_0001"]
    assert gene.product == "prot_ine"
    assert gene.name == "abc_"
    assert sum("non-ASCII" in record.getMessage() for record in caplog.records) == 2


# ---------------------------------------------------------------------------
# partial genes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "location, codon_start, expected_coordinates",
    [
        # partial start, frame 2: first base is dropped, then end trimmed to a multiple of 3
        ("<1..18", "codon_start=2", [(2, 16)]),
        # partial end without codon_start: end trimmed to a multiple of 3
        ("1..>17", None, [(1, 15)]),
        # complement partial start (at the right end) with codon_start=3:
        # 2 bases dropped at the right end, then left start trimmed to a multiple of 3
        ("complement(61..>78)", "codon_start=3", [(62, 76)]),
    ],
)
def test_partial_cds_coordinates_are_fixed(
    write_gbff, location, codon_start, expected_coordinates
):
    qualifiers = ['locus_tag="GENE_PARTIAL"']
    if codon_start:
        qualifiers.append(codon_start)
    gbff = write_gbff(make_gbff([format_feature("CDS", location, qualifiers)]))

    genome, _ = read_org_gbff("genome", gbff, [])

    gene = genes_by_locus_tag(genome)["GENE_PARTIAL"]
    assert gene.coordinates == expected_coordinates
    assert len(gene.dna) % 3 == 0


# ---------------------------------------------------------------------------
# feature kinds
# ---------------------------------------------------------------------------


def test_rna_genes_and_ignored_features(write_gbff):
    features = [
        format_feature("gene", "1..18", ['locus_tag="GENE_0001"']),
        CDS_PLAIN,
        format_feature("tRNA", "43..60", ['locus_tag="TRNA_1"', 'product="tRNA-Gly"']),
        format_feature("rRNA", "79..120", ['locus_tag="RRNA_1"', 'product="16S"']),
        format_feature("misc_feature", "19..30", ['note="something"']),
    ]
    gbff = write_gbff(make_gbff(features))

    genome, _ = read_org_gbff("genome", gbff, [])

    assert genome.number_of_genes() == 1
    assert genome.number_of_rnas() == 2
    # RNA objects do not store the locus_tag, so they are identified by product.
    rna_types = {rna.product: rna.type for rna in genome.rna_genes}
    assert rna_types == {"tRNA-Gly": "tRNA", "16S": "rRNA"}


# ---------------------------------------------------------------------------
# contigs
# ---------------------------------------------------------------------------


def test_contig_name_length_and_topology(write_gbff):
    gbff = write_gbff(make_gbff([CDS_PLAIN], topology="circular"))

    genome, _ = read_org_gbff("genome", gbff, [])

    (contig,) = genome.contigs
    assert contig.name == "CONTIG1.1"
    assert contig.length == 120
    assert contig.is_circular is True


@pytest.mark.parametrize(
    "circular_contigs, expected", [([], False), (["CONTIG1.1"], True)]
)
def test_circular_contigs_from_argument(write_gbff, circular_contigs, expected):
    gbff = write_gbff(make_gbff([CDS_PLAIN], topology="linear"))

    genome, _ = read_org_gbff("genome", gbff, circular_contigs)

    (contig,) = genome.contigs
    assert contig.is_circular is expected


def test_multiple_records(write_gbff):
    content = make_gbff([CDS_PLAIN]) + make_gbff(
        [CDS_TRANSL_EXCEPT], name="CONTIG2", version="CONTIG2.1"
    )
    gbff = write_gbff(content)

    genome, _ = read_org_gbff("genome", gbff, [])

    assert {contig.name for contig in genome.contigs} == {"CONTIG1.1", "CONTIG2.1"}
    assert genome.number_of_genes() == 2


# ---------------------------------------------------------------------------
# metadata
# ---------------------------------------------------------------------------


def test_source_metadata_and_db_xref(write_gbff):
    gbff = write_gbff(
        make_gbff(
            [CDS_PLAIN],
            source_qualifiers=[
                'organism="Test organism"',
                'strain="T1"',
                'db_xref="taxon:1234"',
            ],
        )
    )

    genome, _ = read_org_gbff("genome", gbff, [])

    (metadata,) = genome.get_metadata_by_source("annotation_file").values()
    assert metadata.organism == "Test organism"
    assert metadata.strain == "T1"
    assert metadata.db_xref_taxon == "1234"


def test_malformed_source_db_xref_is_warned_and_ignored(write_gbff, caplog):
    gbff = write_gbff(
        make_gbff(
            [CDS_PLAIN],
            source_qualifiers=['organism="Test organism"', 'db_xref="no_colon"'],
        )
    )

    with caplog.at_level(logging.WARNING, logger="PPanGGOLiN"):
        genome, _ = read_org_gbff("genome", gbff, [])

    (metadata,) = genome.get_metadata_by_source("annotation_file").values()
    assert metadata.organism == "Test organism"
    assert not any(field.startswith("db_xref") for field in metadata.fields)
    assert any("db_xref" in record.getMessage() for record in caplog.records)


def test_combine_contigs_metadata():
    contig1, contig2, contig3 = (
        Contig(1, "contig1"),
        Contig(2, "contig2"),
        Contig(3, "contig3"),
    )
    contig_to_metadata = {
        contig1: {"sp": "spA", "strain": "123", "contig_feat": "ABC"},
        contig2: {"sp": "spA", "strain": "123", "contig_feat": "XYZ"},
        contig3: {"sp": "spA", "strain": "123"},
    }

    genome_metadata, contig_metadata = combine_contigs_metadata(contig_to_metadata)

    assert genome_metadata == {"sp": "spA", "strain": "123"}
    assert contig_metadata == {
        contig1: {"contig_feat": "ABC"},
        contig2: {"contig_feat": "XYZ"},
    }


@pytest.mark.parametrize(
    "coordinates, is_complement, start_shift, expected",
    [
        # Case 1: No partial start or end, expect no change in non-complement strand
        # Coordinates are already correct, no need to modify anything.
        ([(11, 40)], False, 0, [(11, 40)]),
        # Case 2: Partial start, no partial end (Non-complement)
        # A shift of 1 is added to the start coordinate.
        ([(10, 40)], False, 1, [(11, 40)]),  # start_shift of 1 added to start
        # Case 2: Partial start, no partial end (Non-complement)
        # A shift of 2 is added to the start coordinate.
        ([(2, 33)], False, 2, [(4, 33)]),  # start_shift of 2 added to start
        # Case 3: No partial start, partial end (Non-complement)
        # Adjust last coordinate to make gene length a multiple of 3.
        ([(11, 41)], False, 0, [(11, 40)]),  # last end adjusted to be a multiple of 3
        # Case 3: No partial start, partial end (Non-complement)
        # Gene length is already a multiple of 3, so no changes needed.
        (
            [(11, 40)],
            False,
            0,
            [(11, 40)],
        ),  # gene length already a multiple of 3 so no change is made
        # Case 4: Partial start and end (Non-complement)
        # Both start and end need adjustment: add shift to start and adjust end to make gene length a multiple of 3.
        (
            [(10, 41)],
            False,
            1,
            [(11, 40)],
        ),  # start_shift added to start, and length adjusted
        # Case 5: Partial start and no partial end on complement strand
        # Adjust start since we are on the complement strand.
        ([(9, 40)], True, 0, [(11, 40)]),  # length adjusted
        # Case 5: No partial start but partial end on complement strand
        # Shift removed from the last end on the complement strand.
        ([(9, 40)], True, 2, [(9, 38)]),  # start_shift removed
        # Case 5: Partial start and end on complement strand
        # Adjust both start and end since we are on the complement strand, ensuring gene length is a multiple of 3.
        ([(8, 40)], True, 2, [(9, 38)]),  # start_shift removed and length adjusted
        # Case 5: Joined coordinates without partial start or end
        # Nothing to adjust as the gene is properly framed.
        ([(1, 9), (7, 12)], False, 0, [(1, 9), (7, 12)]),  # nothing to do
        # Case 5: Joined coordinates with partial start
        # Adjust the first start coordinate by the shift.
        ([(3, 9), (7, 12)], False, 1, [(4, 9), (7, 12)]),  # adjust start
        # Case 5: Joined coordinates with partial end
        # Adjust the last end to ensure the gene length is a multiple of 3.
        ([(3, 9), (7, 12)], False, 0, [(3, 9), (7, 11)]),  # adjust end
        # Case 5: Joined coordinates with partial start and partial end
        # Adjust both start and end for correct gene length and frame shift.
        ([(3, 9), (7, 12)], False, 2, [(5, 9), (7, 10)]),  # adjust start and end
        # Case 5: Joined coordinates with partial start and end on complement strand
        # Adjust both start and end on the complement strand.
        (
            [(4, 9), (7, 12)],
            True,
            2,
            [(5, 9), (7, 10)],
        ),  # adjust start and end in complement mode
        # Real tricky case from GCF_000623275.1
        ([(4681814, 4682911), (1, 1)], False, 0, [(4681814, 4682911)]),
        # ajust the end by removing one nt. In this case that remove the second part of the coordinates
        # Tricky case inspired by last case
        ([(30, 60), (1, 1)], False, 0, [(30, 59)]),
        # ajust the end by removing two nt. In this case that remove the second part of the coordinates and one nt in the first part
        # Tricky case inspired by last case
        ([(60, 60), (1, 9)], False, 1, [(1, 9)]),
        # ajust the end by removing one nt. In this case that remove the second part of the coordinates
        # Tricky case inspired by last case
        ([(60, 60), (1, 10)], False, 2, [(2, 10)]),
        # ajust the end by removing one nt. In this case that remove the second part of the coordinates
        # Very tricky case inspired by last case
        ([(59, 60), (60, 60), (1, 9)], False, 3, [(1, 9)]),
        # ajust the end by removing one nt. In this case that remove the second part of the coordinates
        # Very tricky case inspired by last case
        ([(60, 61), (1, 8)], True, 3, [(61, 61), (1, 5)]),  #
    ],
)
def test_fix_partial_gene_coordinates(
    coordinates, is_complement, start_shift, expected
):
    result = fix_partial_gene_coordinates(coordinates, is_complement, start_shift)
    assert result == expected


def test_fix_partial_gene_coordinates_with_wrong_coordinates():
    with pytest.raises(ValueError):
        fix_partial_gene_coordinates(
            coordinates=[(1, 1)], is_complement=False, start_shift=0
        )  # gene is too small, the length adjustement at the end lead to no gene

    with pytest.raises(ValueError):
        fix_partial_gene_coordinates(
            [(1, 1)], False, 1
        )  # gene is too small, the length adjustement at the start lead to no gene

    with pytest.raises(ValueError):
        fix_partial_gene_coordinates(
            [(60, 60), (1, 1)], False, 1
        )  # gene is too small, the length adjustement at the start and at the end lead to no gene

    with pytest.raises(ValueError):
        fix_partial_gene_coordinates([], False, 1)  # chevron in inner position


@pytest.mark.parametrize(
    "coordinates, shift, expected",
    [
        ([(11, 40)], 0, [(11, 40)]),
        ([(1, 2)], 1, [(2, 2)]),
        ([(1, 1), (1, 4)], 1, [(1, 4)]),
        ([(1, 1), (1, 1), (1, 4)], 2, [(1, 4)]),
        ([(1, 1), (1, 2), (1, 4)], 2, [(2, 2), (1, 4)]),
    ],
)
def test_shift_start_coordinates(coordinates, shift, expected):
    result = shift_start_coordinates(coordinates, shift)
    assert result == expected


@pytest.mark.parametrize(
    "coordinates, shift, expected",
    [
        ([(11, 40)], 0, [(11, 40)]),
        ([(1, 2)], 1, [(1, 1)]),
        ([(1, 1), (1, 4)], 1, [(1, 1), (1, 3)]),
        ([(1, 4), (4, 4), (4, 4)], 2, [(1, 4)]),
        ([(18, 18), (1, 4)], 4, [(18, 18)]),
    ],
)
def test_shift_end_coordinates(coordinates, shift, expected):
    result = shift_end_coordinates(coordinates, shift)
    assert result == expected


def test_parse_fasta_valid():
    fasta_data = ">seq1\nATGC\n>seq2\nGCTA"

    result = list(parse_fasta(fasta_data.split("\n")))

    assert result == [("seq1", "ATGC"), ("seq2", "GCTA")]


def test_parse_fasta_empty_sequence():
    fasta_data = ">seq1\n>seq2\nGCTA"
    with pytest.raises(
        ValueError, match="Malformed FASTA record for contig 'seq1'|empty sequence"
    ):
        list(parse_fasta(fasta_data.split("\n")))


def test_parse_fasta_no_header():
    fasta_data = "seq1\nATGC\nseq2\nGCTA".split("\n")
    with pytest.raises(
        ValueError, match="Malformed FASTA content|header line starting with '>'"
    ):
        list(parse_fasta(fasta_data))


def test_parse_fasta_empty_header_name():
    fasta_data = ">\nATGC\n".split("\n")
    with pytest.raises(
        ValueError, match="Malformed FASTA header|contains no contig name"
    ):
        list(parse_fasta(fasta_data))


def test_parse_fasta_includes_source_path_in_error(tmp_path: Path):
    fasta_path = tmp_path / "bad_contigs.fa"
    fasta_path.write_text(">seq1\n>seq2\nGCTA\n", encoding="utf-8")

    with open(fasta_path, "r", encoding="utf-8") as handle:
        with pytest.raises(ValueError, match=str(fasta_path)):
            list(parse_fasta(handle))


GBFF_WITH_DBXREFS_AND_RNA = """\
LOCUS       CONTIG1                   60 bp    DNA     linear   BCT 01-JAN-2024
DEFINITION  Synthetic test record.
ACCESSION   CONTIG1
VERSION     CONTIG1.1
FEATURES             Location/Qualifiers
     source          1..60
                     /organism="Test organism"
     CDS             1..9
                     /locus_tag="LT_MAGE_FIRST"
                     /db_xref="MaGe:111"
                     /db_xref="UniProtKB/TrEMBL:P11111"
     CDS             10..18
                     /locus_tag="LT_MAGE_LAST"
                     /db_xref="UniProtKB/TrEMBL:P22222"
                     /db_xref="MaGe:222"
     CDS             19..27
                     /locus_tag="LT_SEED_FIRST"
                     /db_xref="SEED:fig|333.peg.1"
                     /db_xref="InterPro:IPR000001"
     CDS             28..36
                     /locus_tag="LT_OTHER_XREFS"
                     /db_xref="UniProtKB/TrEMBL:P44444"
                     /db_xref="InterPro:IPR000002"
     tRNA            37..48
                     /locus_tag="LT_TRNA"
                     /product="tRNA-Gly"
     rRNA            49..60
                     /locus_tag="LT_RRNA"
                     /product="16S ribosomal RNA"
ORIGIN
        1 atgaaataaa tgaaataaat gaaataaatg aaataaaaaa aaaaaaaaaa aaaaaaaaaa
//
"""


@pytest.fixture
def gbff_with_dbxrefs_and_rna(tmp_path: Path) -> Path:
    gbff_path = tmp_path / "genome.gbff"
    gbff_path.write_text(GBFF_WITH_DBXREFS_AND_RNA)
    return gbff_path


def test_read_org_gbff_uses_mage_and_seed_ids_whatever_the_db_xref_order(
    gbff_with_dbxrefs_and_rna,
):
    """
    MaGe and SEED db_xref replace the locus_tag as gene identifier (the locus_tag
    becomes the gene name), even when they are not the last db_xref of the feature.
    """
    genome, _ = read_org_gbff("genome", gbff_with_dbxrefs_and_rna, [])

    id_to_name = {gene.local_identifier: gene.name for gene in genome.genes}

    assert id_to_name == {
        "111": "LT_MAGE_FIRST",
        "222": "LT_MAGE_LAST",
        "fig|333.peg.1": "LT_SEED_FIRST",
        "LT_OTHER_XREFS": "",
    }


def test_read_org_gbff_rna_keep_locus_tag(gbff_with_dbxrefs_and_rna):
    genome, _ = read_org_gbff("genome", gbff_with_dbxrefs_and_rna, [])

    rna_ids = {rna.local_identifier: rna.type for rna in genome.rna_genes}

    assert rna_ids == {"LT_TRNA": "tRNA", "LT_RRNA": "rRNA"}
