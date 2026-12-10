import networkx as nx
import numpy as np
import pytest

from ppanggolin.nem.nem_input import NemInput


def nem_input(genomes: int, families: int = 10, edges_weight: float = 5.0) -> NemInput:
    return NemInput(
        np.ones((families, genomes)),
        nx.DiGraph(),
        [str(i) for i in range(families)],
        edges_weight,
    )


def test_scaled_beta_at_reference_genomes():
    assert nem_input(100).scaled_beta(2.0) == pytest.approx(2.0 * 10 / 5.0)


def test_scaled_beta_grows_with_genomes():
    assert nem_input(400).scaled_beta(2.0) == pytest.approx(
        4 * nem_input(100).scaled_beta(2.0)
    )


def test_scaled_beta_zero_stays_zero():
    assert nem_input(250).scaled_beta(0.0) == 0.0
