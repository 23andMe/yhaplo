import logging

from yhaplo.config import Config
from yhaplo.tree import Tree
from yhaplo.utils.context_managers import logging_disabled


def test_hg_snp_idempotency():
    config = Config(suppress_output=True)
    with logging_disabled():
        tree_1 = Tree(config)
        tree_2 = Tree(config)

    assert extract_hg_snps(tree_1) == extract_hg_snps(tree_2)


def extract_hg_snps(tree):
    return [node.hg_snp for node in tree.depth_first_node_list]


def test_check_isogg_record_invalid_position(caplog):
    config = Config(suppress_output=True)
    with logging_disabled():
        tree = Tree(config)

    with caplog.at_level(logging.INFO, logger="yhaplo.tree"):
        record_is_bad, marker_is_ok_to_represent_node = tree.check_isogg_record(
            "X1",
            "R1b",
            "12a3",
            "A->G",
        )

    assert record_is_bad
    assert not marker_is_ok_to_represent_node
    assert "Invalid position: 12a3" in caplog.text
