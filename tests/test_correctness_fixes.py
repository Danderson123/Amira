import inspect
import os
import tempfile
import unittest

from amira.__main__ import parse_fastq
from amira.construct_graph import GeneMerGraph
from amira.graph_utils import merge_graphs
from amira.path_finding_utils import generate_contexts
from amira.result_utils import write_allele_fastq, write_fastqs_for_genes


class FakeMinHash:
    def __init__(self, hashes):
        self.hashes = hashes


class TestGenePositionsAfterCorrection(unittest.TestCase):
    def setUp(self):
        self.graph = GeneMerGraph({}, 3)
        self.positions = [(0, 10), (10, 20), (20, 30), (30, 40)]

    def test_substitution_does_not_shift_later_positions(self):
        # b -> X
        alignment = [("+a", "+a"), ("+X", "+b"), ("+c", "+c"), ("+d", "+d")]
        actual = self.graph.get_new_gene_position_core(alignment, self.positions)
        self.assertEqual(actual, [(0, 10), (None, None), (20, 30), (30, 40)])

    def test_deletion_skips_the_deleted_position(self):
        alignment = [("+a", "+a"), ("*", "+b"), ("+c", "+c"), ("+d", "+d")]
        actual = self.graph.get_new_gene_position_core(alignment, self.positions)
        self.assertEqual(actual, [(0, 10), (20, 30), (30, 40)])

    def test_insertion_does_not_consume_a_position(self):
        alignment = [("+a", "+a"), ("+b", "+b"), ("+X", "*"), ("+c", "+c"), ("+d", "+d")]
        actual = self.graph.get_new_gene_position_core(alignment, self.positions)
        self.assertEqual(actual, [(0, 10), (10, 20), (None, None), (20, 30), (30, 40)])


class TestFullPathContexts(unittest.TestCase):
    def test_contexts_do_not_depend_on_read_order(self):
        reads = {"r1": [9, 1, 2, 3, 8], "r2": [7, 3, 2, 1, 6]}
        results = []
        for order in (["r1", "r2"], ["r2", "r1"]):
            block_reads = {r: ([1, 2, 3] if r == "r1" else [3, 2, 1]) for r in order}
            contexts = generate_contexts(block_reads, {(1, 2, 3): False}, reads)
            results.append(contexts[(1, 2, 3)])
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[0]["upstream"], {(), (6,), (9,)})
        self.assertEqual(results[0]["downstream"], {(), (7,), (8,)})


class TestEmptyAlleleClusters(unittest.TestCase):
    def test_split_into_subpaths_drops_alleles_without_reads(self):
        # the path occurs twice on the read so no read supports it uniquely
        genes = ["+a", "+g", "+b", "+a", "+g", "+b"]
        positions = [(i * 10, i * 10 + 10) for i in range(len(genes))]
        graph = GeneMerGraph({"r1": genes}, 3, {"r1": positions})
        clusters, path_reads = graph.split_into_subpaths(
            "g", {("+a", "+g", "+b"): 1}, {("+a", "+g", "+b"): [1]}, {}, 10
        )
        self.assertEqual(clusters, {})

    def test_assign_final_alleles_skips_empty_alleles(self):
        graph = GeneMerGraph({}, 3)
        clustered_reads = {}
        graph.assign_final_alleles_to_components({"g_1": []}, clustered_reads, {}, "g")
        self.assertEqual(clustered_reads, {})

    def test_write_fastqs_for_genes_skips_empty_alleles(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.mkdir(os.path.join(tmp, "AMR_allele_fastqs"))
            longest, clusters, mapping, files = write_fastqs_for_genes(
                {1: {"g": {"g_1": []}}}, 10, {}, tmp
            )
        self.assertEqual((longest, clusters, mapping, files), ([], {}, {}, []))


class TestCorrectionOperations(unittest.TestCase):
    def test_paths_without_minimizers_are_not_compared(self):
        graph = GeneMerGraph({}, 3)
        paths = [([(1, 1)], 5), ([(2, 1)], 3)]
        path_minimizers = {(1,): [FakeMinHash(set())], (2,): [FakeMinHash(set())]}
        operations = set()
        graph.define_correction_operations(paths, [], {}, operations, path_minimizers, {}, 0.8)
        self.assertEqual(operations, set())


class TestMergeGraphs(unittest.TestCase):
    def test_edge_coverage_matches_a_single_graph(self):
        genes = ["+a", "+b", "+c", "+d"]
        batch_one = {"r1": genes, "r2": genes}
        batch_two = {"r3": genes}
        merged = merge_graphs([GeneMerGraph(batch_one, 3), GeneMerGraph(batch_two, 3)])
        single = GeneMerGraph({**batch_one, **batch_two}, 3)
        merged_cov = {h: e.get_edge_coverage() for h, e in merged.get_edges().items()}
        single_cov = {h: e.get_edge_coverage() for h, e in single.get_edges().items()}
        self.assertEqual(merged_cov, single_cov)


class TestWriteAlleleFastq(unittest.TestCase):
    def test_last_base_of_the_read_is_kept(self):
        sequence = "ACGT" * 10
        fastq = {"r": {"sequence": sequence, "quality": "I" * len(sequence)}}
        with tempfile.TemporaryDirectory() as tmp:
            os.mkdir(os.path.join(tmp, "AMR_allele_fastqs"))
            path = write_allele_fastq([f"r_5_{len(sequence) - 1}"], fastq, tmp, "g_1")
            actual = parse_fastq(path)
        self.assertEqual(actual["r"]["sequence"], sequence)
        self.assertEqual(len(actual["r"]["quality"]), len(sequence))


class TestAssignReadsToGenesDefaults(unittest.TestCase):
    def test_allele_counts_default_is_not_shared(self):
        default = inspect.signature(GeneMerGraph.assign_reads_to_genes).parameters["allele_counts"]
        self.assertIsNone(default.default)


if __name__ == "__main__":
    unittest.main()
