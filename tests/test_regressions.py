import tempfile
import unittest
from itertools import permutations
from pathlib import Path

from biocrate import metrics
from biocrate.io import fasta_to_json, iter_fasta, read_fasta
from biocrate.sequence import align_pairwise, sequence_stats


class RegressionTests(unittest.TestCase):
    def test_tied_scores_are_order_independent(self):
        for labels in ([0, 1], [1, 0]):
            self.assertEqual(metrics.roc_auc_score(labels, [0.5, 0.5]), 0.5)
            self.assertEqual(metrics.pr_auc_score(labels, [0.5, 0.5]), 0.75)
        self.assertEqual(metrics.roc_auc_score([0, 1], [0, 1]), 1)
        self.assertEqual(metrics.pr_auc_score([0, 1], [0, 1]), 1)
        # Pairwise probability: positive outranks negative, with half credit for ties.
        samples = [(0, 0.2), (1, 0.5), (0, 0.5), (1, 0.8)]
        for ordered in permutations(samples):
            labels, scores = zip(*ordered)
            self.assertEqual(metrics.roc_auc_score(labels, scores), 0.875)
            self.assertAlmostEqual(metrics.pr_auc_score(labels, scores), 11 / 12)

    def test_invalid_metrics_inputs(self):
        for metric in (metrics.precision_score, metrics.roc_auc_score, metrics.pr_auc_score):
            with self.subTest(metric=metric.__name__), self.assertRaises(ValueError):
                metric([0, 1.5], [0, 1])
        for metric in (metrics.accuracy_score, metrics.mae, metrics.evaluate_binary_classification):
            with self.subTest(metric=metric.__name__), self.assertRaises(ValueError):
                metric([], [])
        for metric in (metrics.mse, metrics.spearmanr, metrics.roc_auc_score):
            for value in (float('nan'), float('inf')):
                with self.subTest(metric=metric.__name__, value=value), self.assertRaises(ValueError):
                    metric([0, 1], [0, value])
        self.assertEqual(metrics.accuracy_score(['cat', 'dog'], ['cat', 'cat']), 0.5)

    def test_f1_zero_division_only_for_undefined_result(self):
        self.assertEqual(metrics.f1_score([1, 0], [0, 1], zero_division=1), 0)
        self.assertEqual(metrics.f1_score([0], [0], zero_division=1), 1)

    def test_mape_requires_positive_finite_epsilon(self):
        for epsilon in (0, -1, float('nan'), float('inf')):
            with self.subTest(epsilon=epsilon), self.assertRaises(ValueError):
                metrics.mape([0], [1], epsilon=epsilon)

    def test_fasta_headers_and_duplicate_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'input.fasta'
            path.write_text('>id description\nAC GT\n>id second\nTT\n', encoding='utf-8')
            self.assertEqual(list(iter_fasta(path, full_header=True)), [('id description', 'ACGT'), ('id second', 'TT')])
            self.assertEqual(list(iter_fasta(path)), [('id', 'ACGT'), ('id', 'TT')])
            with self.assertRaises(ValueError):
                read_fasta(path)
            output = Path(directory) / 'output.json'
            output.write_text('original', encoding='utf-8')
            with self.assertRaises(ValueError):
                fasta_to_json(path, output)
            self.assertEqual(output.read_text(encoding='utf-8'), 'original')

    def test_fasta_rejects_malformed_input(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'input.fasta'
            for content in ('>\nAC\n', 'AC\n>id\nGT\n'):
                path.write_text(content, encoding='utf-8')
                with self.subTest(content=content), self.assertRaises(ValueError):
                    list(iter_fasta(path))
            path.write_bytes(b'>id\nAC\xffGT\n')
            with self.assertRaises(UnicodeDecodeError):
                list(iter_fasta(path))

    def test_sequence_parameter_validation(self):
        with self.assertRaises(TypeError):
            sequence_stats(None)
        for name in ('match_score', 'mismatch_score', 'open_gap_score', 'extend_gap_score'):
            for value in (float('nan'), float('inf')):
                with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                    align_pairwise('AC', 'AC', **{name: value})


if __name__ == '__main__':
    unittest.main()
