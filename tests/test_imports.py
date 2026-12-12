def test_top_level_import_is_lightweight():
    import biocrate

    assert isinstance(biocrate.__version__, str)


def test_metrics_submodule_imports():
    from biocrate.metrics import accuracy_score, evaluate_regression

    assert accuracy_score([1, 0, 1], [1, 1, 1]) == 2 / 3
    assert set(evaluate_regression([1, 2, 3], [1, 2, 4])) == {
        "mae",
        "mse",
        "rmse",
        "r2",
        "mape",
        "pearsonr",
        "spearmanr",
    }


def test_domain_exports():
    import biocrate
    from biocrate import io, metrics, pocket, protein
    from biocrate.io.fasta import read_fasta
    from biocrate.metrics.retrieval import evaluate_retrieval
    from biocrate.pocket.pocket import Pocket

    assert set(biocrate.__all__) == {
        "__version__", "HAS_C", "core", "data", "enzyme", "io", "metrics", "molecule", "pocket", "protein", "reaction", "sequence",
    }
    assert io.read_fasta is read_fasta
    assert metrics.evaluate_retrieval is evaluate_retrieval
    assert pocket.Pocket is Pocket
    assert not hasattr(protein, 'extract_pocket_residues')


def test_package_root_only_contains_entry_point():
    from pathlib import Path

    import biocrate

    root = Path(biocrate.__file__).parent
    assert {p.name for p in root.iterdir() if p.is_file() and p.name != "py.typed"} == {"__init__.py"}
