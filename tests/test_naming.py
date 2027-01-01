"""Check the public vocabulary and calling conventions."""

from pathlib import Path

import pytest

import biocrate
from biocrate import core, data, enzyme, io, molecule, pocket, protein, reaction, sequence
from biocrate.sequence import nucleotide, qc


def test_public_names():
    for module in (core, data, enzyme, io, molecule, pocket, protein, reaction, sequence, nucleotide, qc, biocrate.metrics):
        for name in module.__all__:
            value = getattr(module, name)
            if callable(value):
                assert value.__name__ == name
                assert (name[0].isupper() if isinstance(value, type) else name.islower()) and not name.startswith("_")
                assert not hasattr(biocrate, name)


def test_fasta_is_explicit_about_streaming(tmp_path):
    path = tmp_path / "reads.fa.gz"
    records = [("a first", "AC"), ("a second", "TT")]
    io.write_fasta(path, iter(records))
    assert list(io.iter_fasta(path)) == [("a", "AC"), ("a", "TT")]
    with pytest.raises(ValueError, match="Duplicate"):
        io.read_fasta(path)
    assert io.read_fasta(path, full_header=True) == dict(records)
    fastq = tmp_path / "reads.fq.gz"
    reads = [(name, seq, "II") for name, seq in records]
    io.write_fastq(fastq, reads)
    assert list(qc.iter_fastq(fastq, full_header=True)) == reads


@pytest.mark.parametrize("suffix", [".jsonl", ".jsonl.gz"])
def test_jsonl_overwrite_append_and_bad_record(tmp_path, suffix):
    path = tmp_path / ("records" + suffix)
    io.write_jsonl(path, [{"stale": True}])
    io.write_jsonl(path, ({"index": i} for i in range(2)))
    io.append_jsonl(path, [1, 2])
    io.append_jsonl(path, None)
    expected = [{"index": 0}, {"index": 1}, [1, 2], None]
    assert list(io.iter_jsonl(path)) == expected
    with pytest.raises(TypeError):
        io.write_jsonl(path, [1, object()])
    assert list(io.iter_jsonl(path)) == expected
    io.write_jsonl(path, [])
    io.append_jsonl(path, False)
    assert list(io.iter_jsonl(path)) == [False]


def test_text_pickle_and_paths(tmp_path):
    path = tmp_path / "nested" / "example.txt"
    io.make_dir(path.parent)
    io.write_text(path, "first\n")
    io.append_text(path, "second\n")
    assert io.read_lines(path) == ["first", "second"]
    io.write_lines(path, ["third"])
    assert io.read_text(path) == "third\n"
    assert io.list_files_recursive(tmp_path) == [str(path)]
    assert io.file_stem(path=path) == "example"
    assert len(io.generate_uuid()) == 32
    assert Path(io.pdb_id_to_path("1tim", directory_only=True)) == Path("ti/1tim")
    assert Path(io.uniprot_id_to_path("P12345")) == Path("P1/23/P12345.cif")
    assert Path(io.uniprot_id_to_path("A0A017SR40", directory_only=True)) == Path("A0/A0/A0A017SR40")
    assert Path(io.uniprot_id_to_path("P12345", extension="pdb")) == Path("P1/23/P12345.pdb")
    io.write_pickle(path, {"a": 2})
    assert io.read_pickle(path) == {"a": 2}


def test_append_jsonl_without_final_newline(tmp_path):
    path = tmp_path / "values.jsonl"
    path.write_bytes(b"42")
    io.append_jsonl(path, ["one", "row"])
    assert list(io.iter_jsonl(path)) == [42, ["one", "row"]]


def test_alignment_format_names(tmp_path):
    from Bio import AlignIO

    source = tmp_path / "alignment.fa"
    io.write_fasta(source, {"alpha": "ATCG", "beta": "AT-G"})
    for convert, fmt in [(io.fasta_to_nexus, "nexus"), (io.fasta_to_stockholm, "stockholm"),
                         (io.fasta_to_phylip, "phylip-relaxed")]:
        dest = tmp_path / fmt
        convert(source, dest)
        alignment = AlignIO.read(dest, fmt)
        assert [str(row.seq) for row in alignment] == ["ATCG", "AT-G"]


def test_domain_names():
    assert core.one_hot_encode(value="G", alphabet=["A", "G"]) == [0, 1]
    assert core.atomic_number("C") == 6
    assert 11.9 < core.atomic_mass("C") < 12.1
    assert protein.three_to_one("GLY") == "G"
    assert protein.encode_angle_sincos(90) == pytest.approx([1, 0])
    assert protein.normalize_hbond_energy(energy=-5) == 0.5
    assert nucleotide.transcribe("ATG") == "AUG"
    reaction_smiles = "CC.O.O>N>CCO"
    assert reaction.get_reactants(reaction_smiles) == ["CC", "O", "O"]
    assert reaction.get_agents(reaction_smiles) == ["N"]
    assert reaction.get_products(reaction_smiles) == ["CCO"]


def test_chemistry_names(tmp_path):
    pytest.importorskip("rdkit")
    from rdkit import Chem

    path = tmp_path / "ethanol.sdf"
    with Chem.SDWriter(str(path)) as writer:
        writer.write(molecule.mol_from_smiles("CCO"))
    assert [Chem.MolToSmiles(mol) for mol in io.read_sdf(path)] == ["CCO"]
    assert molecule.canonicalize_smiles("OCC") == "CCO"
    assert molecule.mol_from_smiles("CO").GetNumAtoms() == 2
    assert molecule.molecular_properties("CCO")[2] == "C2H6O"
    assert molecule.generate_conformer("CCO", num_conformers=2).GetNumConformers() == 1
    reaction_smiles = "O.CC>N>CCO"
    assert reaction.largest_reactant(reaction_smiles) == "CC"
    assert reaction.canonicalize_reaction(reaction_smiles, reverse=True) == "CCO>>CC.O"


def test_fetch_and_download_names(monkeypatch, tmp_path):
    from unittest.mock import Mock

    requests = pytest.importorskip("requests")
    response = Mock(text=">sample\nACG\n", content=b"END\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: response)
    assert data.fetch_uniprot_fasta("sample") == ">sample\nACG\n"
    assert not list(tmp_path.iterdir())
    assert data.download_rcsb_pdb("1TIM") == "1tim.pdb"
    assert (tmp_path / "1tim.pdb").read_text() == "END\n"


def test_fetch_include_sequence(monkeypatch):
    requests = pytest.importorskip("requests")
    from unittest.mock import Mock

    response = Mock(status_code=200)
    response.json.return_value = {"sequence": {"value": "MA"}}
    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: response)
    assert "sequence" not in data.fetch_uniprot_info("sample")
    assert data.fetch_uniprot_info("sample", include_sequence=True)["sequence"] == "MA"
