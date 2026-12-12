from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

import pytest

from biocrate import data, io


def test_shard_batch_retries_and_verifies(tmp_path):
    directory = tmp_path / "out"

    def interrupted():
        yield {"id": 1}
        raise RuntimeError("upstream stopped")

    with pytest.raises(RuntimeError, match="upstream"):
        data.write_jsonl_shards(directory, interrupted(), size=1)
    assert not directory.exists()
    assert not list(tmp_path.iterdir())

    directory.mkdir()
    paths = data.write_jsonl_shards(directory, ({"id": i} for i in range(5)), size=2)
    manifest = data.read_shard_manifest(directory)
    assert manifest["records"] == 5
    assert [shard["file"] for shard in manifest["shards"]] == [path.name for path in paths]
    assert [shard["records"] for shard in manifest["shards"]] == [2, 2, 1]
    with pytest.raises(ValueError, match="empty"):
        data.write_jsonl_shards(directory, [{"id": 8}], size=1)
    paths[0].write_bytes(b'{"id":5}\n{"id":6}\n')
    with pytest.raises(ValueError, match="verification"):
        data.read_shard_manifest(directory)


def test_concurrent_shard_writers_publish_one_complete_batch(tmp_path):
    barrier = Barrier(2)
    directory = tmp_path / "shared"

    def write(number):
        def records():
            barrier.wait(timeout=10)
            yield number
        try:
            return data.write_jsonl_shards(directory, records(), size=1)
        except OSError:
            return None
    with ThreadPoolExecutor(max_workers=2) as pool:
        output = list(pool.map(write, (0, 1)))
    assert sum(paths is not None for paths in output) == 1
    assert data.read_shard_manifest(directory)["records"] == 1


@pytest.mark.parametrize("format,contents,modified,key,expected", [
    ("jsonl", '{"id":1}\n{"id":2}\n', '{"id":2}\n{"id":1}\n', 0, {"id": 1}),
    ("fasta", ">a title\nAAC\n>b\nGGA\n", ">a title\nGGA\n>b\nAAC\n", "a", "AAC"),
])
def test_persisted_index_rejects_equal_size_changes(tmp_path, format, contents, modified, key, expected):
    source = tmp_path / "source"
    index = tmp_path / "offsets.json.gz"
    source.write_bytes(contents.encode())
    io.write_file_index(index, source, format=format)
    with io.open_indexed_file(source, index) as records:
        assert len(records) == 2
        assert records[key] == expected
        assert records[key] == expected
    source.write_bytes(modified.encode())
    with pytest.raises(ValueError, match="checksum"):
        with io.open_indexed_file(source, index):
            pass


def test_open_index_detects_in_place_edit(tmp_path):
    path = tmp_path / "records"
    index = tmp_path / "index.json"
    path.write_bytes(b"1\n2\n")
    io.write_file_index(index, path, format="jsonl")
    with io.open_indexed_file(path, index) as rows:
        with path.open("ab") as writer:
            writer.write(b"3\n")
        with pytest.raises(ValueError, match="changed"):
            rows[1]


def test_double_cold_split_uses_row_targets_and_reports_constraints():
    pairs = [("shared", f"r{i}") for i in range(1000)]
    pairs.extend((f"e{i}", f"r{i}") for i in range(1000, 1006))
    splits, report = data.split_double_cold_three_way(pairs, test_fraction=0.2, validation_fraction=0.2)
    assert splits == data.split_double_cold_three_way(pairs, test_fraction=0.2, validation_fraction=0.2)[0]
    assert sorted(sum(splits.values(), [])) == list(range(len(pairs)))
    assert set(splits["train"]) == set(range(1000))
    assert report["largest_component_rows"] == 1000
    assert report["splits"]["test"]["target_fraction"] == 0.2
    assert report["splits"]["test"]["fraction"] == len(splits["test"]) / len(pairs)
    assert all(not row["enzymes"] and not row["reactions"] for row in report["overlaps"])
    overlap = data.audit_pair_split(pairs[:3], {"train": [0], "test": [1]})
    assert overlap["unassigned_rows"] == [2]
    assert overlap["overlaps"][0]["enzymes"] == ["shared"]
    with pytest.raises(ValueError, match="more than once"):
        data.audit_pair_split(pairs, {"train": [0], "test": [0]})
    with pytest.raises(ValueError, match="three"):
        data.split_double_cold_three_way(pairs[:3])


def test_rhea_release_diff_preserves_reaction_direction(tmp_path):
    def snapshot(release, changed, direction):
        root = tmp_path / release
        root.mkdir()
        reactions = root / "reactions.txt"
        releases = [(100, "updated" if changed else "old"), (300 if changed else 200, "other")]
        reactions.write_text("".join(
            f"ENTRY       RHEA:{rid}\nDEFINITION  {definition}\nEQUATION    CHEBI:1 = CHEBI:2\n///\n"
            for rid, definition in releases
        ))
        directions = root / "directions.tsv"
        directions.write_text(
            "RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n100\t101\t102\t103\n"
        )
        crossrefs = root / "xref.tsv"
        crossrefs.write_text(
            f"RHEA_ID\tDIRECTION\tMASTER_ID\tID\n{101 if direction == 'LR' else 102}\t{direction}\t100\tP12345\n"
        )
        return data.read_rhea_release(release, reactions, directions, uniprot_path=crossrefs)

    before, after = snapshot("rhea1", False, "LR"), snapshot("rhea2", True, "RL")
    report = data.compare_rhea_releases(before, after)
    assert report["reactions"]["added"] == ["RHEA:300"] and report["reactions"]["removed"] == ["RHEA:200"]
    assert report["reactions"]["changed"]["RHEA:100"]["before"]["definition"] == "old"
    assert report["uniprot"]["added"][0]["direction"] == "RL"
    assert report["uniprot"]["removed"][0]["rhea_id"] == "RHEA:101"
    assert report["before"]["files"]["reactions"]["sha256"] != report["after"]["files"]["reactions"]["sha256"]
