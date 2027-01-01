import pytest

from biocrate import enzyme


def test_ec_syntax_and_hierarchy():
    assert enzyme.normalize_ec_number(" EC: 1.1.1.27 ") == "1.1.1.27"
    assert enzyme.parse_ec_number("3.5.1.n3") == (3, 5, 1, "n3")
    assert enzyme.parse_ec_number("7.1.-.-") == (7, 1, None, None)
    assert enzyme.extract_ec_numbers("EC 1.1.1.27, 1.1.1.27; 1.-.2.3 3.5.1.n3.") == ["1.1.1.27", "3.5.1.n3"]
    assert enzyme.ec_prefix("1.1.1.27", 3) == "1.1.1"
    assert enzyme.ec_class_name("7.-.-.-") == "Translocases"
    assert enzyme.ec_common_depth("1.1.-.-", "1.1.-.-") == 2
    assert enzyme.ec_distance("1.1.1.27", "1.1.1.28") == 2
    assert enzyme.ec_distance("1.1.-.-", "1.1.1.27") == 2
    with pytest.raises(ValueError):
        enzyme.ec_prefix("1.1.1.27", 5)


@pytest.mark.parametrize("value", ["0.1.2.3", "8.1.2.3", "1.1.-.5", "1.1.1", "1.1.1.0", "1.1.1.n", "01.1.1.1"])
def test_invalid_ec(value):
    assert not enzyme.is_valid_ec_number(value)
    with pytest.raises(ValueError):
        enzyme.parse_ec_number(value)


def test_cofactor_candidates_keep_input_ids():
    assert enzyme.identify_cofactors(["ATP", "glucose", "NAD(+)", "CHEBI:57945"]) == ["ATP", "NAD(+)", "CHEBI:57945"]
    assert enzyme.classify_cofactor("Zn(2+)") == "metal"
    assert enzyme.classify_cofactor("CHEBI:30616") == "nucleotide"
    assert not enzyme.is_known_cofactor("unknown")


def test_kinetics():
    assert enzyme.convert_kcat(120, "min^-1") == 2
    assert enzyme.convert_kcat(1, "s^-1", "h^-1") == 3600
    for unit in ("μM", "µM", "uM"):
        assert enzyme.convert_concentration(1000, unit, "mM") == pytest.approx(1)
    assert enzyme.catalytic_efficiency(2, 0.001) == 2000
    assert enzyme.turnover_number(8, 0.25) == 32
    assert enzyme.michaelis_menten_rate(2, 2, 8) == 4
    for func, args in [(enzyme.convert_concentration, (1, "mg")), (enzyme.convert_kcat, (1, "s")),
                       (enzyme.catalytic_efficiency, (1, 0)), (enzyme.turnover_number, (-1, 1)),
                       (enzyme.michaelis_menten_rate, (float("nan"), 1, 2))]:
        with pytest.raises(ValueError):
            func(*args)


def test_uniprot_annotation_keeps_activity_evidence_separate():
    evidence = [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "11276087"}]
    entry = {
        "primaryAccession": "P00338", "sequence": {"value": "MA"},
        "proteinDescription": {"recommendedName": {"fullName": {"value": "LDH"}, "ecNumbers": [{"value": "1.1.1.27"}]}},
        "comments": [
            {"commentType": "CATALYTIC ACTIVITY", "reaction": {
                "name": "A = B", "ecNumber": "1.1.1.27", "evidences": evidence,
                "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:23444"},
                                            {"database": "ChEBI", "id": "CHEBI:57945"}]},
             "physiologicalReactions": [{"directionType": "left-to-right",
                                         "reactionCrossReference": {"database": "Rhea", "id": "RHEA:23445"}}]},
            {"commentType": "CATALYTIC ACTIVITY", "reaction": {"name": "C = D"}},
            {"commentType": "COFACTOR", "cofactors": [{"name": "Zn(2+)"}]},
        ],
        "features": [{"type": "Active site", "location": {"start": {"value": 2}}}, {"type": "Binding site"}],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1I10"}],
    }
    info = enzyme.parse_enzyme_annotation(entry)
    assert info["enzyme_name"] == "LDH" and info["ec_numbers"] == ["1.1.1.27"]
    assert info["active_sites"][0]["location"]["start"]["value"] == 2
    assert info["binding_sites"] == [{"type": "Binding site"}]
    assert info["cofactors"] == [{"name": "Zn(2+)"}] and info["pdb_ids"] == ["1I10"]
    first, second = info["catalytic_activities"]
    assert first["evidence"] == evidence and second["evidence"] == []
    assert first["directions"][0]["rhea_id"] == "RHEA:23445"
    assert first["chebi_ids"] == ["CHEBI:57945"]
    assert enzyme.extract_reaction_ids(entry) == ["RHEA:23444"]


def test_alternative_and_component_ec_numbers():
    def name(ec):
        return {"ecNumbers": [{"value": ec}]}

    entry = {"proteinDescription": {
        "recommendedName": name("1.1.1.27"), "alternativeNames": [name("1.1.1.-")],
        "includes": [{"recommendedName": name("2.7.4.6")}],
        "contains": [{"alternativeNames": [name("1.1.1.-")]}],
    }}
    assert enzyme.parse_enzyme_annotation(entry)["ec_numbers"] == ["1.1.1.27", "1.1.1.-", "2.7.4.6"]
