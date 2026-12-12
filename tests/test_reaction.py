import random

import pytest

from biocrate import data, reaction
from biocrate.reaction import smiles

pytest.importorskip("rdkit")

OXIDATION = "[CH3:1][OH:2]>>[CH2:1]=[O:2]"
LACTATE = "[CH3:1][C@H:2]([OH:3])[C:4](=[O:5])[O-:6]>>[CH3:1][C@@H:2]([OH:3])[C:4](=[O:5])[O-:6]"


def test_split_parity(monkeypatch):
    rng = random.Random(12)
    items = [" A.B>>C ", "O>O>O", "a.中>>b", "A>>B.C", "C..N>>O", None, "C>>", ">>C"]
    items.extend("".join(rng.choices("ABC.>>\t\n ", k=rng.randrange(25))) for _ in range(5000))

    def parse(item):
        try:
            return reaction.split_reaction(item)
        except ValueError:
            return None

    results = list(map(parse, items))
    monkeypatch.setattr(smiles, "_C", None)
    assert results == list(map(parse, items))


@pytest.mark.parametrize("bad", ["", "CCO>>", "CO..O>>C", ">>CN", "C>bad>C", "C>>C C", "C>O.>C", "C1>>C"])
def test_invalid_reactions(bad):
    assert not reaction.is_valid_reaction(bad)
    with pytest.raises(ValueError):
        reaction.canonicalize_reaction(bad)


def test_normalization_and_deduplication():
    other = "[OH:8][CH3:6]>>[O:8]=[CH2:6]"
    assert reaction.is_valid_reaction(OXIDATION)
    assert reaction.are_equivalent(OXIDATION, other)
    assert not reaction.are_equivalent(OXIDATION, other, ignore_atom_maps=False)
    assert reaction.remove_atom_maps(OXIDATION) == "CO>>C=O"
    assert reaction.reverse_reaction("CO>O>C=O") == "C=O>O>CO"
    assert reaction.remove_agents("CO>O>C=O") == "CO>>C=O"
    assert not reaction.are_equivalent("CO>O>C=O", "CO>N>C=O", include_agents=True)
    assert reaction.are_equivalent("CO>O>C=O", "C=O>>OC", ignore_direction=True)
    assert not reaction.are_equivalent("CO>>C=O", "C=O>>OC")
    assert not reaction.are_equivalent("CO.O>>CO", "CO.O.O>>CO")
    assert reaction.cancel_common_components("O.O.CC>N>CCO.O") == "CC.O>N>CCO"
    with pytest.raises(ValueError):
        reaction.cancel_common_components("O>>O")
    reps, mapping = data.deduplicate_reactions([("a", OXIDATION), ("b", other)])
    assert reps == {"a": OXIDATION} and mapping == {"a": "a", "b": "a"}
    with pytest.raises(ValueError, match="row42"):
        data.deduplicate_reactions([("row42", "bad")])


def test_balance_counts():
    assert reaction.is_balanced("CC(=O)O.CCO>>CC(=O)OCC.O")
    assert reaction.is_balanced("[H]O[H]>>O")
    assert reaction.is_balanced("C>O>C")
    assert reaction.element_balance("CCO>>CC=O") == {"H": -2}
    assert reaction.charge_balance("[Na+]>>[Na]") == -1
    assert reaction.element_balance("[13CH4]>>C") == {"13C": -1, "C": 1}
    assert reaction.is_balanced("*C>>CO") is None


def test_atom_maps():
    assert reaction.has_atom_maps("[CH3:4]O>>C=O")
    assert not reaction.has_atom_maps("CO>>C=O")
    assert reaction.unmapped_atoms("[CH3:4]O>>C=O")["reactants"] == [(0, 1)]
    s = "[H:7][Cl:8]>>[Cl:8][H:7]"
    assert reaction.atom_correspondence(s)[7] == ((0, 0), (0, 1))
    assert reaction.validate_atom_maps(s) is None
    assert set(reaction.atom_correspondence(reaction.renumber_atom_maps(s))) == {1, 2}
    for bad in ("CO>>C=O", "[CH3:1][OH:1]>>[CH2:1]=[O:2]", "[CH4:1]>>[CH4:2]",
                "[13CH4:1]>>[CH4:1]", "[CH4:1]>>[NH3:1]"):
        with pytest.raises(ValueError):
            reaction.validate_atom_maps(bad)


def test_mapped_changes():
    center = reaction.reaction_center(OXIDATION)
    assert center["changed_bonds"] == {(1, 2): (1.0, 2.0)}
    assert center["hydrogen_changes"][1] == (3, 2)
    assert reaction.atom_changes("[NH3:1]>>[NH4+:1]")["charge_changes"] == {1: (0, 1)}
    s = "[CH3:1][Br:2].[OH-:3]>>[CH3:1][OH:3].[Br-:2]"
    assert reaction.reaction_center(s)["formed_bonds"] == [(1, 3)]
    assert reaction.reaction_center(s)["broken_bonds"] == [(1, 2)]


def test_stereo_and_neighbor_order():
    assert reaction.bond_changes(LACTATE) == {}
    assert reaction.reaction_center(LACTATE)["atom_maps"] == [2]
    assert reaction.center_environment(LACTATE, 1) == [1, 2, 3, 4]
    assert reaction.center_environment(LACTATE, 2) == [1, 2, 3, 4, 5, 6]
    reordered = "[F:1][C@H:2]([Cl:3])[Br:4]>>[Cl:3][C@@H:2]([F:1])[Br:4]"
    assert reaction.reaction_center(reordered)["atom_maps"] == []
    alkene = r"[F:1]/[CH:2]=[CH:3]/[Cl:4]>>[F:1]/[CH:2]=[CH:3]\[Cl:4]"
    assert (2, 3) in reaction.stereochemical_changes(alkene)["double_bond_changes"]


def test_template_queries():
    query = reaction.parse_reaction_template("[C,N:1][O:2]>>[C,N:1]=[O:2]")
    assert query.GetReactantTemplate(0).GetAtomWithIdx(0).HasQuery()
    assert "H4" in reaction.extract_reaction_template("[NH3:1]>>[NH4+:1]")
    template = reaction.extract_reaction_template(LACTATE)
    assert "@" in template and reaction.parse_reaction_template(template).GetNumProductTemplates() == 1
    with pytest.raises(ValueError):
        reaction.extract_reaction_template("[CH4:1]>>[CH4:1]")
