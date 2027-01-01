"""Extract annotations from UniProtKB JSON, retaining record-level evidence."""


def parse_catalytic_activities(entry: dict) -> list[dict]:
    activities = []
    for item in entry.get("comments", []):
        if item["commentType"] != "CATALYTIC ACTIVITY":
            continue
        reaction = item["reaction"]
        refs = reaction.get("reactionCrossReferences", [])
        activities.append({
            "equation": reaction.get("name"),
            "ec_number": reaction.get("ecNumber"),
            "rhea_ids": [x["id"] for x in refs if x["database"] == "Rhea"],
            "chebi_ids": [x["id"] for x in refs if x["database"] == "ChEBI"],
            "evidence": reaction.get("evidences", []),
            "directions": [{
                "direction": d["directionType"],
                "rhea_id": d.get("reactionCrossReference", {}).get("id"),
                "evidence": d.get("evidences", []),
            } for d in item.get("physiologicalReactions", [])],
        })
    return activities


def extract_reaction_ids(entry: dict) -> list[str]:
    """Unique master Rhea accessions in annotation order."""
    return list(dict.fromkeys(x for a in parse_catalytic_activities(entry) for x in a["rhea_ids"]))


def extract_catalytic_sites(entry: dict) -> list[dict]:
    return [x for x in entry.get("features", []) if x["type"] == "Active site"]


def extract_binding_sites(entry: dict) -> list[dict]:
    return [x for x in entry.get("features", []) if x["type"] == "Binding site"]


def extract_cofactors(entry: dict) -> list[dict]:
    return [x for c in entry.get("comments", []) if c["commentType"] == "COFACTOR"
            for x in c.get("cofactors", [])]


def parse_enzyme_annotation(entry: dict) -> dict:
    """Summarize a UniProtKB entry. Feature coordinates remain 1-based inclusive."""
    desc = entry.get("proteinDescription", {})
    names = [desc.get("recommendedName", {}), *desc.get("submissionNames", [])]
    activities = parse_catalytic_activities(entry)
    ecs = [ec["value"] for name in names for ec in name.get("ecNumbers", [])]
    ecs.extend(a["ec_number"] for a in activities if a["ec_number"])
    additional = list(desc.get("alternativeNames", []))
    for part in (*desc.get("includes", []), *desc.get("contains", [])):
        additional.append(part.get("recommendedName", {}))
        additional.extend(part.get("submissionNames", []))
        additional.extend(part.get("alternativeNames", []))
    ecs.extend(ec["value"] for name in additional for ec in name.get("ecNumbers", []))
    organism = entry.get("organism", {})
    return {
        "accession": entry.get("primaryAccession"),
        "enzyme_name": next((n["fullName"]["value"] for n in names if n.get("fullName")), None),
        "sequence": entry.get("sequence", {}).get("value"),
        "organism": organism.get("scientificName"),
        "tax_id": organism.get("taxonId"),
        "ec_numbers": list(dict.fromkeys(ecs)),
        "catalytic_activities": activities,
        "cofactors": extract_cofactors(entry),
        "active_sites": extract_catalytic_sites(entry),
        "binding_sites": extract_binding_sites(entry),
        "pdb_ids": [x["id"] for x in entry.get("uniProtKBCrossReferences", []) if x["database"] == "PDB"],
    }



def filter_catalytic_activities(activities, *, evidence_code):
    """Keep activities with this UniProt evidence code on the reaction itself."""
    return [activity for activity in activities
            if any(row.get("evidenceCode") == evidence_code for row in activity["evidence"])]
