"""UniProtKB and UniParc access. Parse local entries with biocrate.enzyme."""

import re

from ..enzyme import parse_catalytic_activities, parse_enzyme_annotation
from ..io.json import iter_jsonl, read_json
from ._http import get

UNIPROT_ACCESSION_PATTERN = re.compile(
    r"^(?:" r"[OPQ][0-9][A-Z0-9]{3}[0-9]" r"|" r"[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]" r"|" r"[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9][A-Z0-9]{3}[0-9]" r")$"
)

_BASE = "https://rest.uniprot.org"


def is_uniprot_id(accession: str) -> bool:
    return bool(UNIPROT_ACCESSION_PATTERN.fullmatch(accession.strip().upper()))


def fetch_uniprot_entry(accession: str) -> dict:
    return get(f"{_BASE}/uniprotkb/{accession.strip().upper()}.json").json()


def fetch_uniprot_fasta(accession: str) -> str:
    return get(f"{_BASE}/uniprotkb/{accession.strip().upper()}.fasta").text


def fetch_uniprot_info(accession: str, *, include_sequence: bool = False) -> dict:
    info = parse_enzyme_annotation(fetch_uniprot_entry(accession))
    if not include_sequence:
        del info["sequence"]
    return info


def fetch_uniprot_reactions(accession: str) -> list[dict]:
    return parse_catalytic_activities(fetch_uniprot_entry(accession))


def fetch_uniparc_info(accession: str, *, include_sequence: bool = False) -> dict:
    """Look up a UniParc ID or a UniProt accession, rejecting ambiguous hits."""
    accession = accession.strip().upper()
    if accession.startswith("UPI"):
        record = get(f"{_BASE}/uniparc/{accession}.json").json()
    else:
        if not is_uniprot_id(accession):
            raise ValueError("Expected a UniProt accession or UPI")
        results = get(f"{_BASE}/uniparc/search", query=f"accession:{accession}", format="json", size=2).json()["results"]
        if len(results) != 1:
            raise LookupError(f"Expected exactly one UniParc entry for {accession}")
        record = results[0]
    info = {"protein_id": accession, "uniparc_id": record["uniParcId"]}
    if include_sequence:
        info["sequence"] = record["sequence"]["value"]
    return info


def iter_uniprot_entries(path):
    """Read one UniProtKB JSON record, a results page, a list, or a JSONL stream of records."""
    if str(path).lower().endswith((".jsonl", ".jsonl.gz")):
        entries = iter_jsonl(path)
    else:
        document = read_json(path)
        if isinstance(document, dict) and document.get("cache_version") == 1:
            document, _ = _cached_entry(document)
        entries = document.get("results", [document]) if isinstance(document, dict) else document
    for i, entry in enumerate(entries, 1):
        if not isinstance(entry, dict) or not entry.get("primaryAccession"):
            raise ValueError(f"Missing UniProt accession in record {i}")
        yield entry


def iter_uniprot_reactions(entries):
    """Flatten annotations without merging activities or dropping those without a Rhea ID."""
    for entry in entries:
        for activity in parse_catalytic_activities(entry):
            yield {"accession": entry["primaryAccession"], **activity}



def parse_uniprot_header(header):
    """Parse an sp| or tr| UniProt FASTA header, retaining description and optional fields."""
    import re

    header = header.strip().removeprefix(">")
    identifier, _, description = header.partition(" ")
    parts = identifier.split("|")
    if len(parts) != 3 or parts[0] not in ("sp", "tr") or not parts[1] or not parts[2]:
        raise ValueError("Expected a UniProtKB FASTA header")
    fields = re.split(r" (?=(?:OS|OX|GN|PE|SV)=)", description)
    names = {"OS": "organism", "OX": "tax_id", "GN": "gene_name", "PE": "protein_existence", "SV": "sequence_version"}
    attributes = dict(f.split("=", 1) for f in fields[1:])
    return {"database": parts[0], "accession": parts[1], "entry_name": parts[2], "description": fields[0],
            **{names[key]: value for key, value in attributes.items()}}


def _entry_checksum(entry):
    import hashlib
    import json

    content = json.dumps(entry, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    return hashlib.sha256(content.encode("utf-8")).hexdigest()


def _cached_entry(record, accession=None, release=None):
    if record.get("cache_version") != 1:
        if release is not None:
            raise ValueError("Cached UniProt entry has no verified release")
        return record, None
    entry = record["entry"]
    if ((accession is not None and record["accession"] != accession)
            or (release is not None and record["release"] != release)
            or record["sha256"] != _entry_checksum(entry)):
        raise ValueError("Cached UniProt entry failed provenance verification")
    return entry, {key: record[key] for key in ("release", "downloaded_at", "sha256")}


def _checked_release(release):
    import re

    if release is not None and not re.fullmatch(r"[0-9]{4}_[0-9]{2}", release):
        raise ValueError("Expected a UniProt release label such as 2026_04")
    return release


def iter_uniprot_batch(accessions, *, cache_dir=None, release=None, offline=False):
    """Yield each unique accession with its entry and provenance or error."""
    from datetime import datetime, timezone
    from pathlib import Path

    from requests import RequestException

    from ..io.json import write_json

    _checked_release(release)
    cache = Path(cache_dir) if cache_dir is not None else None
    if offline and cache is None:
        raise ValueError("Offline mode requires a cache directory")
    if cache is not None and release is not None:
        cache = cache / release
    if cache is not None and not offline:
        cache.mkdir(exist_ok=True, parents=True)
    for accession in dict.fromkeys(a.strip().upper() for a in accessions):
        result = {"accession": accession, "entry": None, "status_code": None, "error": None, "provenance": None}
        if not is_uniprot_id(accession):
            yield {**result, "error": "Invalid UniProt accession"}
            continue
        cached = cache / f"{accession}.json" if cache is not None else None
        if cached is not None and cached.is_file():
            entry, metadata = _cached_entry(read_json(cached), accession, release)
        elif offline:
            yield {**result, "error": "UniProt entry not in cache"}
            continue
        else:
            try:
                response = get(f"{_BASE}/uniprotkb/{accession}.json")
                entry = response.json()
            except RequestException as exc:
                yield {**result, "error": str(exc),
                       "status_code": exc.response.status_code if exc.response is not None else None}
                continue
            received = response.headers.get("X-UniProt-Release")
            if release is not None and release != received:
                raise ValueError(f"Expected UniProt release {release}, got {received!r}")
            metadata = {"release": received, "downloaded_at": datetime.now(timezone.utc).isoformat(),
                        "sha256": _entry_checksum(entry)}
            if cached is not None:
                record = {"cache_version": 1, "accession": accession, "entry": entry, **metadata}
                write_json(cached, record)
        yield {**result, "entry": entry, "status_code": 200, "provenance": metadata}


def iter_uniprot_pages(query=None, *, page_size=500, next_url=None, release=None):
    """Yield UniProtKB result pages with release and the URL needed to resume."""
    from urllib.parse import urlsplit

    endpoint = _BASE + "/uniprotkb/search"
    if (query is None) == (next_url is None):
        raise ValueError("Supply either a query or a saved next_url")
    if not 1 <= page_size <= 500:
        raise ValueError("page_size must be between 1 and 500")
    _checked_release(release)

    def resume(url):
        parts = urlsplit(url)
        if (parts.scheme, parts.netloc, parts.path) != ("https", "rest.uniprot.org", "/uniprotkb/search"):
            raise ValueError("Expected a UniProtKB search cursor URL")
        return get(url)

    response = (get(endpoint, query=query, format="json", size=page_size)
                if next_url is None else resume(next_url))
    expected = release if release is not None else response.headers.get("X-UniProt-Release")
    while True:
        received = response.headers.get("X-UniProt-Release")
        if expected != received:
            raise ValueError(f"UniProt release changed from {expected!r} to {received!r}")
        next_url = response.links.get("next", {}).get("url")
        yield {"results": response.json()["results"], "next_url": next_url, "release": received}
        if next_url is None:
            return
        response = resume(next_url)
