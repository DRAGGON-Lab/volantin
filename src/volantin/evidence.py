"""Resolve evidence from the structured appendix of a local ingestion report."""

import json
from pathlib import Path

from pydantic import HttpUrl

from .ingestion import sequence_checksum
from .specification import SourceEvidence


APPENDIX = "## Evidence appendix\n\n```json\n"


def read_report_evidence(path: Path) -> tuple[dict[str, str], dict[str, SourceEvidence]]:
    _, section, appendix = path.read_text(encoding="utf-8").rpartition(APPENDIX)
    contents, closing, _ = appendix.partition("\n```")
    if not section or not closing:
        raise ValueError(f"{path.name}: missing evidence appendix")

    data = json.loads(contents)
    sequences = {}
    evidence = {}
    uri = HttpUrl(data["source"]) if data.get("source") else None
    for record in data["records"]:
        key, sequence = record["id"], record["sequence"]
        if key in sequences or sequence_checksum(sequence) != record["sha256"]:
            raise ValueError(f"{path.name}: duplicate source record or inconsistent checksum for {key}")
        sequences[key] = sequence
        locator = {
            "uri": uri, "filename": record["filename"], "original_record_id": record["original_id"],
        }
        evidence[key] = SourceEvidence(id=key, sha256=record["sha256"], **locator)
        for annotation in record["annotations"]:
            identifier = annotation["evidence_id"]
            if identifier in evidence:
                raise ValueError(f"{path.name}: duplicate evidence identifier {identifier}")
            evidence[identifier] = SourceEvidence(id=identifier, **locator)
    return sequences, evidence
