"""Audit documented evidence and prepare an editable archival draft."""

from dataclasses import asdict, dataclass
from importlib.metadata import version
import json
from pathlib import Path

from pydantic import HttpUrl

from .constraints import KitConstraints
from .ingestion import Ingestion, Record, sequence_checksum
from .specification import Collections, KitSpecification, Plasmid, RestrictionDigest, SourceEvidence


@dataclass(frozen=True)
class Report:
    ingestion: Ingestion
    source: str | None
    findings: tuple[str, ...]

    def write(self, path: str | Path) -> None:
        records = self.ingestion.records
        packages = ("volantin", "biopython", "sbol3", "sbol-utilities")
        processing = {package: version(package) for package in packages}
        inventory = [asdict(file) for file in self.ingestion.files]
        annotation_summary = [
            f"- {record.filename!r}, {annotation['evidence_id']!r} — "
            f"{annotation.get('type') or annotation.get('roles') or 'Documented feature'}"
            for record in records for annotation in record.annotations
        ]
        body = [
            "# Volantin ingestion report", "",
            f"Source: {self.source or 'Local records'}", "",
            "## Processing", "",
            *(f"- {package} {release}" for package, release in processing.items()), "",
            "## File inventory", "",
            *(f"- {file.filename!r} — {file.status}"
              + (f" ({file.reason})" if file.reason else "")
              for file in self.ingestion.files),
            "", "## Accepted records and annotations", "",
            *(f"- {record.filename!r} — {record.length} bases, "
              f"{len(record.annotations)} documented annotations, SHA-256 `{record.sha256}`"
              for record in records),
            "", "## Documented feature evidence", "",
            *(annotation_summary or ["No feature annotations supplied."]),
            "", "## Curation findings", "",
            *(f"- {finding}" for finding in self.findings),
            "", "## Evidence appendix", "", "```json",
            json.dumps({
                "source": self.source,
                "processing": processing,
                "inventory": inventory,
                "records": [record.as_evidence() for record in records],
                "findings": self.findings,
            }, indent=2, sort_keys=True),
            "```", "",
        ]
        Path(path).write_text("\n".join(body), encoding="utf-8")


def predict_restriction_digests(
    record: Record, constraints: KitConstraints,
) -> tuple[list[RestrictionDigest], list[str]]:
    """Accept a source record and the kit constraints for digest prediction.

    Return digest annotations in configured enzyme order and curation findings
    suitable for the ingestion report. Preserve the source record as supplied.
    """
    raise NotImplementedError("Restriction digest prediction is not implemented")


def analyze(ingestion: Ingestion, constraints: KitConstraints) -> Report:
    by_name: dict[str, set[str]] = {}
    by_sequence: dict[str, set[str]] = {}
    findings = []
    for record in ingestion.records:
        if sequence_checksum(record.sequence) != record.sha256:
            findings.append(f"{record.filename!r} has a source checksum mismatch.")
        if not record.name:
            findings.append(f"{record.filename!r} has no display name.")
        else:
            by_name.setdefault(record.name, set()).add(record.sha256)
            by_sequence.setdefault(record.sha256, set()).add(record.name)
        if not record.annotations:
            findings.append(f"{record.filename!r} supplies no feature annotations.")
    for name, checksums in by_name.items():
        if len(checksums) > 1:
            findings.append(f"Name {name!r} appears with conflicting sequences.")
    for names in by_sequence.values():
        if len(names) > 1:
            findings.append(f"Identical sequences have different names: {', '.join(sorted(names))}.")
    if ingestion.records:
        findings.append("Review documentary evidence, roles and component relationships.")
    return Report(ingestion, str(constraints.source) if constraints.source else None, tuple(findings))


def infer_specification(report: Report, constraints: KitConstraints) -> KitSpecification:
    """Copy records into a draft and leave biological assignments to review."""
    records = report.ingestion.records
    stems = [Path(record.filename).stem for record in records]
    if len(stems) != len(set(stems)):
        raise ValueError("Source filenames share an extensionless identifier. Give each file a unique stem.")
    sources = [
        SourceEvidence(id=record.id, uri=constraints.source, filename=record.filename,
                       original_record_id=record.original_id, sha256=record.sha256)
        for record in records
    ]
    plasmids = [
        Plasmid(
            id=stem, name=record.name or record.original_id, sequence=record.sequence,
            topology="circular",
            roles=[HttpUrl(role) for role in record.metadata.get("roles", [])],
            source_record=record.id, evidence=[record.id],
        )
        for record, stem in zip(records, stems, strict=True)
    ]
    return KitSpecification(
        schema_version=constraints.schema_version, metadata=None, sources=sources,
        parts=[], fusion_sites=[], restriction_recognition_sites=[], antibiotic_resistances=[],
        origins_of_replication=[], backbones=[], plasmids=plasmids,
        collections=Collections(parts=[], plasmids=[plasmid.id for plasmid in plasmids]),
    )
