"""Independently verify approved records and the serialized SBOL graph."""

from dataclasses import asdict, dataclass
from graphlib import CycleError, TopologicalSorter
import json
from pathlib import Path

from Bio.Seq import reverse_complement
from pydantic import ValidationError
import sbol3

from .compiler import ORIENTATION, display_id, evidence_identity, namespace
from .ingestion import Ingestion, sequence_checksum
from .mapping import RoleMapping, resolved_roles
from .specification import KitSpecification, Plasmid, RecognitionSite


@dataclass(frozen=True)
class Issue:
    code: str
    message: str
    subject: str | None = None


@dataclass(frozen=True)
class Validation:
    errors: tuple[Issue, ...]
    warnings: tuple[Issue, ...]
    records: dict

    @property
    def valid(self) -> bool:
        return not self.errors

    def write(self, path: str | Path) -> None:
        payload = {
            **asdict(self), "valid": self.valid,
            "summary": {"errors": len(self.errors), "warnings": len(self.warnings),
                        "records": len(self.records),
                        "valid_records": sum(result["valid"] for result in self.records.values())},
        }
        Path(path).write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n", encoding="utf-8")


def check_specification(
    specification: KitSpecification, mapping: RoleMapping | None = None
) -> list[Issue]:
    try:
        KitSpecification.model_validate_json(specification.model_dump_json())
    except ValidationError as error:
        return [Issue("schema", str(error))]

    issues = []
    if specification.metadata is None or specification.unresolved:
        issues.append(Issue("unresolved", "Kit metadata and all curation decisions must be resolved"))
    definitions = {item.id: item for item in [*specification.reusable, *specification.plasmids]}
    if len({display_id(item) for item in definitions}) != len(definitions):
        issues.append(Issue("identity", "Component IDs conflict after conversion to SBOL display IDs"))
    sources = {evidence.id: evidence for evidence in specification.sources}
    for source in sources.values():
        if not (source.uri or source.filename or source.original_record_id):
            issues.append(Issue("evidence", f"{source.id}: missing source locator", source.id))
    try:
        tuple(TopologicalSorter({
            item.id: {occurrence.component for occurrence in item.occurrences}
            for item in definitions.values()
        }).static_order())
    except CycleError:
        issues.append(Issue("cycle", "Component hierarchy contains a cycle"))

    for component in definitions.values():
        try:
            roles = resolved_roles(component, mapping)
            if not isinstance(component, Plasmid) and not roles:
                raise ValueError(f"{component.id}: missing curated role")
        except ValueError as error:
            issues.append(Issue("role", str(error), component.id))
        if isinstance(component, Plasmid):
            if sources[component.source_record].sha256 != sequence_checksum(component.sequence):
                issues.append(Issue("source_checksum",
                                    f"{component.id}: missing or inconsistent source checksum",
                                    component.id))
        for occurrence in component.occurrences:
            subject = f"{component.id}/{occurrence.id}"
            if any(location.start > location.end or location.end > len(component.sequence)
                   for location in occurrence.locations):
                issues.append(Issue("range", f"{subject}: range outside the parent sequence", subject))
                continue
            observed = "".join(
                component.sequence[location.start - 1:location.end]
                for location in occurrence.locations
            )
            if occurrence.orientation == "reverse_complement":
                observed = reverse_complement(observed)
            if observed != definitions[occurrence.component].sequence:
                issues.append(Issue("occurrence_sequence",
                                    f"{subject}: sequence differs from its curated definition", subject))
    return issues


def validate(
    document: sbol3.Document, specification: KitSpecification, records: Ingestion | None = None,
    *, mapping: RoleMapping | None = None,
) -> Validation:
    errors = check_specification(specification, mapping)
    warnings = []
    results = {}
    report = document.validate()
    errors.extend(Issue("sbol", issue.message, issue.object_id) for issue in report.errors)
    warnings.extend(Issue("sbol", issue.message, issue.object_id) for issue in report.warnings)
    if specification.metadata is None or any(issue.code == "schema" for issue in errors):
        return Validation(tuple(errors), tuple(warnings), results)

    base = namespace(specification)
    sources = {record.id: record for record in records.records} if records else {}
    if records is None and specification.plasmids:
        warnings.append(Issue("source_unavailable", "Source verification uses recorded checksums"))
    evidence_ids = {item.id for item in specification.sources}
    for evidence in specification.sources:
        identity = evidence_identity(base, evidence.id)
        if not isinstance(document.find(identity), sbol3.Attachment):
            errors.append(Issue("evidence", "Missing provenance record", evidence.id))

    definitions = [*specification.reusable, *specification.plasmids]
    for definition in definitions:
        sid = display_id(definition.id)
        identity = f"{base}/components/{sid}"
        component = document.find(identity)
        sequence = None
        structural = False
        if isinstance(component, sbol3.Component):
            try:
                expected_roles = resolved_roles(definition, mapping)
            except ValueError:
                expected_roles = None
            expected_types = {sbol3.SBO_DNA}
            if isinstance(definition, Plasmid):
                expected_types.add(sbol3.SO_CIRCULAR)
            structural = set(map(str, component.roles)) == expected_roles and set(map(str, component.types)) == expected_types
            structural &= _check_features(document, component, definition, base)
            expected_evidence = set(definition.evidence)
            if isinstance(definition, Plasmid):
                expected_evidence.add(definition.source_record)
            if isinstance(definition, RecognitionSite):
                expected_evidence.update(definition.reference_provenance)
            structural &= expected_evidence <= evidence_ids and set(map(str, component.derived_from)) == {
                evidence_identity(base, item) for item in expected_evidence
            }
            sequence_id = f"{base}/sequences/{sid}"
            if list(map(str, component.sequences)) == [sequence_id]:
                sequence = document.find(sequence_id)
        elements = (
            sequence.elements if isinstance(sequence, sbol3.Sequence)
            and sequence.encoding == sbol3.IUPAC_DNA_ENCODING else None
        )
        exact = elements == definition.sequence
        if not exact:
            errors.append(Issue("sequence", "Missing or altered SBOL sequence", definition.id))
        if not structural:
            errors.append(Issue("structure", "SBOL component or occurrences differ from specification",
                                definition.id))

        if isinstance(definition, Plasmid):
            original = sources.get(definition.source_record)
            reference = original.sequence if original else (
                definition.sequence if records is None else None
            )
            source_matches = (
                original is not None and original.sequence == definition.sequence
                if records is not None else
                not any(issue.code == "source_checksum" and issue.subject == definition.id
                        for issue in errors)
            )
            if records is not None and not source_matches:
                errors.append(Issue("source_record", "Source record unavailable or changed", definition.id))
            results[definition.id] = {
                "exact_source_coordinates": elements == reference and source_matches,
                "circular_rotation_equivalent": bool(
                    elements and reference and len(elements) == len(reference)
                    and elements in reference + reference
                ),
                "source_evidence": "ingestion" if records is not None else "specification_checksum",
                "structure_matches_specification": bool(structural),
                "valid": False,
            }

    for category in ("parts", "plasmids"):
        collection = document.find(f"{base}/collections/{category}")
        expected = {
            f"{base}/components/{display_id(item)}"
            for item in getattr(specification.collections, category)
        }
        if not isinstance(collection, sbol3.Collection) or set(map(str, collection.members)) != expected:
            errors.append(Issue("collection", "Missing collection or incorrect membership", category))

    # The archive is a single graph. A broken shared definition can affect more than one record.
    if not errors:
        for result in results.values():
            result["valid"] = True
    return Validation(tuple(errors), tuple(warnings), results)


def _check_features(document, component, definition, base) -> bool:
    actual = {feature.name: feature for feature in component.features}
    if len(component.features) != len(actual) or set(actual) != {item.id for item in definition.occurrences}:
        return False
    parent_sequence = f"{base}/sequences/{display_id(definition.id)}"
    for item in definition.occurrences:
        feature = actual[item.id]
        child = f"{base}/components/{display_id(item.component)}"
        if (not isinstance(feature, sbol3.SubComponent)
                or feature.orientation != ORIENTATION[item.orientation]
                or feature.instance_of != child
                or not isinstance(document.find(child), sbol3.Component)
                or set(map(str, feature.derived_from)) != {evidence_identity(base, ref) for ref in item.evidence}
                or feature.source_locations
                or len(feature.locations) != len(item.locations)):
            return False
        if any(not isinstance(location, sbol3.Range) or location.orientation is not None
               for location in feature.locations):
            return False
        observed = {(loc.order, loc.start, loc.end, str(loc.sequence)) for loc in feature.locations}
        expected = {
            (index, location.start, location.end, parent_sequence)
            for index, location in enumerate(item.locations, 1)
        }
        if observed != expected:
            return False
    return True
