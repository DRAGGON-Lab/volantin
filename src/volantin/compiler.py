"""Serialize reviewed archival definitions using standard SBOL objects."""

from hashlib import sha256
import json
import re
from urllib.parse import quote

import sbol3

from .mapping import RoleMapping, resolved_roles
from .specification import KitSpecification, Plasmid, RecognitionSite


ORIENTATION = {
    "inline": sbol3.SBOL_INLINE,
    "reverse_complement": sbol3.SBOL_REVERSE_COMPLEMENT,
}


def namespace(specification: KitSpecification) -> str:
    if specification.metadata is None:
        raise ValueError("Kit metadata is required")
    return str(specification.metadata.namespace).rstrip("/")


def evidence_identity(base: str, evidence_id: str) -> str:
    return f"{base}/evidence/e_{sha256(evidence_id.encode()).hexdigest()}"


def display_id(source_id: str) -> str:
    if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", source_id) and source_id.strip("_"):
        return source_id
    return "source_" + sha256(source_id.encode()).hexdigest()


def compile_kit(
    specification: KitSpecification, mapping: RoleMapping | None = None
) -> sbol3.Document:
    from .validation import check_specification

    issues = check_specification(specification, mapping)
    if issues:
        raise ValueError("\n".join(issue.message for issue in issues))

    base = namespace(specification)
    metadata = specification.metadata
    doc = sbol3.Document()
    for evidence in specification.sources:
        identity = evidence_identity(base, evidence.id)
        source = str(evidence.uri) if evidence.uri else (
            "urn:volantin:source:" + quote(evidence.filename or evidence.id, safe="")
        )
        doc.add(sbol3.Attachment(
            identity, source, name=evidence.id,
            description=evidence.model_dump_json(exclude_none=True), namespace=base,
        ))

    components = {}
    sequences = {}
    definitions = [*specification.reusable, *specification.plasmids]
    for definition in definitions:
        sid = display_id(definition.id)
        identity = f"{base}/components/{sid}"
        evidence = set(definition.evidence)
        types = [sbol3.SBO_DNA]
        description = {"aliases": definition.aliases}
        if isinstance(definition, Plasmid):
            types.append(sbol3.SO_CIRCULAR)
            evidence.add(definition.source_record)
        if isinstance(definition, RecognitionSite):
            evidence.update(definition.reference_provenance)
            description.update(enzyme=definition.enzyme, reference_motif=definition.reference_motif)
        derived_from = [evidence_identity(base, item) for item in sorted(evidence)]
        sequence = sbol3.Sequence(
            f"{base}/sequences/{sid}", elements=definition.sequence,
            encoding=sbol3.IUPAC_DNA_ENCODING, derived_from=derived_from, namespace=base,
        )
        component = sbol3.Component(
            identity, types, name=definition.name, sequences=[sequence],
            roles=sorted(resolved_roles(definition, mapping)), derived_from=derived_from,
            description=json.dumps(description, sort_keys=True), namespace=base,
        )
        components[definition.id] = component
        sequences[definition.id] = sequence
        doc.add([sequence, component])

    for definition in definitions:
        parent = components[definition.id]
        for occurrence in sorted(definition.occurrences, key=lambda item: item.id):
            feature = sbol3.SubComponent(
                components[occurrence.component], name=occurrence.id,
                orientation=ORIENTATION[occurrence.orientation],
                derived_from=[evidence_identity(base, item) for item in sorted(set(occurrence.evidence))],
            )
            parent.features.append(feature)
            for index, location in enumerate(occurrence.locations, 1):
                feature.locations.append(sbol3.Range(
                    sequences[definition.id], location.start, location.end, order=index,
                ))

    for category in ("parts", "plasmids"):
        doc.add(sbol3.Collection(
            f"{base}/collections/{category}", name=f"{metadata.name} {category}",
            description=f"Kit {metadata.id}, version {metadata.version}",
            members=[components[member] for member in getattr(specification.collections, category)],
            namespace=base,
        ))
    return doc
