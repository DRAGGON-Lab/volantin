"""Curated archival graph and its evidence references."""

import json
from pathlib import Path
from typing import Annotated, Literal

from pydantic import AliasChoices, Field, HttpUrl, model_validator

from .constraints import Contract, DNA, SchemaVersion, Text


Identifier = Annotated[str, Field(pattern=r"^[A-Za-z_][A-Za-z0-9_]*$")]
Checksum = Annotated[str, Field(pattern=r"^[0-9a-f]{64}$")]
Orientation = Literal["inline", "reverse_complement"]


class Metadata(Contract):
    id: Identifier
    name: Text
    version: Text
    namespace: HttpUrl

    @model_validator(mode="after")
    def check_namespace(self) -> "Metadata":
        if self.namespace.query is not None or self.namespace.fragment is not None:
            raise ValueError("Namespace must have no query or fragment")
        return self


class SourceEvidence(Contract):
    id: Text
    uri: HttpUrl | None = None
    filename: Text | None = None
    original_record_id: Text | None = None
    sha256: Checksum | None = None


class Range(Contract):
    parent: Text
    start: Annotated[int, Field(ge=1)]
    end: Annotated[int, Field(ge=1)]


class ComponentPreview(Contract):
    sequence: DNA
    sequence_length: int
    role: Text | None = None
    roles: list[HttpUrl]
    components: list[Text]


class Occurrence(Contract):
    id: Identifier
    component: Text
    locations: Annotated[list[Range], Field(min_length=1)]
    orientation: Orientation
    evidence: Annotated[list[Text], Field(min_length=1)]
    preview: ComponentPreview | None = None


class Component(Contract):
    id: Text
    name: Text
    role: Text | None = None
    roles: list[HttpUrl] = Field(default_factory=list)
    sequence: DNA
    sequence_length: int | None = None
    evidence: Annotated[list[Text], Field(min_length=1)]
    aliases: list[Text] = Field(default_factory=list)
    occurrences: list[Occurrence] = Field(
        default_factory=list, validation_alias=AliasChoices("components", "occurrences"),
        serialization_alias="components",
    )

    @model_validator(mode="after")
    def calculate_length(self) -> "Component":
        self.sequence_length = len(self.sequence)
        return self


class RecognitionSite(Component):
    enzyme: Text
    reference_motif: Text | None = None
    reference_provenance: Annotated[list[Text], Field(min_length=1)]


class DocumentedFeature(Contract):
    evidence: Text
    kind: Text | None = None
    label: Text | None = None


class RestrictionDigest(Contract):
    enzyme: Text
    fusion_sites: tuple[Text | None, Text | None] | None


class Plasmid(Component):
    sequence: DNA = Field(
        validation_alias=AliasChoices("plasmid_sequence", "sequence"),
        serialization_alias="plasmid_sequence",
    )
    sequence_length: int | None = Field(
        None, validation_alias=AliasChoices("plasmid_sequence_length", "sequence_length"),
        serialization_alias="plasmid_sequence_length",
    )
    topology: Literal["circular"]
    source_record: Text
    documented_features: list[DocumentedFeature] = Field(default_factory=list)
    restriction_digests: list[RestrictionDigest] = Field(default_factory=list)


class Collections(Contract):
    parts: list[Text]
    plasmids: list[Text]


class KitSpecification(Contract):
    schema_version: SchemaVersion
    metadata: Metadata | None
    sources: list[SourceEvidence]
    parts: list[Component]
    fusion_sites: list[Component]
    restriction_recognition_sites: list[RecognitionSite]
    antibiotic_resistances: list[Component]
    origins_of_replication: list[Component]
    backbones: list[Component]
    plasmids: list[Plasmid]
    collections: Collections
    unresolved: list[Text] = Field(default_factory=list)

    @property
    def reusable(self) -> list[Component]:
        return [
            *self.parts, *self.fusion_sites, *self.restriction_recognition_sites,
            *self.antibiotic_resistances, *self.origins_of_replication, *self.backbones,
        ]

    @model_validator(mode="after")
    def check_references(self) -> "KitSpecification":
        sources = {source.id: source for source in self.sources}
        components = [*self.reusable, *self.plasmids]
        definitions = {component.id: component for component in components}
        if len(sources) != len(self.sources) or len(definitions) != len(components):
            raise ValueError("Duplicate component or evidence identifier")
        for component in components:
            evidence = set(component.evidence)
            if isinstance(component, Plasmid):
                evidence.add(component.source_record)
                evidence.update(feature.evidence for feature in component.documented_features)
            if isinstance(component, RecognitionSite):
                evidence.update(component.reference_provenance)
            occurrence_ids = set()
            for occurrence in component.occurrences:
                if occurrence.id in occurrence_ids:
                    raise ValueError(f"Duplicate occurrence {component.id}/{occurrence.id}")
                occurrence_ids.add(occurrence.id)
                if occurrence.component not in definitions:
                    raise ValueError(f"Unknown component {occurrence.component}")
                if any(location.parent != component.id for location in occurrence.locations):
                    raise ValueError(f"Wrong coordinate frame for {component.id}/{occurrence.id}")
                evidence.update(occurrence.evidence)
            if unknown := evidence - sources.keys():
                raise ValueError(f"{component.id} references unknown evidence: {sorted(unknown)}")
        for actual, allowed in (
            (self.collections.parts, self.reusable),
            (self.collections.plasmids, self.plasmids),
        ):
            if len(actual) != len(set(actual)) or set(actual) - {item.id for item in allowed}:
                raise ValueError("Duplicate or invalid collection member")
        return self

    def to_json(self, *, evidence_report: str | None = None) -> str:
        from .plan import write_plan

        snapshot = KitSpecification.model_validate_json(self.model_dump_json())
        return write_plan(snapshot, evidence_report)

    def write(self, path: str | Path) -> None:
        Path(path).write_text(self.to_json(), encoding="utf-8")


def read_specification(path: str | Path) -> KitSpecification:
    from .plan import CreationPlan, load_plan

    path = Path(path)
    raw = path.read_bytes()
    data = json.loads(raw)
    if isinstance(data, dict) and data.get("schema_version") == "2.0":
        return load_plan(CreationPlan.model_validate_json(raw), path)
    return KitSpecification.model_validate_json(raw)
