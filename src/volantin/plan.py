"""The nested on-disk creation plan and its conversion to the SBOL graph."""

import json
from pathlib import Path
from typing import Annotated, Literal

from pydantic import Field, HttpUrl, model_validator

from .constraints import Contract, DNA, Text
from .specification import (
    Collections, Component, Identifier, KitSpecification, Metadata, Orientation, RestrictionDigest,
    SourceEvidence,
)


Category = Literal[
    "parts", "fusion_sites", "restriction_recognition_sites",
    "antibiotic_resistances", "origins_of_replication", "backbones",
]
_CATEGORIES = ("parts", "fusion_sites", "restriction_recognition_sites",
               "antibiotic_resistances", "origins_of_replication", "backbones")
Position = Annotated[int, Field(ge=1)]


class Location(Contract):
    start: Position
    end: Position


class Child(Contract):
    id: Identifier
    component: "Text | Definition"
    locations: Annotated[list[Location], Field(min_length=1)]
    orientation: Orientation
    evidence: list[Text]


class Definition(Contract):
    id: Text
    name: Text
    sequence: DNA
    role: Text | None = None
    roles: list[HttpUrl] = Field(default_factory=list)
    evidence: list[Text]
    components: list[Child] = Field(default_factory=list)
    aliases: list[Text] = Field(default_factory=list)
    category: Category = "parts"
    enzyme: Text | None = None
    reference_motif: Text | None = None
    reference_provenance: list[Text] = Field(default_factory=list)


class PlasmidPlan(Contract):
    id: Text
    source_record: Text
    components: list[Child]
    name: Text | None = None
    role: Text | None = None
    roles: list[HttpUrl] = Field(default_factory=list)
    plasmid_sequence: DNA | None = None
    evidence: list[Text] = Field(default_factory=list)
    aliases: list[Text] = Field(default_factory=list)
    restriction_digests: list[RestrictionDigest] = Field(default_factory=list)


class CreationPlan(Contract):
    schema_version: Literal["2.0"]
    metadata: Metadata | None
    evidence_report: Text | None = None
    plasmid_count: Annotated[int, Field(ge=0)] | None = None
    plasmids: list[PlasmidPlan]
    additional_components: list[Definition] = Field(default_factory=list)
    sources: list[SourceEvidence] = Field(default_factory=list)
    collections: Collections | None = None
    unresolved: list[Text] = Field(default_factory=list)

    @model_validator(mode="after")
    def check_plasmid_count(self) -> "CreationPlan":
        if self.plasmid_count is not None and self.plasmid_count != len(self.plasmids):
            raise ValueError("plasmid_count must match the length of plasmids")
        return self


def write_plan(specification: KitSpecification, evidence_report: str | None) -> str:
    definitions = {
        item.id: (category, item) for category in _CATEGORIES
        for item in getattr(specification, category)
    }
    emitted = set()
    sources = {item.id: item for item in specification.sources}

    def definition(component_id: str) -> dict:
        category, item = definitions[component_id]
        emitted.add(component_id)
        body = fields(item)
        if category != "parts":
            body["category"] = category
        return body

    def fields(item: Component) -> dict:
        body = item.model_dump(
            mode="json", exclude_defaults=True, exclude_none=True,
            exclude={"occurrences", "sequence_length", "documented_features", "restriction_digests"},
        )
        if item.occurrences:
            body["components"] = children(item)
        return body

    def children(item: Component) -> list[dict]:
        result = []
        for occurrence in item.occurrences:
            child = occurrence.model_dump(mode="json", exclude={"preview"})
            for location in child["locations"]:
                del location["parent"]
            target = occurrence.component
            if target in definitions and target not in emitted:
                child["component"] = definition(target)
            result.append(child)
        return result

    plasmids = []
    for item in specification.plasmids:
        entry = fields(item)
        if item.restriction_digests:
            entry["restriction_digests"] = [
                digest.model_dump(mode="json") for digest in item.restriction_digests
            ]
        del entry["topology"]
        del entry["name"]
        if entry.get("role") == "plasmid":
            del entry["role"]
        sequence = entry.pop("sequence")
        if evidence_report is None:
            entry["plasmid_sequence"] = sequence
        elif filename := sources[item.source_record].filename:
            entry["source_record"] = filename
        entry.setdefault("components", [])
        if entry.get("evidence") == [item.source_record]:
            del entry["evidence"]
        plasmids.append(entry)
    extra = [definition(item) for item in definitions if item not in emitted]
    plan = {
        "schema_version": "2.0",
        "metadata": specification.metadata.model_dump(mode="json") if specification.metadata else None,
    }
    if evidence_report:
        plan["evidence_report"] = evidence_report
    elif specification.sources:
        plan["sources"] = [source.model_dump(mode="json", exclude_none=True)
                           for source in specification.sources]
    plan["plasmid_count"] = len(plasmids)
    plan["plasmids"] = plasmids
    if extra:
        plan["additional_components"] = extra
    if (specification.collections.parts != list(definitions)
            or specification.collections.plasmids != [item.id for item in specification.plasmids]):
        plan["collections"] = specification.collections.model_dump()
    if specification.unresolved:
        plan["unresolved"] = specification.unresolved
    content = json.dumps(plan, indent=2, ensure_ascii=False) + "\n"
    CreationPlan.model_validate_json(content)
    return content


def load_plan(plan: CreationPlan, path: Path) -> KitSpecification:
    from .evidence import read_report_evidence

    records, report_sources = (
        read_report_evidence(path.parent / plan.evidence_report) if plan.evidence_report else ({}, {})
    )
    sources = {entry.id: entry for entry in plan.sources}
    if len(sources) != len(plan.sources) or sources.keys() & report_sources.keys():
        raise ValueError("Duplicate evidence identifier")
    used_evidence = set()
    report_filenames = {report_sources[key].filename: key for key in records}
    reusable = {category: [] for category in _CATEGORIES}

    def flatten(item: Definition | PlasmidPlan) -> dict:
        body = item.model_dump(mode="json", exclude={"components", "category"})
        used_evidence.update(item.evidence)
        occurrences = []
        for child in item.components:
            target = child.component
            if isinstance(target, Definition):
                reusable[target.category].append(flatten(target))
            occurrence = child.model_dump(mode="json", exclude={"component"})
            occurrence["component"] = target.id if isinstance(target, Definition) else target
            for location in occurrence["locations"]:
                location["parent"] = item.id
            used_evidence.update(child.evidence)
            occurrences.append(occurrence)
        body["occurrences"] = occurrences
        if isinstance(item, Definition) and item.category != "restriction_recognition_sites":
            if item.enzyme or item.reference_motif or item.reference_provenance:
                raise ValueError(f"{item.id}: recognition metadata needs a recognition-site category")
            for key in ("enzyme", "reference_motif", "reference_provenance"):
                del body[key]
        return body

    plasmids = []
    for item in plan.plasmids:
        body = flatten(item)
        source_id = item.source_record
        if source_id not in sources and source_id not in records:
            source_id = report_filenames.get(source_id, source_id)
        sequence = body.pop("plasmid_sequence")
        if sequence is None:
            if source_id not in records:
                raise ValueError(f"{item.id}: source sequence is missing")
            sequence = records[source_id]
        used_evidence.add(source_id)
        body.update(
            name=item.name or item.id, sequence=sequence, topology="circular",
            source_record=source_id, evidence=item.evidence or [source_id],
        )
        plasmids.append(body)
    for item in plan.additional_components:
        reusable[item.category].append(flatten(item))
    for site in reusable["restriction_recognition_sites"]:
        used_evidence.update(site["reference_provenance"])
    sources.update({key: record for key, record in report_sources.items() if key in used_evidence})
    collections = plan.collections or Collections(
        parts=[item["id"] for items in reusable.values() for item in items],
        plasmids=[item.id for item in plan.plasmids],
    )
    return KitSpecification.model_validate_json(json.dumps({
        "schema_version": "1.0",
        "metadata": plan.metadata.model_dump(mode="json") if plan.metadata else None,
        "sources": [item.model_dump(mode="json") for item in sources.values()],
        "plasmids": plasmids,
        "collections": collections.model_dump(),
        "unresolved": plan.unresolved,
        **reusable,
    }))
