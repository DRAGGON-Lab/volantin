"""Human-authored, versioned input constraints."""

from pathlib import Path
from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, HttpUrl, model_validator


Text = Annotated[str, Field(min_length=1, pattern=r"\S")]
DNA = Annotated[str, Field(pattern=r"^[ACGT]+$")]
SchemaVersion = Literal["1.0"]


class Contract(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)


class Input(Contract):
    path: Text


class FeatureDefinition(Contract):
    id: Text
    sequence: Annotated[str, Field(pattern=r"^[ACGTacgt]+$")]
    name: Text | None = None

    @property
    def display_name(self) -> str:
        return self.name or self.id


class AnnotatedFeature(FeatureDefinition):
    keywords: list[Text] | None = None


class KitConstraints(Contract):
    schema_version: SchemaVersion
    source: HttpUrl | None = None
    input: Input
    restriction_enzymes: list[Text]
    fusion_sites: list[FeatureDefinition]
    roles: dict[Text, list[tuple[Text, Text]]] | None = None
    antibiotic_resistances: list[AnnotatedFeature] | None = None
    origins_of_replication: list[AnnotatedFeature] | None = None

    @model_validator(mode="after")
    def check_references(self) -> "KitConstraints":
        for category in ("fusion_sites", "antibiotic_resistances", "origins_of_replication"):
            ids = [feature.id for feature in getattr(self, category) or []]
            if len(ids) != len(set(ids)):
                raise ValueError(f"Duplicate identifier in {category}")
        known = {site.id for site in self.fusion_sites}
        for role, pairs in (self.roles or {}).items():
            for pair in pairs:
                unknown = set(pair) - known
                if unknown:
                    raise ValueError(f"{role} references unknown fusion sites: {sorted(unknown)}")
        return self


def read_constraints(path: str | Path) -> KitConstraints:
    path = Path(path)
    constraints = KitConstraints.model_validate_json(path.read_bytes())
    constraints.input.path = str((path.parent / constraints.input.path).resolve())
    return constraints
