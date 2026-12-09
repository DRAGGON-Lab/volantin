"""Reviewable mappings from local annotation labels to SBOL role URIs."""

import json
from pathlib import Path
from typing import TypeAlias

from pydantic import HttpUrl, TypeAdapter
import sbol3

from .constraints import Text
from .specification import Component, Plasmid


RoleMapping: TypeAlias = dict[str, HttpUrl | None]
_MAPPING = TypeAdapter(dict[Text, HttpUrl | None])
_PLASMID_ROLE = sbol3.SO_NS + "0000155"

_DEFAULTS = {
    "promoter": sbol3.SO_PROMOTER,
    "ribosome_binding_site": sbol3.SO_RBS,
    "coding_sequence": sbol3.SO_CDS,
    "terminator": sbol3.SO_TERMINATOR,
    "plasmid": _PLASMID_ROLE,
    "origins_of_replication": sbol3.SO_NS + "0000296",
    "restriction_recognition_site": sbol3.SO_NS + "0001687",
    "antibiotic_resistances": None,
    "backbone": None,
    "fusion_site": None,
}


def draft_mapping(labels: list[str]) -> str:
    mapping = dict.fromkeys(labels) | _DEFAULTS
    return json.dumps(mapping, sort_keys=True, indent=2) + "\n"


def read_mapping(path: str | Path) -> RoleMapping:
    return _MAPPING.validate_json(Path(path).read_bytes())


def resolved_roles(component: Component, mapping: RoleMapping | None) -> set[str]:
    roles = {str(role) for role in component.roles}
    mapped_roles = mapping or {}
    label = component.role
    if isinstance(component, Plasmid) and label in (None, "plasmid"):
        label = "plasmid"
        if label not in mapped_roles:
            roles.add(_PLASMID_ROLE)
            return roles
    if label is not None:
        mapped = mapped_roles.get(label)
        if mapped is None:
            raise ValueError(f"{component.id}: no SBOL role is mapped for {label!r}")
        roles.add(str(mapped))
    return roles
