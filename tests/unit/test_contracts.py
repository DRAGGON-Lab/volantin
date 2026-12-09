import json
from pathlib import Path

import pytest
from pydantic import ValidationError

from volantin import KitConstraints, read_constraints
from volantin.plan import CreationPlan
from volantin.specification import RestrictionDigest


def test_relative_input_and_optional_fields(tmp_path):
    path = tmp_path / "constraints.json"
    path.write_text('{"schema_version":"1.0","input":{"path":"records"},'
                    '"restriction_enzymes":[],"fusion_sites":[]}')
    result = read_constraints(path)
    assert result.input.path == str(tmp_path / "records")
    assert result.origins_of_replication is None


@pytest.mark.parametrize(
    ("patch", "message"),
    [
        ({"schema_version": "2"}, "1.0"),
        ({"roles": {"example": [["A", "B"]]}}, "unknown fusion sites"),
        ({"fusion_sites": [{"id": "A", "sequence": "AN"}]}, "pattern"),
        ({"fusion_sites": [{"id": "A", "sequence": "AA"}] * 2}, "Duplicate identifier"),
    ],
)
def test_invalid_constraints(patch, message):
    data = {"schema_version": "1.0", "input": {"path": "records"},
            "restriction_enzymes": [], "fusion_sites": []}
    with pytest.raises(ValidationError, match=message):
        KitConstraints.model_validate_json(json.dumps(data | patch))


@pytest.mark.parametrize(("name", "model"), [
    ("kit_constraints", KitConstraints), ("kit_specification", CreationPlan),
])
def test_checked_in_schema(name, model):
    schema_dir = Path(__file__).resolve().parents[2] / "schemas"
    assert json.loads((schema_dir / f"{name}.schema.json").read_text()) == model.model_json_schema()


@pytest.mark.parametrize("sites", [["A"], ["A", "B", "C"], "A"])
def test_restriction_digest_requires_two_positions_or_null(sites):
    with pytest.raises(ValidationError, match="fusion_sites"):
        RestrictionDigest.model_validate_json(json.dumps({
            "enzyme": "fixture-only", "fusion_sites": sites,
        }))
