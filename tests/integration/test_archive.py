import json
from pathlib import Path
import subprocess
import sys

import pytest
import sbol3

import volantin as vt
from volantin.ingestion import parse_record, sequence_checksum


def run_volantin(*args):
    launcher = Path(sys.executable).with_name("volantin")
    return subprocess.run([str(launcher), *map(str, args)], capture_output=True, text=True)


def reviewed_data():
    role = "https://example.org/role/annotated_feature"
    evidence = {"roles": [role], "evidence": ["source"]}
    site = {
        "id": "feature", "name": "Synthetic location fixture", "sequence": "AAG",
        "evidence": ["source"], "roles": ["http://purl.obolibrary.org/obo/SO_0001687"],
        "enzyme": "fixture-only", "reference_provenance": ["source"],
    }
    backbone = {
        "id": "backbone", "name": "Documented parent", "sequence": "AAGCTT",
        "occurrences": [
            {"id": "first", "component": "feature", "orientation": "inline",
             "evidence": ["source"], "locations": [{"parent": "backbone", "start": 1, "end": 3}]},
            {"id": "second", "component": "feature", "orientation": "reverse_complement",
             "evidence": ["source"], "locations": [{"parent": "backbone", "start": 4, "end": 6}]},
        ],
        **evidence,
    }
    sequence = "CTTCCAAG"
    return {
        "schema_version": "1.0",
        "metadata": {"id": "demo", "name": "Demo", "version": "1", "namespace": "https://example.org/demo"},
        "sources": [{"id": "source", "filename": "sample.txt", "sha256": sequence_checksum(sequence)}],
        "parts": [], "fusion_sites": [], "restriction_recognition_sites": [site],
        "antibiotic_resistances": [], "origins_of_replication": [], "backbones": [backbone],
        "plasmids": [{
            "id": "record", "name": "Record", "sequence": sequence, "topology": "circular",
            "source_record": "source", **evidence,
            "occurrences": [
                {"id": "parent", "component": "backbone", "orientation": "inline", "evidence": ["source"],
                 "locations": [{"parent": "record", "start": 6, "end": 8},
                               {"parent": "record", "start": 1, "end": 3}]},
                {"id": "overlap", "component": "feature", "orientation": "inline", "evidence": ["source"],
                 "locations": [{"parent": "record", "start": 6, "end": 8}]},
            ],
        }],
        "collections": {"parts": ["feature", "backbone"], "plasmids": ["record"]},
    }


def test_manual_specification_compiles_and_validates(tmp_path):
    data = reviewed_data()
    path = tmp_path / "reviewed.json"
    path.write_text(json.dumps(data))
    first = run_volantin("compile", path, "--output-dir", tmp_path)
    assert first.returncode == 0, first.stderr
    document_path = tmp_path / "kit.ttl"
    original = document_path.read_bytes()
    data["plasmids"][0]["restriction_digests"] = [
        {"enzyme": "fixture-pair", "fusion_sites": ["B", "A"]},
        {"enzyme": "fixture-partial", "fusion_sites": [None, "A"]},
        {"enzyme": "fixture-unresolved", "fusion_sites": None},
    ]
    path.write_text(json.dumps(data))
    result = run_volantin("compile", path, "--output-dir", tmp_path)
    assert result.returncode == 0, result.stderr
    assert document_path.read_bytes() == original
    result = run_volantin("validate", document_path, path, "--output-dir", tmp_path)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "validation.json").read_text())
    assert report["records"]["record"]["valid"]
    assert report["records"]["record"]["exact_source_coordinates"]

    specification = vt.read_specification(path)
    doc = sbol3.Document()
    doc.read(document_path)
    backbone = doc.find("https://example.org/demo/components/backbone")
    assert {str(feature.instance_of) for feature in backbone.features} == {
        "https://example.org/demo/components/feature",
    }
    assert {feature.orientation for feature in backbone.features} == {
        sbol3.SBOL_INLINE, sbol3.SBOL_REVERSE_COMPLEMENT,
    }
    plasmid = doc.find("https://example.org/demo/components/record")
    plasmid.features.clear()
    result = vt.validate(doc, specification)
    assert not result.valid
    assert result.records["record"]["exact_source_coordinates"]

    sequence = doc.find("https://example.org/demo/sequences/record")
    sequence.elements = "CCAAGCTT"
    result = vt.validate(doc, specification)
    assert not result.records["record"]["exact_source_coordinates"]
    assert result.records["record"]["circular_rotation_equivalent"]


def test_discover_writes_reviewable_source_evidence(tmp_path):
    records = tmp_path / "records"
    records.mkdir()
    (records / "sample.txt").write_text("aAcg\n")
    (records / "skip.bin").touch()
    constraints = tmp_path / "kit_constraints.json"
    constraints.write_text(json.dumps({
        "schema_version": "1.0", "input": {"path": "records"},
        "restriction_enzymes": [], "fusion_sites": [],
    }))
    result = run_volantin("discover", constraints, "--output-dir", tmp_path)
    assert result.returncode == 0, result.stderr
    report = (tmp_path / "ingestion_report.md").read_text()
    appendix = json.loads(report.split("```json\n", 1)[1].split("\n```", 1)[0])
    assert appendix["records"][0]["sequence"] == "AACG"
    assert appendix["inventory"][1]["status"] == "skipped"
    draft = vt.read_specification(tmp_path / "kit_specification.json")
    assert draft.plasmids[0].sequence == "AACG"
    assert draft.plasmids[0].id == "sample"
    plan = json.loads((tmp_path / "kit_specification.json").read_text())
    assert plan["evidence_report"] == "ingestion_report.md"
    assert list(plan).index("plasmid_count") == list(plan).index("evidence_report") + 1
    assert plan["plasmid_count"] == 1
    assert "sources" not in plan
    plasmid = plan["plasmids"][0]
    assert "name" not in plasmid and "role" not in plasmid
    assert plasmid["source_record"] == "sample.txt"
    assert "plasmid_sequence" not in plasmid
    assert "documented_features" not in plasmid
    assert "restriction_digests" not in plasmid
    assert plasmid["components"] == []

    digests = [
        {"enzyme": "fixture-pair", "fusion_sites": ["B", "A"]},
        {"enzyme": "fixture-partial", "fusion_sites": ["A", None]},
        {"enzyme": "fixture-unresolved", "fusion_sites": None},
    ]
    plasmid["restriction_digests"] = digests
    annotated_path = tmp_path / "annotated.json"
    annotated_path.write_text(json.dumps(plan))
    annotated_draft = vt.read_specification(annotated_path)
    assert annotated_draft.plasmids[0].sequence == "AACG"
    assert annotated_draft.sources[0].sha256 == sequence_checksum("AACG")
    annotated_draft.write(annotated_path)
    serialized = json.loads(annotated_path.read_text())["plasmids"][0]
    assert serialized["restriction_digests"] == digests

    mapping = tmp_path / "sbol_mapping.json"
    assert vt.read_mapping(mapping)["plasmid"] is not None
    assert "part_insert" not in vt.read_mapping(mapping)
    mapping.write_text('{"plasmid":"https://example.org/reviewed-plasmid"}')
    assert run_volantin("discover", constraints, "--output-dir", tmp_path).returncode == 0
    assert "reviewed-plasmid" in mapping.read_text()
    with pytest.raises(ValueError, match="curation"):
        vt.compile_kit(draft)
    (tmp_path / "ingestion_report.md").write_text(
        report.replace('"sequence": "AACG"', '"sequence": "ACCG"')
    )
    with pytest.raises(ValueError, match="inconsistent checksum"):
        vt.read_specification(tmp_path / "kit_specification.json")


def test_sbol_input_uses_target_and_its_associated_sequence(tmp_path):
    specification = vt.KitSpecification.model_validate_json(json.dumps(reviewed_data()))
    doc = vt.compile_kit(specification)
    path = tmp_path / "source.ttl"
    doc.write(path, sbol3.SORTED_NTRIPLES)
    parsed = parse_record(path)
    assert parsed.original_id.endswith("/record")
    assert parsed.sequence == "CTTCCAAG"
    assert len(parsed.annotations) == 2


@pytest.mark.parametrize(("change", "message"), [
    ("duplicate", "Duplicate component"),
    ("unknown", "Unknown component"),
    ("evidence", "unknown evidence"),
])
def test_reviewed_references_are_checked(change, message):
    data = reviewed_data()
    if change == "duplicate":
        data["backbones"].append(data["backbones"][0])
    elif change == "unknown":
        data["plasmids"][0]["occurrences"][0]["component"] = "missing"
    else:
        data["plasmids"][0]["evidence"] = ["missing"]
    with pytest.raises(ValueError, match=message):
        vt.KitSpecification.model_validate_json(json.dumps(data))


def test_circular_source_is_rechecked_independently(tmp_path):
    records = tmp_path / "records"
    records.mkdir()
    (records / "sample.txt").write_text("CTTCCAAG")
    constraints = vt.KitConstraints(
        schema_version="1.0", input={"path": str(records)}, restriction_enzymes=[], fusion_sites=[]
    )
    ingestion = vt.ingest(constraints)
    data = reviewed_data()
    source = ingestion.records[0].id
    data["sources"].append({"id": source, "filename": "sample.txt",
                            "sha256": ingestion.records[0].sha256})
    data["plasmids"][0]["source_record"] = source
    specification = vt.KitSpecification.model_validate_json(json.dumps(data))
    doc = vt.compile_kit(specification)
    assert vt.validate(doc, specification, ingestion).valid
    (records / "sample.txt").write_text("CTTCCAAT")
    result = vt.validate(doc, specification, vt.ingest(constraints))
    assert any(issue.code == "source_record" for issue in result.errors)
    assert not result.records["record"]["exact_source_coordinates"]


def test_nested_component_plan_and_role_mapping(tmp_path):
    data = reviewed_data()
    plasmid = data["plasmids"][0]
    plasmid["id"] = "2 Example (record)"
    data["collections"]["plasmids"] = [plasmid["id"]]
    for occurrence in plasmid["occurrences"]:
        for location in occurrence["locations"]:
            location["parent"] = plasmid["id"]
    data["backbones"][0]["roles"] = []
    data["backbones"][0]["role"] = "documented_parent"
    specification = vt.KitSpecification.model_validate_json(json.dumps(data))
    path = tmp_path / "kit_specification.json"
    specification.write(path)
    plan = json.loads(path.read_text())
    assert plan["schema_version"] == "2.0"
    assert "backbones" not in plan
    parent = plan["plasmids"][0]["components"][0]["component"]
    assert parent["sequence"] == "AAGCTT"
    assert parent["role"] == "documented_parent"
    assert parent["components"][0]["component"]["id"] == "feature"
    assert parent["components"][1]["component"] == "feature"
    assert plan["plasmids"][0]["components"][1]["component"] == "feature"

    failure = run_volantin("compile", path, "--output-dir", tmp_path)
    assert failure.returncode and "no SBOL role is mapped" in failure.stderr
    (tmp_path / "sbol_mapping.json").write_text(json.dumps({
        "documented_parent": "https://example.org/parent",
        "plasmid": "https://example.org/reviewed-plasmid",
    }))
    result = run_volantin("compile", path, "--output-dir", tmp_path)
    assert result.returncode == 0, result.stderr
    result = run_volantin("validate", tmp_path / "kit.ttl", path, "--output-dir", tmp_path)
    assert result.returncode == 0, result.stderr
    document = sbol3.Document()
    document.read(tmp_path / "kit.ttl")
    assert list(document.find("https://example.org/demo/components/backbone").roles) == [
        "https://example.org/parent",
    ]
    collection = document.find("https://example.org/demo/collections/plasmids")
    converted = document.find(str(collection.members[0]))
    assert converted.name == plasmid["id"]
    assert "https://example.org/reviewed-plasmid" in converted.roles
