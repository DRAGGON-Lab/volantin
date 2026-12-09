from dataclasses import FrozenInstanceError
from hashlib import sha256

import pytest

from volantin import KitConstraints
from volantin.ingestion import NoValidRecords, ingest, parse_record


def constraints(path):
    return KitConstraints(
        schema_version="1.0", input={"path": str(path)}, restriction_enzymes=[], fusion_sites=[]
    )


def test_inventory_preserves_sequence_and_reasons(tmp_path):
    (tmp_path / "ok.fa").write_text(">source Example\na t\nCc\n")
    (tmp_path / "bad.txt").write_text("ANT")
    (tmp_path / "multiple.fa").write_text(">one\nAT\n>two\nAG\n")
    (tmp_path / "other.bin").touch()
    result = ingest(constraints(tmp_path))
    record, = result.records
    assert record.sequence == "ATCC"
    assert record.sha256 == sha256(b"ATCC").hexdigest()
    assert record.metadata["description"] == "source Example"
    assert [file.status for file in result.files] == ["rejected", "rejected", "accepted", "skipped"]
    with pytest.raises(FrozenInstanceError):
        record.sequence = "AAAA"


def test_empty_ingestion_preserves_inventory(tmp_path):
    (tmp_path / "other.bin").touch()
    with pytest.raises(NoValidRecords) as error:
        ingest(constraints(tmp_path))
    assert error.value.ingestion.files[0].filename == "other.bin"


def test_explicit_linear_sequence_conflicts(tmp_path):
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    path = tmp_path / "linear.gb"
    record = SeqRecord(Seq("ACGT"), id="linear",
                       annotations={"molecule_type": "DNA", "topology": "linear"})
    SeqIO.write(record, path, "genbank")
    with pytest.raises(ValueError, match="Topology conflict"):
        parse_record(path)


def test_malformed_sbol_does_not_hide_other_files(tmp_path):
    (tmp_path / "bad.ttl").write_text("@prefix broken")
    (tmp_path / "valid.txt").write_text("ACGT")
    result = ingest(constraints(tmp_path))
    first, second = result.files
    assert first.status == "rejected"
    assert first.reason
    assert second.status == "accepted"


def test_genbank_feature_metadata_remains_available(tmp_path):
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    path = tmp_path / "sample.gbk"
    record = SeqRecord(
        Seq("CTTCCAAG"), id="sample", name="Source",
        annotations={"molecule_type": "DNA", "topology": "circular"},
    )
    record.features.append(SeqFeature(
        CompoundLocation([SimpleLocation(5, 8, strand=1), SimpleLocation(0, 3, strand=1)]),
        type="misc_feature", qualifiers={"note": ["Documented origin-crossing location"]},
    ))
    SeqIO.write(record, path, "genbank")
    parsed = parse_record(path)
    feature, = parsed.annotations
    assert feature["qualifiers"] == record.features[0].qualifiers
    assert [(item["start"], item["end"]) for item in feature["ranges"]] == [(6, 8), (1, 3)]
    assert parsed.sequence == "CTTCCAAG"
