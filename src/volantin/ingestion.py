"""Parse local records while preserving their original coordinate frame."""

from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from xml.sax import SAXException

from Bio import SeqIO
from Bio.SeqFeature import UnknownPosition
from rdflib.exceptions import ParserError
import sbol3
from sbol_utilities.sequence import unambiguous_dna_sequence

from .constraints import KitConstraints


_FORMATS = {
    ".gb": "genbank", ".gbk": "genbank", ".genbank": "genbank",
    ".fa": "fasta", ".fas": "fasta", ".fasta": "fasta", ".fna": "fasta",
    ".sbol": "sbol", ".ttl": "sbol", ".nt": "sbol", ".rdf": "sbol", ".xml": "sbol",
    ".txt": "text", ".dna": "text",
}


@dataclass(frozen=True)
class Record:
    id: str
    filename: str
    format: str
    original_id: str
    name: str | None
    sequence: str
    sha256: str
    _annotations: str
    _metadata: str
    topology: str = "circular"

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def annotations(self) -> list[dict]:
        return json.loads(self._annotations)

    @property
    def metadata(self) -> dict:
        return json.loads(self._metadata)

    def as_evidence(self) -> dict:
        return {
            "id": self.id, "filename": self.filename, "format": self.format,
            "original_id": self.original_id, "name": self.name, "sequence": self.sequence,
            "sha256": self.sha256, "length": self.length, "topology": self.topology,
            "annotations": self.annotations, "metadata": self.metadata,
        }


@dataclass(frozen=True)
class FileResult:
    filename: str
    status: str
    reason: str | None = None


@dataclass(frozen=True)
class Ingestion:
    records: tuple[Record, ...]
    files: tuple[FileResult, ...]


class NoValidRecords(ValueError):
    def __init__(self, ingestion: Ingestion):
        self.ingestion = ingestion
        super().__init__("No valid records remain")


def scan_directory(path: str | Path) -> list[Path]:
    return sorted(
        (file for file in Path(path).iterdir() if file.is_file()),
        key=lambda file: file.name,
    )


def detect_format(path: str | Path) -> str | None:
    return _FORMATS.get(Path(path).suffix.lower())


def validate_sequence(sequence: str) -> None:
    if not sequence or not sequence.isascii() or not unambiguous_dna_sequence(sequence):
        raise ValueError("Expected nonempty DNA using only A, C, G and T")


def normalize_sequence(sequence: str) -> str:
    stripped = "".join(sequence.split())
    validate_sequence(stripped)
    return stripped.upper()


def sequence_checksum(sequence: str) -> str:
    return sha256(sequence.encode("ascii")).hexdigest()


def _seqio_record(raw: str, format_name: str) -> tuple:
    record = SeqIO.read(StringIO(raw), format_name)
    annotations = []
    for feature in record.features:
        location = feature.location
        annotations.append({
            "type": feature.type, "id": feature.id, "qualifiers": feature.qualifiers,
            "location": str(location) if location is not None else None,
            "operator": getattr(location, "operator", None),
            "ranges": [
                {"start": None if isinstance(part.start, UnknownPosition) else int(part.start) + 1,
                 "end": None if isinstance(part.end, UnknownPosition) else int(part.end),
                 "strand": part.strand,
                 "source_start": repr(part.start), "source_end": repr(part.end),
                 "reference": part.ref, "reference_db": part.ref_db}
                for part in (location.parts if location is not None else [])
            ],
        })
    name = record.name if record.name != "<unknown name>" else None
    return (record.id, name, str(record.seq), record.annotations.get("topology"), annotations,
            {"description": record.description, "annotations": record.annotations,
             "dbxrefs": record.dbxrefs})


def _sbol_record(path: Path, raw: str) -> tuple:
    format_name = {
        ".nt": sbol3.NTRIPLES, ".ttl": sbol3.TURTLE, ".xml": sbol3.RDF_XML,
        ".rdf": sbol3.RDF_XML,
    }.get(path.suffix.lower(), sbol3.RDF_XML if raw.lstrip().startswith(("<?xml", "<rdf:RDF")) else sbol3.TURTLE)
    doc = sbol3.Document()
    doc.read_string(raw, format_name)
    components = [obj for obj in doc.objects if isinstance(obj, sbol3.Component)]
    nested = {
        str(feature.instance_of)
        for component in components for feature in component.features
        if isinstance(feature, sbol3.SubComponent)
    }
    roots = [
        component for component in components
        if component.identity not in nested and sbol3.SBO_DNA in component.types
    ]
    selected = [component for component in roots if sbol3.SO_CIRCULAR in component.types]
    targets = selected or roots
    if len(targets) != 1:
        raise ValueError("SBOL target is unresolved: expected one unambiguous DNA component")
    target = targets[0]
    sequences = [doc.find(str(identity)) for identity in target.sequences]
    if (len(sequences) != 1 or not isinstance(sequences[0], sbol3.Sequence)
            or sequences[0].encoding != sbol3.IUPAC_DNA_ENCODING):
        raise ValueError("SBOL target is unresolved: expected one associated DNA sequence")
    topology = "linear" if sbol3.SO_LINEAR in target.types else (
        "circular" if sbol3.SO_CIRCULAR in target.types else None
    )
    annotations = [
        {"id": feature.identity, "roles": list(map(str, feature.roles)),
         "orientation": str(feature.orientation) if feature.orientation else None,
         "component": str(feature.instance_of) if isinstance(feature, sbol3.SubComponent) else None,
         "locations": [
             {"sequence": str(location.sequence), "start": getattr(location, "start", None),
              "end": getattr(location, "end", None), "order": location.order,
              "orientation": str(location.orientation) if location.orientation else None}
             for location in getattr(feature, "locations", [])
         ]}
        for feature in target.features
    ]
    return (target.identity, target.name, sequences[0].elements or "", topology, annotations,
            {"roles": list(map(str, target.roles)), "types": list(map(str, target.types)),
             "original_sbol": raw})


def parse_record(path: str | Path, format_name: str | None = None) -> Record:
    path = Path(path)
    format_name = format_name or detect_format(path)
    if format_name not in _FORMATS.values():
        raise ValueError(f"Unsupported input format: {path.suffix or '(no extension)'}")
    raw = path.read_text(encoding="utf-8")
    if format_name == "sbol":
        parsed = _sbol_record(path, raw)
    elif format_name == "text":
        parsed = (path.stem, None, raw, None, [], {})
    else:
        parsed = _seqio_record(raw, format_name)
    original_id, name, sequence, topology, annotations, metadata = parsed
    if topology and topology.lower() == "linear":
        raise ValueError("Topology conflict: input explicitly declares linear DNA")
    metadata["declared_topology"] = topology
    sequence = normalize_sequence(sequence)
    record_id = "record_" + sha256(f"{path.name}\0{original_id}".encode()).hexdigest()
    for index, annotation in enumerate(annotations, 1):
        annotation["evidence_id"] = f"{record_id}/annotation/{index}"
    return Record(
        record_id, path.name, format_name, original_id, name, sequence,
        sequence_checksum(sequence), json.dumps(annotations, sort_keys=True, default=str),
        json.dumps(metadata, sort_keys=True, default=str),
    )


def ingest(constraints: KitConstraints) -> Ingestion:
    records, files = [], []
    for path in scan_directory(constraints.input.path):
        format_name = detect_format(path)
        if format_name is None:
            files.append(FileResult(path.name, "skipped", "Unsupported file format"))
            continue
        try:
            record = parse_record(path, format_name)
        except (OSError, ValueError, TypeError, KeyError, SyntaxError, ParserError, SAXException) as error:
            files.append(FileResult(path.name, "rejected", str(error)))
        else:
            records.append(record)
            files.append(FileResult(path.name, "accepted"))
    result = Ingestion(tuple(records), tuple(files))
    if not records:
        raise NoValidRecords(result)
    return result
