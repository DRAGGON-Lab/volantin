"""Local, file-based entry points."""

from argparse import ArgumentParser
from pathlib import Path

from rdflib.exceptions import ParserError
from xml.sax import SAXException
import sbol3

from .compiler import compile_kit
from .constraints import read_constraints
from .discovery import analyze, infer_specification
from .ingestion import NoValidRecords, ingest
from .mapping import draft_mapping, read_mapping
from .specification import read_specification
from .validation import Issue, Validation, validate


def _discover(args) -> None:
    constraints = read_constraints(args.constraints)
    report_path = args.output_dir / "ingestion_report.md"
    specification_path = args.output_dir / "kit_specification.json"
    mapping_path = args.output_dir / "sbol_mapping.json"
    try:
        records = ingest(constraints)
    except NoValidRecords as error:
        analyze(error.ingestion, constraints).write(report_path)
        raise
    report = analyze(records, constraints)
    report.write(report_path)
    proposal = infer_specification(report, constraints)
    content = proposal.to_json(evidence_report=report_path.name)
    if specification_path.exists() and not args.force:
        if specification_path.read_text(encoding="utf-8") != content:
            raise ValueError("Existing kit_specification.json differs. Use a new output directory or --force.")
    else:
        specification_path.write_text(content, encoding="utf-8")
    if not mapping_path.exists():
        mapping_path.write_text(draft_mapping(list(constraints.roles or {})), encoding="utf-8")


def _mapping(args):
    if args.mapping is not None:
        return read_mapping(args.mapping)
    sibling = args.specification.with_name("sbol_mapping.json")
    return read_mapping(sibling) if sibling.is_file() else None


def _compile(args) -> None:
    specification = read_specification(args.specification)
    mapping = _mapping(args)
    document = compile_kit(specification, mapping)
    result = validate(document, specification, mapping=mapping)
    result.write(args.output_dir / "validation.json")
    if not result.valid:
        raise ValueError("Compilation failed validation. See validation.json.")
    # N-Triples is a subset of Turtle and pySBOL3 can serialize it in sorted order.
    document.write(args.output_dir / "kit.ttl", sbol3.SORTED_NTRIPLES)


def _validate(args) -> None:
    output = args.output_dir / "validation.json"
    try:
        specification = read_specification(args.specification)
        mapping = _mapping(args)
        document = sbol3.Document()
        document.read(args.document)
        records = ingest(read_constraints(args.constraints)) if args.constraints else None
    except (OSError, ValueError, TypeError, KeyError, SyntaxError, ParserError, SAXException) as error:
        Validation((Issue("input", str(error)),), (), {}).write(output)
        raise
    result = validate(document, specification, records, mapping=mapping)
    result.write(output)
    if not result.valid:
        raise ValueError("Validation failed. See validation.json.")


def main() -> None:
    parser = ArgumentParser(prog="volantin", description="Curate documented records as SBOL 3.")
    commands = parser.add_subparsers(dest="command", required=True)
    discover = commands.add_parser("discover", help="Inventory local records and write a draft.")
    discover.add_argument("constraints", type=Path)
    discover.add_argument("--force", action="store_true", help="Replace an existing draft.")
    discover.set_defaults(run=_discover)
    compile_command = commands.add_parser("compile", help="Compile a reviewed specification.")
    compile_command.add_argument("specification", type=Path)
    compile_command.set_defaults(run=_compile)
    validate_command = commands.add_parser("validate", help="Verify an existing SBOL archive.")
    validate_command.add_argument("document", type=Path)
    validate_command.add_argument("specification", type=Path)
    validate_command.add_argument("--constraints", type=Path, help="Verify against the original source records.")
    validate_command.set_defaults(run=_validate)
    for command in (compile_command, validate_command):
        command.add_argument("--mapping", type=Path, help="Role mapping JSON. Defaults to a sibling sbol_mapping.json.")
    for command in (discover, compile_command, validate_command):
        command.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args()
    try:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        args.run(args)
    except (OSError, ValueError, TypeError, KeyError, SyntaxError, ParserError, SAXException) as error:
        parser.exit(1, f"volantin: {error}\n")
