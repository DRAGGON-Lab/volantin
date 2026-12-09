# volantin

Elevate your Kit

Volantin is a DRAGGON Lab Python library and CLI for curating documented
genetic records as SBOL 3 collections. It is distributed under the MIT license.

## Local workflow

Install with `uv sync --locked` using Python 3.11 or 3.12. Provide a
`kit_constraints.json` next to a directory of local records. A minimal
constraints file looks like this.

```json
{
  "schema_version": "1.0",
  "input": {"path": "records"},
  "restriction_enzymes": [],
  "fusion_sites": []
}
```

Run discovery to write `ingestion_report.md`, a draft
`kit_specification.json`, and `sbol_mapping.json`. GenBank, FASTA, plain DNA text and local SBOL 3 files
are supported. File extensions select the parser. The input directory is
scanned one level deep.

```sh
uv run volantin discover kit_constraints.json --output-dir review
```

Review the report and edit the specification. Supply kit metadata, roles and
documented component occurrences, then remove the entries in `unresolved`
as you resolve them. You can also author a specification directly against the
[schema](schemas/kit_specification.schema.json).

The plan lists `plasmid_count` before the plasmids. Each plasmid uses the input
filename stem as its ID and holds its reviewed children in `components`.
Conversion uses that ID as the SBOL name and applies the plasmid role implicitly.
The first occurrence of a reusable child embeds
its definition. Later occurrences reference it by ID. Location coordinates
are relative to the component that contains the occurrence.

The discovered plan references the ingestion report for source sequences,
checksums and evidence. Keep the report beside the plan. A manually authored
plan can supply `plasmid_sequence` and `sources` directly.

Review the local role labels in `sbol_mapping.json` before conversion. Each
value is a role URI or `null` for an unresolved mapping. PySBOL3's
`SO_PROMOTER` constant, for example, is written as the URI it represents.
Compile and validate look for this file next to the specification, or accept an
explicit `--mapping` path. A role label must resolve when a component uses it.

```sh
uv run volantin compile review/kit_specification.json --output-dir archive
uv run volantin validate archive/kit.ttl review/kit_specification.json --output-dir archive
```

Compilation writes one SBOL document with both collections and a
`validation.json` report. Pass `--constraints kit_constraints.json` to
validation to compare the SBOL plasmids to the original source files. Without
that input, validation uses the sequence checksums in the reviewed specification.

The report audits source evidence and flags identity conflicts for manual
curation. Automated assembly inference and BuildPlanner compatibility are
outside the supported prototype.

## Development

```sh
uv run --locked pytest tests/unit
uv run --locked pytest tests/integration
```

See the [product brief](PRODUCT.md), [architecture](ARCHITECTURE.md) and
[constraints schema](schemas/kit_constraints.schema.json).
