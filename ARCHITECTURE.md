# Architecture

- Constraints declare researcher-supplied facts. Processing policy belongs to
  ingestion and uses built-in defaults.
- Ingestion accepts one unambiguous record per file and preserves an immutable
  normalized sequence and checksum. Sequence orientation and origin stay fixed.
- Reporting preserves documented annotations and flags evidence that needs
  curation. Users supply identities, roles and occurrence relationships.
- Compilation consumes a self-contained reviewed specification offline. It
  resolves definitions before occurrences and emits both collections together.
- Validation checks source integrity and hierarchical consistency independently,
  including after an SBOL round trip.

Pydantic models are the source of both JSON Schemas. Constraints use schema
version `1.0` and the nested creation plan uses `2.0` independently of the
package version. The CLI uses
argparse because the three file-based commands need only a few arguments.
Typer provides typed command declarations and would add a runtime dependency.

Specification ranges are 1-based and inclusive in the named parent frame.
Compound ranges are listed in traversal order on the forward parent strand.
An origin-spanning occurrence uses two ranges. Reverse-complement orientation
applies to the complete span. A draft can leave kit metadata null and name
unresolved decisions explicitly. A compile requires complete metadata and
resolved decisions.

Biopython supplies file parsers and sequence operations. pySBOL3 owns RDF and
SBOL object handling. SBOL-utilities supplies its unambiguous DNA check.
The public BuildPlanner URL redirected to BuildCompiler on inspection and
supplies no verified downstream contract for this archive. The supplied
Figma board was inaccessible during inspection.

## Archive representation

The schema checks the shape of the JSON. Runtime checks resolve evidence and
component references, identify cycles and verify the curated ranges against the
parent sequence. The original filename or source URI belongs to the evidence
record. The normalized sequence checksum is separate from a source file checksum.

Components, sequences and collections use separate paths under the curated
namespace. pySBOL3 assigns nested feature and range identities in deterministic
order. A SubComponent's name stores the curated occurrence identifier. Its
location order records traversal through compound ranges. SBOL Attachments and
PROV derivation links carry evidence. Recognition-site definitions can store a
curator-supplied enzyme label, reference motif and concrete observed sequence.
The Sequence Ontology identifies the documented recognition-site role as
SO:0001687. [Sequence Ontology term](https://sequenceontology.org/browser/current_release/term/SO%3A0001687/)

The Turtle file uses sorted N-Triples syntax, a Turtle subset. The validator
checks the reloaded SBOL graph against the specification and distinguishes
exact source-coordinate preservation from sequence equivalence by circular
rotation. Validation across shared definitions treats errors as failures of the
archive as a whole.

The creation plan nests component definitions and occurrences under each
plasmid. A shared definition appears once, and each occurrence stores its
own location, orientation and evidence links. The reader resolves the plan
into the graph used by the compiler and also accepts the previous version
`1.0` specification.

Discovery keeps source sequences, checksums and annotations in the report's
structured appendix. The plan stores the report path and record references.
The reader checks the appendix checksums when resolving those references.
Filename stems remain unchanged in the JSON, and SBOL receives a stable
display ID when a stem contains unsupported characters. Compilation and
validation use the separate role map to resolve curated labels.

Dependency inspection used the adjacent Biopython, pySBOL3 and SBOL-utilities
repositories. The reproducible environment uses published distributions and
locks Biopython 1.88, pySBOL3 1.2.0.post0 and SBOL-utilities 1.0a17.
