# Working on Volantin

Read PRODUCT.md and ARCHITECTURE.md before changing a data contract. Keep the
Python 3.11 and 3.12 implementation small and reuse dependency functionality.
Update the checked-in schemas when their Pydantic models change.

Preserve source sequences, coordinates, annotations and provenance. Record
uncertainty explicitly. Compile reviewed relationships only. Keep compilation
and validation local and reproducible. Use short, nonfunctional synthetic test
records. Run unit tests before integration tests. Keep publication and external
repository changes separate from local development.
