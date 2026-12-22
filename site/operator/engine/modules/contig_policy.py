"""Canonical scoring space selected by the assembly-specific worker."""
import os
ASSEMBLY = os.environ.get("CFREISD_ASSEMBLY", "hg38")
N_AUTOSOMES = {"hg38": 22, "mm10": 19}[ASSEMBLY]
CANONICAL_CONTIGS = frozenset([f"chr{i}" for i in range(1, N_AUTOSOMES + 1)] + ["chrX", "chrY"])


def validate_reference_contigs(reference_names):
    available = set(reference_names)
    missing = sorted(CANONICAL_CONTIGS - available)

    if missing:
        raise RuntimeError(
            "Reference FASTA is missing canonical contigs: "
            + ", ".join(missing)
        )
