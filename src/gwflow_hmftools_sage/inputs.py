from dataclasses import KW_ONLY, dataclass, fields
from pathlib import Path


@dataclass(frozen=True)
class SageReference:
    """GRCh38 files for one mode. Use a panel BED or the driver TSV and both cache tables."""

    fasta: str | Path
    fai: str | Path
    sequence_dict: str | Path
    # Keep the original six positional arguments in order for BED callers.
    panel: str | Path | None = None
    high_confidence: str | Path | None = None
    hotspots: str | Path | None = None
    _: KW_ONLY
    driver_panel: str | Path | None = None
    gene_data: str | Path | None = None
    trans_exon_data: str | Path | None = None

    def __post_init__(self):
        driver_fields = ("driver_panel", "gene_data", "trans_exon_data")
        if self.panel is not None and any(getattr(self, name) is not None for name in driver_fields):
            raise ValueError("Supply either panel or driver_panel with gene_data and trans_exon_data, never both")
        unused = driver_fields if self.panel is not None else ("panel",)
        for field in fields(self):
            if field.name in unused:
                continue
            value = getattr(self, field.name)
            if not isinstance(value, (str, Path)) or not Path(value).name.strip():
                raise ValueError(f"{field.name} requires a file path")
