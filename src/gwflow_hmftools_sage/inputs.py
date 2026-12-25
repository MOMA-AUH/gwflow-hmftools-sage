from dataclasses import dataclass, fields
from pathlib import Path


@dataclass(frozen=True)
class SageReference:
    """GRCh38 reference, BED intervals, and the hotspot VCF for one calling mode."""

    fasta: str | Path
    fai: str | Path
    sequence_dict: str | Path
    panel: str | Path
    high_confidence: str | Path
    hotspots: str | Path

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{field.name} requires a file path")
