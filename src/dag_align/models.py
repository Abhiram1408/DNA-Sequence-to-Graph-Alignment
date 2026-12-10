"""Shared input, configuration, and result models."""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
from typing import Any
from .graph import DNA_ALPHABET


@dataclass(frozen=True)
class SequenceRead:
    read_id: str
    sequence: str
    quality: str | None = None

    def __post_init__(self) -> None:
        seq = self.sequence.upper()
        if any(ch not in DNA_ALPHABET for ch in seq):
            raise ValueError(f"Read {self.read_id}: only A/C/G/T supported")
        if self.quality is not None and len(self.quality) != len(seq):
            raise ValueError("FASTQ quality length does not match sequence length")
        object.__setattr__(self, "sequence", seq)


@dataclass
class AlignmentResult:
    read_id: str
    algorithm: str
    score: int | None
    path: tuple[str, ...] = ()
    operations: tuple[str, ...] = ()
    status: str = "ok"
    dp_states: int = 0
    transitions_checked: int = 0
    candidate_vertices: int | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
