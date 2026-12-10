"""Reproducible reference-variation bubbles and noisy reads with ground truth."""
from __future__ import annotations
import json
import random
from pathlib import Path
from dataclasses import dataclass, asdict
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead
from .gfa import write_gfa
from .sequence_io import write_fasta

BASES = "ACGT"


@dataclass(frozen=True)
class SyntheticConfig:
    reference_length: int = 80
    variation_sites: int = 10
    num_reads: int = 20
    error_rate: float = 0.03
    insertion_variant_probability: float = 0.25
    deletion_variant_probability: float = 0.15
    seed: int = 42

    def validate(self) -> None:
        if self.reference_length < 3:
            raise ValueError("reference_length must be >= 3")
        if not 0 <= self.variation_sites <= self.reference_length - 2:
            raise ValueError("variation_sites must be in [0, reference_length-2]")
        if self.num_reads < 1:
            raise ValueError("num_reads must be positive")
        for name in ("error_rate", "insertion_variant_probability", "deletion_variant_probability"):
            value = getattr(self, name)
            if not 0 <= value <= 1:
                raise ValueError(f"{name} must be in [0,1]")


def generate_synthetic(config: SyntheticConfig) -> tuple[SequenceDAG, list[SequenceRead], dict[str, list[str]]]:
    """Create substitution bubbles, optional insertion/deletion branches.

    At a variant site, the reference and mutated alternatives rejoin in the
    next position; a deletion alternative skips the site. Every output path
    represents a valid sequence, and generated read truth is retained.
    """
    config.validate()
    rng = random.Random(config.seed)
    reference = "".join(rng.choice(BASES) for _ in range(config.reference_length))
    var_sites = set(rng.sample(range(1, config.reference_length - 1), config.variation_sites))
    graph = SequenceDAG()
    counter = 0

    def add_chain(parents: list[str | None], sequence: str) -> str:
        nonlocal counter
        first: str | None = None
        prior: str | None = None
        for base in sequence:
            v = f"v{counter}"
            counter += 1
            graph.add_vertex(v, base)
            if prior is None:
                for parent in parents:
                    if parent is not None:
                        graph.add_edge(parent, v)
                first = v
            else:
                graph.add_edge(prior, v)
            prior = v
        assert first is not None and prior is not None
        return prior

    frontier: list[str | None] = [None]
    for pos, base in enumerate(reference):
        if pos not in var_sites:
            frontier = [add_chain(frontier, base)]
            continue
        alternative = rng.choice([b for b in BASES if b != base])
        next_frontier: list[str | None] = [
            add_chain(frontier, base),
            add_chain(frontier, alternative),
        ]
        if rng.random() < config.insertion_variant_probability:
            next_frontier.append(add_chain(frontier, base + rng.choice(BASES)))
        if rng.random() < config.deletion_variant_probability:
            next_frontier.extend(frontier)
        frontier = list(dict.fromkeys(next_frontier))

    graph.topological_order()
    reads: list[SequenceRead] = []
    ground_truth: dict[str, list[str]] = {}
    for j in range(config.num_reads):
        v = rng.choice(graph.sources)
        path = [v]
        while graph.successors[v]:
            v = rng.choice(graph.successors[v])
            path.append(v)
        read_bases: list[str] = []
        for base in graph.spell(path):
            if rng.random() < config.error_rate:
                operation = rng.choice(("sub", "ins", "del"))
                if operation == "sub":
                    read_bases.append(rng.choice([b for b in BASES if b != base]))
                elif operation == "ins":
                    read_bases.extend([rng.choice(BASES), base])
                # 'del' skips the base
            else:
                read_bases.append(base)
        rid = f"synthetic_{j:04d}"
        reads.append(SequenceRead(rid, "".join(read_bases)))
        ground_truth[rid] = path
    return graph, reads, ground_truth


def write_synthetic_dataset(directory: str | Path, config: SyntheticConfig) -> dict[str, str]:
    dest = Path(directory)
    dest.mkdir(parents=True, exist_ok=True)
    graph, reads, ground_truth = generate_synthetic(config)
    write_gfa(graph, dest / "graph.gfa")
    write_fasta(reads, dest / "reads.fasta")
    (dest / "truth.json").write_text(json.dumps(ground_truth, indent=2) + "\n", encoding="utf-8")
    (dest / "generator_config.json").write_text(json.dumps(asdict(config), indent=2) + "\n", encoding="utf-8")
    return {"graph": str(dest / "graph.gfa"), "reads": str(dest / "reads.fasta"), "truth": str(dest / "truth.json")}
