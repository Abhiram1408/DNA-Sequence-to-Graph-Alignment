"""Discover GGBS collections without imposing a raw-directory location.

Aliases are filename metadata only. No alignment or coordinate algorithm uses
dataset names. Unrecognized graphs/reads remain visible rather than disappearing.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
import hashlib
import json
from pathlib import Path
import re

from .annotations import associate_reads, association_summary, load_annotations
from .reference import read_raw_gfa
from .sequence_io import read_sequences


ALIASES = {"cov": "sars_cov2", "sarscov2": "sars_cov2", "lievito": "yeast",
           "ecolik12": "ecoli_k12", "mhc57": "mhc_57"}


def dataset_id(name: str) -> str:
    name = re.sub(r"^[a-f]_", "", name, flags=re.I)
    name = re.sub(r"_reads(?:_err)?$", "", name, flags=re.I)
    name = re.sub(r"_(?:0m|blunt)$", "", name, flags=re.I)
    normalized = re.sub(r"[^a-z0-9]", "", name.lower())
    return ALIASES.get(normalized, normalized)


@dataclass
class ReadSet:
    dataset_id: str
    condition: str
    reads: Path
    annotations: Path | None


@dataclass
class Dataset:
    dataset_id: str
    graph: Path
    read_sets: list[ReadSet] = field(default_factory=list)


@dataclass
class Collection:
    root: Path
    datasets: dict[str, Dataset]
    unmatched: list[Path]

    def sources(self) -> list[Path]:
        return sorted(set(self.unmatched + [p for d in self.datasets.values()
                      for p in [d.graph] + [p for r in d.read_sets for p in (r.reads, r.annotations) if p]]))


def discover_collection(root: str | Path) -> Collection:
    root = Path(root).resolve()
    if not root.is_dir():
        raise ValueError(f"Dataset root does not exist: {root}")
    graphs = sorted(p for p in root.rglob("*.gfa") if p.parent.name == "graphs")
    if not graphs:
        raise ValueError(f"No graphs/*.gfa found beneath {root}")
    datasets = {}
    for graph in graphs:
        ident = dataset_id(graph.stem)
        if ident in datasets:
            raise ValueError(f"Ambiguous duplicate graph for dataset {ident}")
        datasets[ident] = Dataset(ident, graph)
    all_files = sorted(p for p in root.rglob("*") if p.is_file()
                       and any(part in ("graphs", "reads", "annotations") for part in p.relative_to(root).parts))
    used = set(graphs)
    for path in all_files:
        if "reads" not in path.relative_to(root).parts or path.suffix.lower() not in (".fa", ".fasta", ".fna", ".fq", ".fastq"):
            continue
        ident = dataset_id(path.stem)
        if ident not in datasets:
            continue
        condition = path.parent.name
        annotations = [p for p in all_files if "annotations" in p.relative_to(root).parts
                       and p.parent.name == condition and p.stem == path.stem and p.suffix in (".json", ".jsonl")]
        if len(annotations) > 1:
            raise ValueError(f"Ambiguous annotation files for {path}")
        if any(r.condition == condition for r in datasets[ident].read_sets):
            raise ValueError(f"Duplicate read condition {ident}/{condition}")
        annotation = annotations[0] if annotations else None
        datasets[ident].read_sets.append(ReadSet(ident, condition, path, annotation))
        used.add(path)
        if annotation:
            used.add(annotation)
    return Collection(root, datasets, [p for p in all_files if p not in used])


def protect_sources(output: str | Path, sources: list[Path]) -> Path:
    output = Path(output).resolve()
    for source in sources:
        source = source.resolve()
        if output == source or source.parent == output or source.parent in output.parents:
            raise ValueError("Output must be separate from raw source directories")
        for parent in source.parents:
            if parent.name == "raw" and (output == parent or parent in output.parents):
                raise ValueError("Output cannot be inside raw data")
    return output


def fingerprint(path: Path) -> dict:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def inventory_collection(collection: Collection) -> dict:
    report = {"schema_version": 1, "root": str(collection.root), "datasets": [],
              "unmatched_files": [str(p.relative_to(collection.root)) for p in collection.unmatched],
              "relationship_method": "normalized filename aliases; read/annotation sequences verified independently"}
    for ident, dataset in sorted(collection.datasets.items()):
        reference = read_raw_gfa(dataset.graph)
        row = {"dataset_id": ident, "graph": str(dataset.graph.relative_to(collection.root)),
               "graph_fingerprint": fingerprint(dataset.graph), "inspection": reference.inspect(), "read_sets": []}
        for read_set in dataset.read_sets:
            item = {"condition": read_set.condition, "reads": str(read_set.reads.relative_to(collection.root)),
                    "reads_fingerprint": fingerprint(read_set.reads),
                    "annotations": str(read_set.annotations.relative_to(collection.root)) if read_set.annotations else None}
            try:
                reads = read_sequences(read_set.reads)
                item.update({"read_count": len(reads), "read_lengths": dict(Counter(len(r.sequence) for r in reads))})
                if read_set.annotations:
                    item["annotations_fingerprint"] = fingerprint(read_set.annotations)
                    annotations = load_annotations(read_set.annotations)
                    item["annotation_count"] = len(annotations)
                    item["association"] = association_summary(associate_reads(reads, annotations))
                    del annotations
            except (ValueError, KeyError, TypeError) as exc:
                item["validation_error"] = str(exc)
            row["read_sets"].append(item)
        report["datasets"].append(row)
    return report


def write_inventory(root: str | Path, output: str | Path) -> dict:
    collection = discover_collection(root)
    output = protect_sources(output, collection.sources())
    report = inventory_collection(collection)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n")
    return report
