"""GGBS JSON annotations and explicit, sequence-verified read association.

These routines are validation/oracle utilities. Candidate discovery must not
import them. Annotation scores are retained, never interpreted as edit distance.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import json
import re
from pathlib import Path

from dag_align.models import SequenceRead
from .reference import Position, RawReference
from .sequence_io import open_text


@dataclass
class AssociatedRead:
    ordinal: int
    read: SequenceRead
    annotation: dict

    @property
    def association_id(self) -> str:
        return f"record_{self.ordinal:06d}"


def load_annotations(path: str | Path) -> list[dict]:
    with open_text(path) as handle:
        text = handle.read()
    if text.lstrip().startswith("["):
        records = json.loads(text)
    else:
        records = [json.loads(line) for line in text.splitlines() if line.strip()]
    if not isinstance(records, list):
        raise ValueError("Annotations must be a JSON array or JSONL records")
    for ordinal, record in enumerate(records, 1):
        if not isinstance(record, dict) or not isinstance(record.get("sequence"), str) or not isinstance(record.get("name"), str):
            raise ValueError(f"Annotation {ordinal}: missing sequence/name")
        mappings = record.get("path", {}).get("mapping", [])
        if not isinstance(mappings, list):
            raise ValueError(f"Annotation {ordinal}: invalid mappings")
        for rank, mapping in enumerate(mappings, 1):
            position = mapping.get("position", {})
            if "node_id" not in position or int(position.get("offset", 0)) < 0:
                raise ValueError(f"Annotation {ordinal}: invalid position")
            if "rank" in mapping and int(mapping["rank"]) != rank:
                raise ValueError(f"Annotation {ordinal}: unordered mapping ranks")
            for edit in mapping.get("edit", []):
                if int(edit.get("from_length", 0)) < 0 or int(edit.get("to_length", 0)) < 0:
                    raise ValueError(f"Annotation {ordinal}: negative edit length")
    return records


def associate_reads(reads: list[SequenceRead], annotations: list[dict]) -> list[AssociatedRead]:
    """Verify every ordinal pair; duplicates never overwrite earlier records.

    Hashed and numeric names are retained separately. Reordered data fail closed
    instead of guessing identities from repeated sequences.
    """
    if len(reads) != len(annotations):
        raise ValueError("Read/annotation record count mismatch")
    if len({r.read_id for r in reads}) != len(reads):
        raise ValueError("Duplicate FASTA read identifiers")
    if len({a["name"] for a in annotations}) != len(annotations):
        raise ValueError("Duplicate annotation identifiers")
    pairs = []
    for ordinal, (read, annotation) in enumerate(zip(reads, annotations), 1):
        if read.sequence != annotation["sequence"].upper():
            raise ValueError(f"Read/annotation sequence mismatch at record {ordinal} ({read.read_id})")
        pairs.append(AssociatedRead(ordinal, read, annotation))
    return pairs


def association_summary(pairs: list[AssociatedRead]) -> dict:
    sequences = Counter(p.read.sequence for p in pairs)
    return {
        "verified_records": len(pairs), "method": "ordinal_with_full_sequence_verification",
        "unique_sequences": len(sequences),
        "duplicate_sequence_groups": sum(n > 1 for n in sequences.values()),
        "mapping_count_histogram": dict(Counter(len(p.annotation.get("path", {}).get("mapping", [])) for p in pairs)),
        "identity_counts": dict(Counter(str(p.annotation.get("identity")) for p in pairs)),
        "annotation_score_counts": dict(Counter(str(p.annotation.get("score")) for p in pairs)),
    }


def _mapping_sequence(sequence: str, mapping: dict) -> tuple[str, int]:
    offset = int(mapping["position"].get("offset", 0))
    cursor = offset
    query = []
    for edit in mapping.get("edit", []):
        source = int(edit.get("from_length", 0))
        target = int(edit.get("to_length", 0))
        if cursor + source > len(sequence):
            raise ValueError("Annotation extends beyond segment")
        replacement = edit.get("sequence", "").upper()
        if replacement:
            if len(replacement) != target:
                raise ValueError("Annotation edit sequence length mismatch")
            query.append(replacement)
        elif target:
            if source != target:
                raise ValueError("Annotation edit lacks required replacement sequence")
            query.append(sequence[cursor:cursor + source])
        cursor += source
    return "".join(query), cursor


def infer_node_map(reference: RawReference, pairs: list[AssociatedRead]) -> dict[str, str]:
    """Infer a unique numeric translation (optional common segment prefix).

    No dataset-specific shift is assumed. All node IDs must map to segments.
    At most 64 mappings constrain candidates; audit_annotation then validates
    every selected record. Nonconstant/ambiguous mappings need an explicit map.
    """
    node_ids = {str(m["position"]["node_id"]) for p in pairs
                for m in p.annotation.get("path", {}).get("mapping", [])}
    if not node_ids:
        raise ValueError("No annotated node IDs")
    parsed_segments = [re.fullmatch(r"(.*?)(\d+)", s) for s in reference.segments]
    try:
        numeric_nodes = {int(n) for n in node_ids}
        if not all(parsed_segments) or len({m[1] for m in parsed_segments}) != 1:
            raise ValueError("Mixed/non-numeric segment IDs")
        numeric_segments = {int(m[2]): s for s, m in zip(reference.segments, parsed_segments)}
        if len(numeric_segments) != len(reference.segments):
            raise ValueError("Ambiguous numeric segment IDs")
    except ValueError:
        if node_ids <= reference.segments.keys():
            return {n: n for n in node_ids}
        raise ValueError("An explicit annotation node map is required") from None
    first = min(numeric_nodes)
    shifts = {first - s for s in numeric_segments}
    # Extrema eliminate impossible translations before the full membership scan.
    lower = max(numeric_nodes) - max(numeric_segments)
    upper = min(numeric_nodes) - min(numeric_segments)
    shifts = {shift for shift in shifts if lower <= shift <= upper}
    shifts = {shift for shift in shifts if all(n - shift in numeric_segments for n in numeric_nodes)}
    checked = 0
    for pair in pairs:
        query_offset = 0
        for mapping in pair.annotation.get("path", {}).get("mapping", []):
            if mapping["position"].get("is_reverse", False):
                raise ValueError("Reverse annotations require an explicit supported coordinate backend")
            n = sum(int(e.get("to_length", 0)) for e in mapping.get("edit", []))
            expected = pair.read.sequence[query_offset:query_offset + n]
            query_offset += n
            survivors = set()
            for shift in shifts:
                segment = numeric_segments[int(mapping["position"]["node_id"]) - shift]
                try:
                    reconstructed, _ = _mapping_sequence(reference.segments[segment], mapping)
                except ValueError:
                    continue
                if reconstructed == expected:
                    survivors.add(shift)
            shifts = survivors
            checked += 1
            if checked >= 64:
                break
        if checked >= 64:
            break
    if len(shifts) != 1:
        raise ValueError(f"Need explicit node map: {len(shifts)} sequence-compatible constant translations")
    shift = next(iter(shifts))
    return {node: numeric_segments[int(node) - shift] for node in sorted(node_ids)}


def audit_annotation(reference: RawReference, pair: AssociatedRead, node_map: dict[str, str]) -> dict:
    """Keep sequence agreement separate from reference-edge validity."""
    links = reference.forward_links
    errors = []
    coordinates = []
    chunks = []
    spans = []
    previous = None
    for mapping in pair.annotation.get("path", {}).get("mapping", []):
        position = mapping["position"]
        node = str(position["node_id"])
        if node not in node_map or node_map[node] not in reference.segments:
            return {"valid": False, "sequence_matches": False, "issues": ["unmapped_node"], "coordinates": [], "spans": []}
        segment = node_map[node]
        sequence = reference.segments[segment]
        offset = int(position.get("offset", 0))
        if position.get("is_reverse", False):
            errors.append("reverse_annotation_unsupported")
        try:
            chunk, end = _mapping_sequence(sequence, mapping)
        except ValueError as exc:
            return {"valid": False, "sequence_matches": False, "issues": [str(exc)], "coordinates": [], "spans": []}
        if not 0 <= offset <= end <= len(sequence):
            errors.append("out_of_bounds")
        if previous:
            prev_segment, prev_end = previous
            if prev_end != len(reference.segments[prev_segment]):
                errors.append(f"premature_exit:{prev_segment}:{prev_end}/{len(reference.segments[prev_segment])}")
            if offset != 0 or (prev_segment, segment) not in links:
                errors.append("invalid_segment_transition")
        coordinates.extend(Position(segment, i) for i in range(offset, end))
        spans.append({"segment": segment, "start": offset, "end": end, "orientation": "+"})
        chunks.append(chunk)
        previous = segment, end
    sequence_matches = "".join(chunks) == pair.read.sequence
    if not sequence_matches:
        errors.append("reconstructed_sequence_mismatch")
    if not coordinates:
        errors.append("empty_reference_path")
    return {"valid": not errors, "sequence_matches": sequence_matches,
            "issues": errors, "coordinates": coordinates, "spans": spans}
