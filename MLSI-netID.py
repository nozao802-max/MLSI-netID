#!/usr/bin/env python3
"""
MLSI-netID.py
=============
Multi-locus (ITS / TEF / TUB / ...) sequence-identity based fungal species
identification pipeline.

This consolidates the previous four-script workflow
(ANInetID.py -> dataconversion.py -> convcsvjs.py -> network.html)
into a single, dependency-light, non-interactive tool that:

  1. Aligns each locus (reference + query sequences) with MAFFT
  2. Computes pairwise sequence identity for every locus (vectorised, no Biopython)
  3. Averages identity across loci
  4. Classifies each query against the reference groups defined in a tag file
  5. Writes a plain-text / JSON report
  6. Writes ONE self-contained HTML network graph (data embedded, no server needed)
  7. Saves the alignment of every locus and the concatenated alignment of all loci

Requirements: Python 3.8+, numpy, and the `mafft` binary on PATH.
(No Biopython dependency -- FASTA I/O is handled with ~20 lines of pure Python.)

--------------------------------------------------------------------------
USAGE
--------------------------------------------------------------------------
    python MLSI-netID.py

Since the reference FASTA set differs by taxonomic group / run, the
tag file, the number of loci, and each locus's reference + query FASTA
paths are all gathered interactively when you run the script -- just
like the original ANInetID.py. Query FASTA files may contain more than
one query sequence.

All identity values (%) are rounded half-up at the 5th decimal place (4 decimals kept) and these rounded
values are used for everything -- averaging, thresholds, comparisons, tables, files and the network cut-off --
so that what is displayed is exactly what is compared.

Outputs (written automatically to a fresh, timestamped results_YYYYMMDD_HHMMSS/ folder):
    identity_average.csv     per-pair identity averaged across loci
    identity_<LOCUS>.csv     per-pair identity for a single locus (debugging)
    classification.json      structured result, one entry per query
    classification.txt       human-readable version of the same
    network_report.html      open this in any browser -- fully self-contained
    alignments/aligned_<LOCUS>.fasta        MAFFT alignment of each locus (reference + query)
    alignments/concatenated_alignment.fasta all loci joined end to end, one row per sequence ID
                                            (a sequence missing from a locus is filled with gaps '-')
    alignments/concatenated_partitions.txt  start-end position of each locus in the concatenated
                                            alignment (RAxML / IQ-TREE partition format)
--------------------------------------------------------------------------
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# Minimal FASTA I/O (removes the Biopython dependency of the original scripts)
# ---------------------------------------------------------------------------

def read_fasta(path: Path) -> List[Tuple[str, str]]:
    """Return an ordered list of (id, sequence) tuples from a FASTA file."""
    records: List[Tuple[str, str]] = []
    header = None
    chunks: List[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        if header is not None:
            records.append((header, "".join(chunks)))
    if not records:
        raise ValueError(f"No sequences found in {path}")
    return records


def write_fasta(records: List[Tuple[str, str]], path: Path, width: int = 0) -> None:
    """Write FASTA. width > 0 wraps the sequence lines at that many characters."""
    with open(path, "w") as fh:
        for seq_id, seq in records:
            fh.write(f">{seq_id}\n")
            if width > 0:
                for i in range(0, len(seq), width):
                    fh.write(seq[i:i + width] + "\n")
            else:
                fh.write(seq + "\n")


# ---------------------------------------------------------------------------
# Alignment + identity calculation
# ---------------------------------------------------------------------------

def run_mafft(input_fasta: Path, output_fasta: Path, mafft_bin: str = "mafft") -> None:
    try:
        with open(output_fasta, "w") as out:
            subprocess.run(
                [mafft_bin, "--auto", str(input_fasta)],
                stdout=out,
                stderr=subprocess.PIPE,
                check=True,
            )
    except FileNotFoundError:
        sys.exit(
            f"ERROR: '{mafft_bin}' was not found on PATH. Install MAFFT or "
            f"pass --mafft-bin /full/path/to/mafft."
        )
    except subprocess.CalledProcessError as e:
        sys.exit(f"ERROR: MAFFT failed on {input_fasta}:\n{e.stderr.decode(errors='replace')}")


ID_DECIMALS = 4   # identities (%) are kept with 4 decimals: rounded half-up at the 5th decimal place


def round_identity(x):
    """Round identity values (%) half-up at the 5th decimal place. Works on floats and numpy arrays.
    The tiny offset makes exact ties (e.g. 99.82635) round up despite binary floating-point error."""
    scale = 10 ** ID_DECIMALS
    return np.floor(np.asarray(x, dtype=float) * scale + 0.5 + 1e-7) / scale


def fmt_id(x) -> str:
    """Identity as text, with the fixed number of decimals."""
    return f"{x:.{ID_DECIMALS}f}"


def identity_matrix(records: List[Tuple[str, str]]) -> Tuple[List[str], np.ndarray]:
    """
    Vectorised gap-aware pairwise identity (%) for a set of ALIGNED sequences.
    Returns (ids, matrix) where matrix[i, j] is the % identity between
    ids[i] and ids[j], ignoring columns where either sequence has a gap.
    """
    ids = [r[0] for r in records]
    seqs = np.array([list(seq.upper()) for _, seq in records])  # N x L char array
    n = len(ids)

    gap = seqs == "-"
    valid = (~gap)[:, None, :] & (~gap)[None, :, :]           # N x N x L
    match = (seqs[:, None, :] == seqs[None, :, :]) & valid    # N x N x L

    valid_counts = valid.sum(axis=2)
    match_counts = match.sum(axis=2)

    with np.errstate(divide="ignore", invalid="ignore"):
        pct = np.where(valid_counts > 0, match_counts / valid_counts * 100.0, np.nan)

    pct = round_identity(pct)
    np.fill_diagonal(pct, 100.0)
    return ids, pct


# ---------------------------------------------------------------------------
# Tag file (group membership) handling
# ---------------------------------------------------------------------------

def load_tags(tag_path: Path) -> Dict[str, str]:
    group_of: Dict[str, str] = {}
    with open(tag_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            seq_id, group = line.split(",", 1)
            group_of[seq_id.strip()] = group.strip()
    return group_of


# ---------------------------------------------------------------------------
# Data-consistency validation
# ---------------------------------------------------------------------------

def validate_locus_ids(name: str, ref_fasta: Path, group_of: Dict[str, str]) -> List[str]:
    """
    Cross-check this locus's reference FASTA headers against tag.txt.
    Returns a list of warning strings. A header present in the reference
    FASTA but ABSENT from tag.txt is a silent-accuracy hazard: it will be
    treated as an untagged/query-like sequence instead of contributing to
    its group's intra-group identity threshold (this happens with real
    naming inconsistencies, e.g. an extra genus prefix or strain suffix
    that differs between loci).
    """
    warnings: List[str] = []
    ref_ids = {sid for sid, _ in read_fasta(ref_fasta)}
    tag_ids = set(group_of.keys())

    unmatched_in_ref = ref_ids - tag_ids
    for sid in sorted(unmatched_in_ref):
        warnings.append(
            f"[{name}] '{sid}' is in {ref_fasta.name} but not in tag.txt -- "
            f"it will be treated as an unlabelled sequence, weakening that "
            f"group's identity threshold. Check for header mismatches "
            f"(genus prefixes, strain-name suffixes, typos) across loci."
        )

    missing_from_locus = tag_ids - ref_ids
    for sid in sorted(missing_from_locus):
        warnings.append(
            f"[{name}] '{sid}' is in tag.txt but not found in {ref_fasta.name} "
            f"-- this locus's average identity for that sequence will rely "
            f"on the remaining loci only."
        )
    return warnings


# ---------------------------------------------------------------------------
# Locus processing
# ---------------------------------------------------------------------------

@dataclass
class LocusResult:
    name: str
    ids: List[str]
    matrix: np.ndarray
    aligned: List[Tuple[str, str]] = field(default_factory=list)  # (id, upper-case aligned sequence)


def process_locus(name: str, ref_fasta: Path, query_fasta: Path,
                   workdir: Path, mafft_bin: str, keep_alignment: bool) -> LocusResult:
    """Align one locus with MAFFT and compute its identity matrix.

    The alignment is always saved as <workdir>/alignments/aligned_<name>.fasta.
    keep_alignment=True additionally keeps the unaligned combined input FASTA.
    """
    ref_records = read_fasta(ref_fasta)
    query_records = read_fasta(query_fasta)

    align_dir = workdir / "alignments"
    align_dir.mkdir(parents=True, exist_ok=True)
    combined_path = align_dir / f"input_{name}.unaligned.fasta"
    raw_path = align_dir / f"_mafft_raw_{name}.fasta"
    write_fasta(ref_records + query_records, combined_path)

    run_mafft(combined_path, raw_path, mafft_bin)
    aligned_records = [(sid, seq.upper()) for sid, seq in read_fasta(raw_path)]
    ids, matrix = identity_matrix(aligned_records)

    # the saved alignment: upper case, 60 characters per line
    write_fasta(aligned_records, align_dir / f"aligned_{name}.fasta", width=60)
    raw_path.unlink(missing_ok=True)
    if not keep_alignment:
        combined_path.unlink(missing_ok=True)

    return LocusResult(name=name, ids=ids, matrix=matrix, aligned=aligned_records)


def concatenate_alignments(locus_results: List[LocusResult]):
    """Join the alignments of all loci end to end.

    One row per sequence ID (in order of first appearance). A sequence that is
    absent from a locus gets gaps ('-') over that locus's whole length, so every
    row has the same length. Returns (records, partitions) where partitions is a
    list of (locus name, start, end), 1-based and inclusive.
    """
    order: List[str] = []
    seen = set()
    per_locus: List[Dict[str, str]] = []
    lengths: List[int] = []
    for lr in locus_results:
        d: Dict[str, str] = {}
        for sid, seq in lr.aligned:
            if sid not in d:            # a repeated ID keeps its first occurrence
                d[sid] = seq
            if sid not in seen:
                seen.add(sid)
                order.append(sid)
        per_locus.append(d)
        lengths.append(len(lr.aligned[0][1]) if lr.aligned else 0)

    records = [(sid, "".join(d.get(sid, "-" * L) for d, L in zip(per_locus, lengths))) for sid in order]

    partitions = []
    start = 1
    for lr, L in zip(locus_results, lengths):
        partitions.append((lr.name, start, start + L - 1))
        start += L
    return records, partitions


def average_across_loci(locus_results: List[LocusResult]) -> Tuple[List[str], np.ndarray]:
    """Average identity across loci, per pair, only over loci where BOTH
    members of the pair were actually present (handles missing sequences
    gracefully instead of silently mis-aligning indices)."""
    all_ids = sorted({sid for lr in locus_results for sid in lr.ids})
    idx = {sid: i for i, sid in enumerate(all_ids)}
    n = len(all_ids)

    total = np.zeros((n, n))
    count = np.zeros((n, n))

    for lr in locus_results:
        pos = [idx[sid] for sid in lr.ids]
        for i_local, i_global in enumerate(pos):
            for j_local, j_global in enumerate(pos):
                val = lr.matrix[i_local, j_local]
                if not np.isnan(val):
                    total[i_global, j_global] += val
                    count[i_global, j_global] += 1

    with np.errstate(divide="ignore", invalid="ignore"):
        avg = np.where(count > 0, total / count, np.nan)
    avg = round_identity(avg)   # the mean of the rounded per-locus values, rounded again
    return all_ids, avg


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

@dataclass
class QueryResult:
    query_id: str
    best_match_id: str
    best_identity: float
    best_match_group: str
    group_min_identity: float | None
    assigned_group: str
    note: str
    top_matches: List[Tuple[str, float, str]] = field(default_factory=list)


def classify_queries(ids: List[str], matrix: np.ndarray,
                      group_of: Dict[str, str], top_n: int = 3) -> List[QueryResult]:
    idx = {sid: i for i, sid in enumerate(ids)}
    group_counts: Dict[str, int] = {}
    for g in group_of.values():
        group_counts[g] = group_counts.get(g, 0) + 1

    # Minimum intra-group identity, computed ONLY over reference<->reference
    # pairs (never query<->reference), so a query can never distort its own
    # acceptance threshold.
    group_min: Dict[str, float] = {}
    ref_ids = list(group_of.keys())
    for a, b in combinations(ref_ids, 2):
        if a not in idx or b not in idx:
            continue
        if group_of[a] != group_of[b]:
            continue
        val = matrix[idx[a], idx[b]]
        if np.isnan(val):
            continue
        g = group_of[a]
        if g not in group_min or val < group_min[g]:
            group_min[g] = val

    query_ids = [sid for sid in ids if sid not in group_of]
    results: List[QueryResult] = []

    for q in query_ids:
        qi = idx[q]
        candidates = [
            (ref, matrix[qi, idx[ref]])
            for ref in ref_ids
            if ref in idx and not np.isnan(matrix[qi, idx[ref]])
        ]
        if not candidates:
            results.append(QueryResult(
                query_id=q, best_match_id="", best_identity=float("nan"),
                best_match_group="", group_min_identity=None,
                assigned_group="no group",
                note="No overlapping reference data was found for this query.",
            ))
            continue

        candidates.sort(key=lambda x: x[1], reverse=True)
        best_ref, best_identity = candidates[0]
        best_group = group_of[best_ref]
        top_matches = [(ref, ident, group_of[ref]) for ref, ident in candidates[:top_n]]

        if best_identity >= 100.0 - 1e-9:
            assigned = best_group
            note = f"Identical (100%) to reference {best_ref}."
            g_min = group_min.get(best_group)
        elif group_counts.get(best_group, 0) <= 1:
            assigned = "unassigned (singleton reference)"
            note = (f"Closest reference {best_ref} belongs to a group with only one "
                    f"member, so no intra-group threshold is available; treat with caution.")
            g_min = None
        else:
            g_min = group_min.get(best_group)
            if g_min is not None and best_identity >= g_min:
                assigned = best_group
                note = f"Identity {fmt_id(best_identity)}% is within {best_group}'s intra-group range (min {fmt_id(g_min)}%)."
            else:
                assigned = "no group"
                note = (f"Identity {fmt_id(best_identity)}% is below {best_group}'s intra-group "
                        f"minimum ({fmt_id(g_min)}% if available). Recommend confirming with "
                        f"phylogenetic analysis.")

        results.append(QueryResult(
            query_id=q, best_match_id=best_ref, best_identity=best_identity,
            best_match_group=best_group, group_min_identity=g_min,
            assigned_group=assigned, note=note, top_matches=top_matches,
        ))

    return results


def compute_group_summaries(ids: List[str], matrix: np.ndarray,
                             group_of: Dict[str, str]) -> List[dict]:
    """
    For each group (in tag.txt's first-appearance order): find the pair with
    the LOWEST identity (the intra-group floor), or flag it as a singleton
    if it has only one member. This mirrors the original ANInetID.py report.
    """
    idx = {sid: i for i, sid in enumerate(ids)}
    order: List[str] = []
    members: Dict[str, List[str]] = defaultdict(list)
    for sid, g in group_of.items():
        if g not in members:
            order.append(g)
        members[g].append(sid)

    summaries = []
    for g in order:
        mem = members[g]
        if len(mem) == 1:
            summaries.append({"group": g, "singleton": mem[0]})
            continue
        best = None
        for a, b in combinations(mem, 2):
            if a not in idx or b not in idx:
                continue
            val = matrix[idx[a], idx[b]]
            if np.isnan(val):
                continue
            if best is None or val < best[2]:
                best = (a, b, val)
        if best is not None:
            summaries.append({"group": g, "seq1": best[0], "seq2": best[1], "min_identity": best[2]})
        else:
            summaries.append({"group": g, "no_data": True})
    return summaries


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

def write_identity_csv(path: Path, ids: List[str], matrix: np.ndarray,
                        group_of: Dict[str, str]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["Sequence 1", "Sequence 2", "Identity Percentage", "Group"])
        for i, j in combinations(range(len(ids)), 2):
            val = matrix[i, j]
            if np.isnan(val):
                continue
            id1, id2 = ids[i], ids[j]
            group = group_of.get(id1, "") if group_of.get(id1) == group_of.get(id2) else ""
            writer.writerow([id1, id2, f"{fmt_id(val)}%", group])


def write_classification_outputs(results: List[QueryResult], group_summaries: List[dict],
                                  outdir: Path) -> None:
    # --- structured JSON (kept for programmatic use / the top-N candidates) ---
    as_dicts = []
    for r in results:
        as_dicts.append({
            "query_id": r.query_id,
            "best_match_id": r.best_match_id,
            "best_identity_pct": None if np.isnan(r.best_identity) else round(r.best_identity, ID_DECIMALS),
            "best_match_group": r.best_match_group,
            "group_min_identity_pct": None if r.group_min_identity is None else round(r.group_min_identity, ID_DECIMALS),
            "assigned_group": r.assigned_group,
            "note": r.note,
            "top_matches": [
                {"id": rid, "identity_pct": round(ident, ID_DECIMALS), "group": grp}
                for rid, ident, grp in r.top_matches
            ],
        })
    (outdir / "classification.json").write_text(json.dumps(as_dicts, indent=2, ensure_ascii=False))

    # --- plain-text report, in the same style as the original ANInetIDresult.txt ---
    lines: List[str] = []

    for s in group_summaries:
        lines.append(f"Group: {s['group']}")
        if "singleton" in s:
            lines.append(f"Pairs: No pairs found. Only one member: {s['singleton']}")
        elif "no_data" in s:
            lines.append("Pairs: No overlapping data available for this group.")
        else:
            lines.append(f"Sequence 1: {s['seq1']}")
            lines.append(f"Sequence 2: {s['seq2']}")
            lines.append(f"Lowest Identity Percentage in this group: {fmt_id(s['min_identity'])}%")
        lines.append("")

    lines.append("")
    lines.append("Highest Identity Percentages for each query sequence:")

    for r in results:
        lines.append("")
        lines.append(f"/////////////Result of {r.query_id}///////////////")

        if np.isnan(r.best_identity):
            lines.append(f"Query Sequence: {r.query_id}")
            lines.append(r.note)
            continue

        if r.best_identity >= 100.0 - 1e-9:
            lines.append(f"Query Sequence: {r.query_id}")
            lines.append(f"The sequence {r.query_id} is identical to {r.best_match_id} with 100% identity.")
            lines.append(f"Group of the sequence: {r.best_match_group}")
        elif r.group_min_identity is None:
            lines.append(f"Query Sequence: {r.query_id} has highest identity with {r.best_match_id} "
                          f"which belongs to a group with only one member:")
            lines.append(f"Identity Percentage: {fmt_id(r.best_identity)}%")
        else:
            lines.append(f"Query Sequence: {r.query_id}")
            lines.append(f"The closest Sequence: {r.best_match_id}")
            lines.append(f"Identity Percentage: {fmt_id(r.best_identity)}%")
            lines.append(f"Group of the closest sequence: {r.best_match_group}")
            lines.append(f"Group name that {r.query_id} belongs to: {r.assigned_group}")
            lines.append("If the query does not belong to a group (no group), please confirm "
                          "phylogenetic relationships through phylogenetic analysis.")

    (outdir / "classification.txt").write_text("\n".join(lines))


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{page_title}</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Fraunces:opsz,wght@9..144,400;9..144,500;9..144,600&family=Inter:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap" rel="stylesheet">
<script src="https://d3js.org/d3.v6.min.js"></script>
<style>
  :root {{
    --paper: #ece6d4;
    --paper-raised: #f4efe1;
    --ink: #24261e;
    --ink-soft: #56543f;
    --forest: #2f4a3c;
    --moss: #7c9473;
    --ochre: #b4832e;
    --rust: #a23e2b;
    --line: #c9c0a4;
  }}

  * {{ box-sizing: border-box; }}

  body {{
    margin: 0;
    background: var(--paper);
    color: var(--ink);
    font-family: 'Inter', sans-serif;
    -webkit-font-smoothing: antialiased;
  }}

  header.masthead {{
    padding: 2.5rem 2.5rem 1.5rem;
    border-bottom: 1px solid var(--line);
  }}

  h1 {{
    font-family: 'Fraunces', serif;
    font-optical-sizing: auto;
    font-weight: 500;
    font-size: 2.1rem;
    margin: 0 0 0.35rem;
    color: var(--forest);
    letter-spacing: -0.01em;
  }}

  .meta {{
    font-size: 0.9rem;
    color: var(--ink-soft);
    max-width: 60ch;
  }}

  nav.tabs {{
    display: flex;
    gap: 1.75rem;
    margin-top: 1.5rem;
  }}

  nav.tabs button {{
    appearance: none;
    background: none;
    border: none;
    border-bottom: 2px solid transparent;
    color: var(--ink-soft);
    font-family: 'Inter', sans-serif;
    font-size: 0.95rem;
    font-weight: 500;
    padding: 0 0 0.5rem;
    cursor: pointer;
  }}

  nav.tabs button.active {{
    color: var(--forest);
    border-bottom-color: var(--forest);
  }}

  main {{ padding: 2rem 2.5rem 3rem; max-width: 1180px; margin: 0 auto; }}

  section.view {{ display: none; }}
  section.view.active {{ display: block; }}

  /* --- Network view --- */

  .graph-controls {{
    display: flex;
    align-items: center;
    gap: 0.9rem;
    margin-bottom: 1rem;
    flex-wrap: wrap;
  }}

  .graph-controls label {{
    font-size: 0.9rem;
    color: var(--ink-soft);
  }}

  .graph-hint {{ font-size: 0.8rem; color: var(--ink-soft); }}
  .blink-label {{ font-size: 0.85rem; color: var(--ink-soft); display: inline-flex; align-items: center; gap: 0.35rem; cursor: pointer; }}
  /* the query sequences blink gently so that they are easy to find */
  .query-node {{ animation: query-blink 1.4s ease-in-out infinite; }}
  @keyframes query-blink {{ 0%, 100% {{ opacity: 1; }} 50% {{ opacity: 0.2; }} }}
  #network.no-blink .query-node {{ animation: none; }}
  @media (prefers-reduced-motion: reduce) {{ .query-node {{ animation: none; }} }}

  .graph-controls input[type="number"] {{
    font-family: 'IBM Plex Mono', monospace;
    font-size: 0.9rem;
    border: 1px solid var(--line);
    background: var(--paper-raised);
    color: var(--ink);
    padding: 0.35rem 0.5rem;
    width: 5.5rem;
    border-radius: 3px;
  }}

  .graph-controls button {{
    font-family: 'Inter', sans-serif;
    font-size: 0.9rem;
    font-weight: 500;
    background: var(--forest);
    color: var(--paper-raised);
    border: none;
    padding: 0.45rem 1rem;
    border-radius: 3px;
    cursor: pointer;
  }}

  .graph-controls button:hover {{ background: #253c31; }}

  #network-wrap {{
    border: 1px solid var(--line);
    background: var(--paper-raised);
    border-radius: 4px;
    overflow: hidden;
  }}

  .link {{ stroke: var(--ink-soft); stroke-opacity: 0.35; }}
  .node-label {{ font-family: 'IBM Plex Mono', monospace; font-size: 9.5px; fill: var(--ink-soft); pointer-events: none; }}
  .node circle {{ stroke: var(--paper-raised); stroke-width: 1.2px; }}

  #legend {{
    margin-top: 1rem;
    display: flex;
    flex-wrap: wrap;
    gap: 0.5rem 1.25rem;
    font-size: 0.82rem;
    color: var(--ink-soft);
  }}

  #legend .swatch {{
    display: inline-block;
    width: 9px;
    height: 9px;
    border-radius: 50%;
    margin-right: 0.4rem;
    vertical-align: middle;
  }}

  /* --- Report view --- */

  h2.section-title {{
    font-family: 'Fraunces', serif;
    font-weight: 500;
    font-size: 1.3rem;
    color: var(--forest);
    margin: 0 0 1.1rem;
  }}

  .query-record {{
    padding: 1.1rem 0;
    border-bottom: 1px solid var(--line);
  }}

  .query-record:first-of-type {{ border-top: 1px solid var(--line); }}

  .query-record .row1 {{
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    gap: 1rem;
  }}

  .query-record .qid {{
    font-family: 'IBM Plex Mono', monospace;
    font-size: 0.98rem;
    color: var(--ink);
  }}

  .badge {{
    font-family: 'Inter', sans-serif;
    font-size: 0.8rem;
    font-weight: 500;
    padding: 0.15rem 0.6rem;
    border-radius: 3px;
    white-space: nowrap;
  }}

  .badge.assigned {{ background: rgba(124, 148, 115, 0.28); color: var(--forest); }}
  .badge.unassigned {{ background: rgba(162, 62, 43, 0.14); color: var(--rust); }}

  .query-record .detail {{
    margin-top: 0.4rem;
    font-size: 0.88rem;
    color: var(--ink-soft);
  }}

  .query-record .detail .ident {{
    font-family: 'IBM Plex Mono', monospace;
    color: var(--ink);
  }}

  details.top-matches {{ margin-top: 0.5rem; }}
  details.top-matches summary {{
    font-size: 0.82rem;
    color: var(--moss);
    cursor: pointer;
  }}
  details.top-matches ul {{
    margin: 0.5rem 0 0;
    padding-left: 1.1rem;
    font-family: 'IBM Plex Mono', monospace;
    font-size: 0.82rem;
    color: var(--ink-soft);
  }}

  .note {{ margin-top: 0.35rem; font-size: 0.82rem; color: var(--ink-soft); font-style: italic; }}

  table.group-table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 0.88rem;
    margin-top: 0.5rem;
  }}

  table.group-table th {{
    text-align: left;
    font-weight: 500;
    color: var(--ink-soft);
    border-bottom: 1px solid var(--line);
    padding: 0.4rem 0.6rem 0.4rem 0;
  }}

  table.group-table td {{
    padding: 0.45rem 0.6rem 0.45rem 0;
    border-bottom: 1px solid var(--line);
  }}

  table.group-table td.mono, table.group-table th.mono {{ font-family: 'IBM Plex Mono', monospace; }}

  details.group-section summary {{
    font-family: 'Fraunces', serif;
    font-weight: 500;
    font-size: 1.3rem;
    color: var(--forest);
    cursor: pointer;
    margin-top: 2.2rem;
  }}
</style>
</head>
<body>

<header class="masthead">
  <h1>{page_title}</h1>
  <div class="meta">{meta_line}</div>
  <nav class="tabs">
    <button id="tab-btn-report" class="active" onclick="showView('report')">Identification report</button>
    <button id="tab-btn-network" onclick="showView('network')">Network</button>
  </nav>
</header>

<main>
  <section id="view-report" class="view active">
    <h2 class="section-title">Query identification</h2>
    <div id="query-records"></div>

    <details class="group-section">
      <summary>Reference group summary</summary>
      <table class="group-table">
        <thead><tr><th>Group</th><th>Members</th><th class="mono">Lowest intra-group identity</th></tr></thead>
        <tbody id="group-table-body"></tbody>
      </table>
    </details>
  </section>

  <section id="view-network" class="view">
    <div class="graph-controls">
      <label for="threshold">Identity threshold</label>
      <input type="number" id="threshold" step="0.01" value="{default_threshold}" title="Identities are rounded half-up at the 5th decimal place and shown with four decimals; a pair is connected when its shown identity is at least this value.">
      <span style="color: var(--ink-soft); font-size: 0.85rem;">%</span>
      <button onclick="updateGraph()">Redraw</button>
      <label class="blink-label"><input type="checkbox" id="blink-toggle" checked> Blink queries</label>
      <span class="graph-hint">Drag a node to pin it where you drop it; double-click a pinned node to release it.</span>
    </div>
    <div id="network-wrap"><div id="network"></div></div>
    <div id="legend"></div>
  </section>
</main>

<script>
// All data is embedded directly -- no fetch(), no server, no CORS issues.
const similarityData = {similarity_json};
const metadata = {metadata_json};
const queryResults = {classification_json};
const groupSummaries = {group_summary_json};

function showView(name) {{
  document.getElementById('view-network').classList.toggle('active', name === 'network');
  document.getElementById('view-report').classList.toggle('active', name === 'report');
  document.getElementById('tab-btn-network').classList.toggle('active', name === 'network');
  document.getElementById('tab-btn-report').classList.toggle('active', name === 'report');
  if (name === 'network') updateGraph();
}}

function colorForLabel(label) {{
  if (label === 'query') return '#b4832e';
  let hash = 0;
  for (let i = 0; i < label.length; i++) {{
    hash = label.charCodeAt(i) + ((hash << 5) - hash);
  }}
  const hue = Math.abs(hash) % 360;
  return `hsl(${{hue}}, 42%, 38%)`;
}}

function renderLegend() {{
  const labels = Array.from(new Set(metadata.map(d => d['type.label']))).sort();
  const legend = document.getElementById('legend');
  legend.innerHTML = labels.map(l =>
    `<span><span class="swatch" style="background:${{colorForLabel(l)}}"></span>${{l}}</span>`
  ).join('');
}}

function updateGraph() {{
  const threshold = parseFloat(document.getElementById('threshold').value);
  // The identities are rounded half-up at the 5th decimal place and shown with 4 decimals; the cut-off is rounded
  // the same way, so a pair shown as 99.8264% is connected at a cut-off of 99.8264 and not at 99.8265.
  const r4 = (x) => Math.floor(x * 10000 + 0.5 + 1e-7) / 10000;
  const cutoff = r4(threshold);
  const filteredEdges = similarityData.filter(d => parseFloat(d.identity) >= cutoff);

  metadata.forEach(d => d.color = colorForLabel(d['type.label']));

  const width = document.getElementById('network-wrap').clientWidth || 1000;
  const height = 640;
  const svgRoot = d3.select("#network").html("").append("svg")
    .attr("width", width).attr("height", height);
  const svg = svgRoot.append("g");
  svgRoot.call(d3.zoom().on("zoom", (event) => svg.attr("transform", event.transform)));

  // Compact layout: a pull towards the centre keeps unconnected nodes (and separate groups) from drifting away
  const simulation = d3.forceSimulation()
    .force("link", d3.forceLink().id(d => d.id).distance(45).strength(0.8))
    .force("charge", d3.forceManyBody().strength(-120).distanceMax(260))
    .force("collide", d3.forceCollide(15))
    .force("x", d3.forceX(width / 2).strength(0.05))
    .force("y", d3.forceY(height / 2).strength(0.05));

  const nodes = metadata;
  nodes.forEach(d => {{ delete d.x; delete d.y; delete d.vx; delete d.vy; d.fx = null; d.fy = null; d.pinned = false; }});
  const links = filteredEdges.map(d => ({{ source: d.from, target: d.to, weight: parseFloat(d.identity), a: d.from, b: d.to }}));

  const linkScale = d3.scaleLinear().domain([threshold, 100.0]).range([1, 6]).clamp(true);

  const link = svg.append("g").selectAll("line").data(links).enter().append("line")
    .attr("class", "link")
    .attr("stroke-width", d => linkScale(d.weight));
  link.append("title").text(d => d.a + " \u2013 " + d.b + ": " + d.weight.toFixed(4) + "%");

  const node = svg.append("g").attr("class", "node").selectAll("circle").data(nodes).enter().append("circle")
    .attr("r", 8).attr("fill", d => d.color)
    .classed("query-node", d => d['type.label'] === 'query')
    .call(d3.drag().on("start", dragstarted).on("drag", dragged).on("end", dragended))
    // double-click releases a pinned node (stopPropagation: do not zoom the view)
    .on("dblclick", (event, d) => {{ event.stopPropagation(); d.fx = null; d.fy = null; d.pinned = false; refreshPins(); simulation.alpha(0.3).restart(); }});
  node.append("title").text(d => `${{d.id}} (${{d['type.label']}})`);

  const labels = svg.append("g").selectAll("text").data(nodes).enter().append("text")
    .attr("class", "node-label").attr("dx", 10).attr("dy", ".32em").text(d => d.media);

  simulation.nodes(nodes).on("tick", () => {{
    link.attr("x1", d => d.source.x).attr("y1", d => d.source.y)
        .attr("x2", d => d.target.x).attr("y2", d => d.target.y);
    node.attr("cx", d => d.x).attr("cy", d => d.y);
    labels.attr("x", d => d.x).attr("y", d => d.y);
  }});
  simulation.force("link").links(links);

  function dragstarted(event, d) {{ if (!event.active) simulation.alphaTarget(0.3).restart(); d.fx = d.x; d.fy = d.y; }}
  function dragged(event, d) {{ d.fx = event.x; d.fy = event.y; }}
  // keep the dropped position: the node stays pinned where it was released
  function dragended(event, d) {{ if (!event.active) simulation.alphaTarget(0); d.pinned = true; refreshPins(); }}
  // a pinned node is drawn with a dark outline
  function refreshPins() {{
    node.style("stroke", d => (d.pinned ? "#24261e" : null)).style("stroke-width", d => (d.pinned ? "2.5px" : null));
  }}
}}

function renderReport() {{
  const container = document.getElementById('query-records');
  container.innerHTML = queryResults.map(r => {{
    const assigned = r.assigned_group && r.assigned_group !== 'no group' &&
                     !r.assigned_group.startsWith('unassigned');
    const badge = assigned
      ? `<span class="badge assigned">${{r.assigned_group}}</span>`
      : `<span class="badge unassigned">${{r.assigned_group || 'no group'}}</span>`;
    const identLine = r.best_identity_pct === null
      ? ''
      : `<div class="detail">Closest: <span class="ident">${{r.best_match_id}}</span> — <span class="ident">${{r.best_identity_pct.toFixed(4)}}%</span> (${{r.best_match_group}})</div>`;
    const topList = (r.top_matches && r.top_matches.length > 1)
      ? `<details class="top-matches"><summary>Other candidates</summary><ul>${{
          r.top_matches.slice(1).map(m => `<li>${{m.id}} (${{m.group}}): ${{m.identity_pct.toFixed(4)}}%</li>`).join('')
        }}</ul></details>`
      : '';
    return `<div class="query-record">
      <div class="row1"><span class="qid">${{r.query_id}}</span>${{badge}}</div>
      ${{identLine}}
      ${{topList}}
      <div class="note">${{r.note}}</div>
    </div>`;
  }}).join('');

  const tbody = document.getElementById('group-table-body');
  tbody.innerHTML = groupSummaries.map(s => {{
    if (s.singleton) {{
      return `<tr><td>${{s.group}}</td><td>1 (${{s.singleton}})</td><td class="mono">—</td></tr>`;
    }}
    if (s.no_data) {{
      return `<tr><td>${{s.group}}</td><td>—</td><td class="mono">no data</td></tr>`;
    }}
    return `<tr><td>${{s.group}}</td><td>${{s.seq1}} / ${{s.seq2}}</td><td class="mono">${{s.min_identity.toFixed(4)}}%</td></tr>`;
  }}).join('');
}}

document.getElementById('blink-toggle').addEventListener('change', (e) => document.getElementById('network').classList.toggle('no-blink', !e.target.checked));
renderLegend();
renderReport();
</script>
</body>
</html>
"""


def write_network_html(path: Path, ids: List[str], matrix: np.ndarray,
                        group_of: Dict[str, str], default_threshold: float,
                        query_results: List[QueryResult], group_summaries: List[dict],
                        locus_names: List[str]) -> None:
    metadata = [
        {"id": sid, "media": sid, "type.label": group_of.get(sid, "query")}
        for sid in ids
    ]
    similarity = []
    for i, j in combinations(range(len(ids)), 2):
        val = matrix[i, j]
        if np.isnan(val):
            continue
        similarity.append({"from": ids[i], "to": ids[j], "identity": round(float(val), ID_DECIMALS)})

    classification = [
        {
            "query_id": r.query_id,
            "best_match_id": r.best_match_id,
            "best_identity_pct": None if np.isnan(r.best_identity) else round(r.best_identity, ID_DECIMALS),
            "best_match_group": r.best_match_group,
            "assigned_group": r.assigned_group,
            "note": r.note,
            "top_matches": [
                {"id": rid, "identity_pct": round(ident, ID_DECIMALS), "group": grp}
                for rid, ident, grp in r.top_matches
            ],
        }
        for r in query_results
    ]

    group_summary_json = []
    for s in group_summaries:
        entry = {"group": s["group"]}
        if "singleton" in s:
            entry["singleton"] = s["singleton"]
        elif "no_data" in s:
            entry["no_data"] = True
        else:
            entry.update({"seq1": s["seq1"], "seq2": s["seq2"], "min_identity": round(float(s["min_identity"]), ID_DECIMALS)})
        group_summary_json.append(entry)

    n_ref = sum(1 for sid in ids if sid in group_of)
    n_query = len(ids) - n_ref
    meta_line = (f"Generated {datetime.now():%Y-%m-%d}. "
                 f"{', '.join(locus_names)} ({len(locus_names)} loci), "
                 f"{n_ref} reference and {n_query} query sequences.")

    html = HTML_TEMPLATE.format(
        page_title="Fungal identity report",
        meta_line=meta_line,
        default_threshold=default_threshold,
        similarity_json=json.dumps(similarity),
        metadata_json=json.dumps(metadata, ensure_ascii=False),
        classification_json=json.dumps(classification, ensure_ascii=False),
        group_summary_json=json.dumps(group_summary_json, ensure_ascii=False),
    )
    path.write_text(html, encoding="utf-8")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def prompt_path(message: str, default: str | None = None) -> Path:
    """Ask for a path, re-prompting until an existing file is given."""
    while True:
        suffix = f" [{default}]" if default else ""
        raw = input(f"{message}{suffix}: ").strip()
        if not raw and default:
            raw = default
        p = Path(raw)
        if p.exists():
            return p
        print(f"  -> '{p}' was not found. Please enter it again.")


def interactive_setup() -> Tuple[Path, List[Tuple[str, Path, Path]]]:
    """
    Reproduces the original script's interactive workflow: since reference
    FASTA sets differ per taxonomic group / run, the locus paths are asked
    fresh each time rather than fixed on the command line.
    """
    print("=== Interactive mode (the reference files can differ for each taxonomic group) ===")
    tag_path = prompt_path("Enter the path of the tag file", default="tag.txt")

    num_loci = int(input("Enter the number of loci (datasets) to analyze: ").strip())
    loci: List[Tuple[str, Path, Path]] = []
    for i in range(num_loci):
        print(f"\n-- Locus {i + 1}/{num_loci} --")
        name = input("  Locus name (e.g. ITS, TEF, TUB): ").strip() or f"locus{i + 1}"
        ref = prompt_path("  Path of the REFERENCE FASTA file")
        query = prompt_path("  Path of the QUERY FASTA file")
        loci.append((name, ref, query))

    return tag_path, loci


def make_output_dir() -> Path:
    """Auto-create a fresh, timestamped results folder so nothing gets
    overwritten between runs and the user is never asked to name one."""
    outdir = Path(f"results_{datetime.now():%Y%m%d_%H%M%S}")
    outdir.mkdir(parents=True, exist_ok=True)
    return outdir


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mafft-bin", default="mafft")
    ap.add_argument("--keep-alignments", action="store_true",
                     help="Also keep the unaligned, combined input FASTA of each locus (the alignments themselves are always saved)")
    ap.add_argument("--top-n", type=int, default=3, help="Top N matches to report per query")
    ap.add_argument("--network-threshold", type=float, default=96.66,
                     help="Default identity threshold shown in the HTML network graph")
    args = ap.parse_args()

    # tag.txt / locus paths differ every run (different taxonomic group,
    # different reference sets), so they are always gathered interactively.
    tag_path, locus_list = interactive_setup()

    outdir = make_output_dir()
    print(f"\nResults will be saved in the automatically created folder '{outdir}'.")
    group_of = load_tags(tag_path)

    all_warnings: List[str] = []
    for name, ref_fasta, _query_fasta in locus_list:
        all_warnings.extend(validate_locus_ids(name, ref_fasta, group_of))
    if all_warnings:
        print(f"\n[!] {len(all_warnings)} data-consistency warning(s) -- see "
              f"{outdir}/data_consistency_warnings.txt\n")
        for w in all_warnings:
            print("  -", w)
        (outdir / "data_consistency_warnings.txt").write_text("\n".join(all_warnings))
        print()

    locus_results: List[LocusResult] = []
    for name, ref_fasta, query_fasta in locus_list:
        print(f"[{name}] aligning {ref_fasta.name} + {query_fasta.name} with MAFFT ...")
        lr = process_locus(name, ref_fasta, query_fasta, outdir,
                            args.mafft_bin, args.keep_alignments)
        locus_results.append(lr)
        write_identity_csv(outdir / f"identity_{name}.csv", lr.ids, lr.matrix, group_of)
        print(f"[{name}] done ({len(lr.ids)} sequences)")

    # concatenated alignment of all loci + partition boundaries
    cat_records, partitions = concatenate_alignments(locus_results)
    align_dir = outdir / "alignments"
    write_fasta(cat_records, align_dir / "concatenated_alignment.fasta", width=60)
    (align_dir / "concatenated_partitions.txt").write_text(
        "".join(f"DNA, {'_'.join(n.split())} = {a}-{b}\n" for n, a, b in partitions))
    total_len = partitions[-1][2] if partitions else 0
    print(f"\nConcatenated alignment: {len(cat_records)} sequences x {total_len} sites "
          f"({', '.join(f'{n} {a}-{b}' for n, a, b in partitions)})")
    # sequences that are absent from some loci were filled with gaps: say so, because a strain
    # whose header differs between loci would otherwise silently end up in two separate rows
    absent = []
    for sid, _ in cat_records:
        missing = [lr.name for lr in locus_results if sid not in {s for s, _ in lr.aligned}]
        if missing:
            absent.append(f"{sid} (not in {', '.join(missing)})")
    if absent:
        print(f"Note: {len(absent)} sequence(s) are missing from some loci and were filled with gaps "
              f"in the concatenated alignment. If they are the same strain under different names, "
              f"fix the FASTA headers first:")
        for a in absent[:10]:
            print("  -", a)
        if len(absent) > 10:
            print(f"  ... and {len(absent) - 10} more")

    ids, avg_matrix = average_across_loci(locus_results)
    write_identity_csv(outdir / "identity_average.csv", ids, avg_matrix, group_of)

    results = classify_queries(ids, avg_matrix, group_of, top_n=args.top_n)
    group_summaries = compute_group_summaries(ids, avg_matrix, group_of)
    write_classification_outputs(results, group_summaries, outdir)
    write_network_html(outdir / "network_report.html", ids, avg_matrix,
                        group_of, args.network_threshold, results, group_summaries,
                        [name for name, _, _ in locus_list])

    print(f"\nDone. See {outdir}/classification.txt and "
          f"{outdir}/network_report.html")


if __name__ == "__main__":
    main()
