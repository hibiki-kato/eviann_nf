#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import torch


REPO_ROOT = Path(__file__).resolve().parents[2]
INTRONMODEL_SRC = REPO_ROOT / "IntronModel" / "src"
if str(INTRONMODEL_SRC) not in sys.path:
    sys.path.insert(0, str(INTRONMODEL_SRC))

from models import cnn, cnn_v3  # noqa: E402


@dataclass
class ExonRecord:
    chrom: str
    start: int
    end: int
    strand: str


def load_genome(path: Path) -> dict[str, str]:
    genome: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    genome[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        genome[name] = "".join(chunks).upper()
    return genome


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def extract_site_window(
    genome: dict[str, str],
    chrom: str,
    coord: int,
    strand: str,
    upstream: int,
    downstream: int,
) -> str:
    seq = genome[chrom]
    total_len = upstream + downstream
    start = coord - upstream if strand == "+" else coord - downstream
    end = start + total_len

    left_pad = max(0, -start)
    right_pad = max(0, end - len(seq))
    clipped_start = max(0, start)
    clipped_end = min(len(seq), end)
    window = ("N" * left_pad) + seq[clipped_start:clipped_end] + ("N" * right_pad)
    if strand == "-":
        window = revcomp(window)
    return window.upper()


def parse_transcripts(gff_path: Path) -> dict[str, list[ExonRecord]]:
    transcripts: dict[str, list[ExonRecord]] = {}
    current_id: str | None = None
    current_exons: list[ExonRecord] = []

    def flush() -> None:
        nonlocal current_id, current_exons
        if current_id is not None:
            transcripts[current_id] = list(current_exons)
        current_id = None
        current_exons = []

    with gff_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            feature = fields[2]
            attrs = fields[8]
            if feature in {"transcript", "mRNA"}:
                flush()
                transcript_id = None
                for item in attrs.split(";"):
                    item = item.strip()
                    if item.startswith("ID="):
                        transcript_id = item[3:]
                        break
                current_id = transcript_id
            elif feature == "exon" and current_id is not None:
                current_exons.append(
                    ExonRecord(
                        chrom=fields[0],
                        start=int(fields[3]),
                        end=int(fields[4]),
                        strand=fields[6],
                    )
                )
    flush()
    return transcripts


def build_site_rows(
    transcripts: dict[str, list[ExonRecord]],
    genome: dict[str, str],
    upstream: int,
    downstream: int,
) -> tuple[list[dict[str, object]], set[str]]:
    rows: list[dict[str, object]] = []
    seen_transcripts: set[str] = set()
    for transcript_id, exons in transcripts.items():
        if len(exons) < 2:
            continue
        seen_transcripts.add(transcript_id)
        strand = exons[0].strand
        chrom = exons[0].chrom
        for intron_index in range(1, len(exons)):
            prev_exon = exons[intron_index - 1]
            curr_exon = exons[intron_index]
            if strand == "+":
                donor_coord = prev_exon.end
                acceptor_coord = curr_exon.start - 1
            else:
                donor_coord = curr_exon.start
                acceptor_coord = prev_exon.end
            rows.append(
                {
                    "transcript_id": transcript_id,
                    "intron_index": intron_index,
                    "site_type": "donor",
                    "seq": extract_site_window(
                        genome, chrom, donor_coord, strand, upstream, downstream
                    ),
                    "intron_half_length": max(1, (curr_exon.start - prev_exon.end) // 2),
                }
            )
            rows.append(
                {
                    "transcript_id": transcript_id,
                    "intron_index": intron_index,
                    "site_type": "acceptor",
                    "seq": extract_site_window(
                        genome, chrom, acceptor_coord, strand, upstream, downstream
                    ),
                    "intron_half_length": max(1, (curr_exon.start - prev_exon.end) // 2),
                }
            )
    return rows, seen_transcripts


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--transcripts-gff", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--model-manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--device", default="auto")
    parser.add_argument("--batch-size", type=int, default=1024)
    args = parser.parse_args()

    manifest_path = Path(args.model_manifest)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    upstream = int(manifest["window_upstream"])
    downstream = int(manifest["window_downstream"])
    donor_model_path = manifest_path.parent / str(manifest["donor_checkpoint"])
    acceptor_model_path = manifest_path.parent / str(manifest["acceptor_checkpoint"])

    genome = load_genome(Path(args.genome))
    transcripts = parse_transcripts(Path(args.transcripts_gff))
    site_rows, scored_transcripts = build_site_rows(transcripts, genome, upstream, downstream)

    scored_rows = cnn_v3.infer_site_scores(
        site_rows=site_rows,
        donor_model_path=str(donor_model_path),
        acceptor_model_path=str(acceptor_model_path),
        device=args.device,
        batch_size=args.batch_size,
        sequence_transform="none",
        infer_use_amp=1,
        infer_amp_dtype="auto",
        infer_compile=0,
        infer_compile_mode="off",
    )

    donor_min: dict[str, float] = defaultdict(lambda: 10000.0)
    acceptor_min: dict[str, float] = defaultdict(lambda: 10000.0)
    junction_min: dict[str, float] = defaultdict(lambda: 10000.0)
    for row in scored_rows:
        transcript_id = str(row["transcript_id"])
        score = float(row["score"])
        if row["site_type"] == "donor":
            donor_min[transcript_id] = min(donor_min[transcript_id], score)
        else:
            acceptor_min[transcript_id] = min(acceptor_min[transcript_id], score)

    for transcript_id in scored_transcripts:
        junction_min[transcript_id] = donor_min[transcript_id] + acceptor_min[transcript_id]

    with Path(args.output).open("w", encoding="utf-8") as handle:
        for transcript_id in transcripts:
            fix_score = junction_min.get(transcript_id, 10000.0)
            donor_score = donor_min.get(transcript_id, 10000.0)
            acceptor_score = acceptor_min.get(transcript_id, 10000.0)
            handle.write(
                f"{transcript_id} "
                f"{fix_score:.6f} "
                f"{fix_score:.6f} "
                f"{fix_score:.6f} "
                f"{fix_score:.6f} "
                f"{donor_score:.6f} "
                f"{acceptor_score:.6f}\n"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
