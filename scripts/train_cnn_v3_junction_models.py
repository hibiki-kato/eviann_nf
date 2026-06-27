#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Iterable


REPO_ROOT = Path(__file__).resolve().parents[2]
INTRONMODEL_SRC = REPO_ROOT / "IntronModel" / "src"
if str(INTRONMODEL_SRC) not in sys.path:
    sys.path.insert(0, str(INTRONMODEL_SRC))

from models import cnn, cnn_v3  # noqa: E402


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


def iter_training_records(
    path: Path,
    genome: dict[str, str],
    upstream: int,
    downstream: int,
) -> Iterable[tuple[str, str, str, str, int, int | None]]:
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            record_type = parts[0]
            if record_type not in {"don", "acc"}:
                continue
            chrom = parts[1]
            coord = int(parts[2])
            strand = parts[3]
            intron_half_length = int(float(parts[4])) if len(parts) > 4 else None
            site_type = "donor" if record_type == "don" else "acceptor"
            seq = extract_site_window(
                genome=genome,
                chrom=chrom,
                coord=coord,
                strand=strand,
                upstream=upstream,
                downstream=downstream,
            )
            yield site_type, seq, strand, chrom, coord, intron_half_length


def write_debug_records(
    src_path: Path,
    dst_path: Path,
    genome: dict[str, str],
    upstream: int,
    downstream: int,
) -> None:
    with dst_path.open("w", encoding="utf-8") as handle:
        for site_type, seq, strand, chrom, coord, intron_half_length in iter_training_records(
            src_path, genome, upstream, downstream
        ):
            half_text = "" if intron_half_length is None else f" {intron_half_length}"
            handle.write(
                f"DEBUG {site_type} {seq} {strand}{half_text} {chrom} {coord}\n"
            )


def build_model_args() -> argparse.Namespace:
    return argparse.Namespace(
        conv_channels="64,128,256,384",
        kernel_sizes="9,7,5,5",
        block_dilations="1,2,4,8",
        residual_channels="32,64,128,192",
        donor_conv_channels=None,
        acceptor_conv_channels=None,
        donor_kernel_sizes=None,
        acceptor_kernel_sizes=None,
        donor_block_dilations=None,
        acceptor_block_dilations=None,
        donor_residual_channels=None,
        acceptor_residual_channels=None,
        head_type="gap",
        fc_hidden=128,
    )


def build_task_params(batch_size: int, learning_rate: float) -> cnn.TaskTrainParams:
    return cnn.TaskTrainParams(
        batch_size=batch_size,
        lr=learning_rate,
        loss_name="focal",
        conv_channels=None,
        kernel_sizes=[9, 7, 5, 5],
        max_pool_size=1,
        conv_stride=1,
        head_type="gap",
        dropout=0.20,
        fc_hidden=128,
        weight_decay=1e-2,
        eta_min_ratio=1e-2,
        val_frac=0.2,
        grad_clip=5.0,
        pos_weight_cap=20.0,
        focal_gamma=2.0,
        focal_alpha_pos=None,
        asym_gamma_pos=0.0,
        asym_gamma_neg=4.0,
        asym_alpha_pos=None,
        f1_lambda=0.0,
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", required=True)
    parser.add_argument("--positive-introns", required=True)
    parser.add_argument("--negative-introns", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--upstream", type=int, default=100)
    parser.add_argument("--downstream", type=int, default=100)
    parser.add_argument("--epochs", type=int, default=12)
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--learning-rate", type=float, default=5e-4)
    parser.add_argument("--device", default="auto")
    parser.add_argument("--seed", type=int, default=1337)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    genome = load_genome(Path(args.genome))

    pos_debug = output_dir / "cnn_positive_introns.debug.txt"
    neg_debug = output_dir / "cnn_negative_introns.debug.txt"
    write_debug_records(
        Path(args.positive_introns), pos_debug, genome, args.upstream, args.downstream
    )
    write_debug_records(
        Path(args.negative_introns), neg_debug, genome, args.upstream, args.downstream
    )

    task_params = build_task_params(args.batch_size, args.learning_rate)
    model_args = build_model_args()
    window_len = args.upstream + args.downstream

    donor_ckpt = output_dir / "donor.cnn_v3.pt"
    acceptor_ckpt = output_dir / "acceptor.cnn_v3.pt"

    donor_summary = cnn_v3.train_task_model(
        task="donor",
        pos_path=str(pos_debug),
        neg_path=str(neg_debug),
        checkpoint_path=str(donor_ckpt),
        init_checkpoint_path=None,
        window_len=window_len,
        donor_len=window_len,
        acceptor_len=window_len,
        model_args=model_args,
        task_params=task_params,
        epochs=args.epochs,
        early_stop_patience=3,
        early_stop_min_delta=1e-3,
        seed=args.seed,
        lightweight=False,
        compile_model=False,
        compile_mode="off",
        device=args.device,
        use_amp=1,
        amp_dtype="auto",
        allow_tf32=1,
        cudnn_benchmark=1,
        deterministic=0,
        num_workers=0,
        prefetch_factor=2,
        persistent_workers=0,
        pin_memory=1,
        min_batch_size=64,
        max_oom_retries=4,
        quick_phase=False,
        validation_metric="max_f1",
    )
    acceptor_summary = cnn_v3.train_task_model(
        task="acceptor",
        pos_path=str(pos_debug),
        neg_path=str(neg_debug),
        checkpoint_path=str(acceptor_ckpt),
        init_checkpoint_path=None,
        window_len=window_len,
        donor_len=window_len,
        acceptor_len=window_len,
        model_args=model_args,
        task_params=task_params,
        epochs=args.epochs,
        early_stop_patience=3,
        early_stop_min_delta=1e-3,
        seed=args.seed,
        lightweight=False,
        compile_model=False,
        compile_mode="off",
        device=args.device,
        use_amp=1,
        amp_dtype="auto",
        allow_tf32=1,
        cudnn_benchmark=1,
        deterministic=0,
        num_workers=0,
        prefetch_factor=2,
        persistent_workers=0,
        pin_memory=1,
        min_batch_size=64,
        max_oom_retries=4,
        quick_phase=False,
        validation_metric="max_f1",
    )

    manifest = {
        "model_family": "cnn_v3",
        "window_upstream": args.upstream,
        "window_downstream": args.downstream,
        "window_len": window_len,
        "donor_checkpoint": donor_ckpt.name,
        "acceptor_checkpoint": acceptor_ckpt.name,
        "positive_debug": pos_debug.name,
        "negative_debug": neg_debug.name,
        "donor_summary": donor_summary,
        "acceptor_summary": acceptor_summary,
    }
    (output_dir / "cnn_models.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    (output_dir / "cnn_train_params.json").write_text(
        json.dumps(asdict(task_params), indent=2, ensure_ascii=False), encoding="utf-8"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
