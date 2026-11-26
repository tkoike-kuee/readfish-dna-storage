"""Readfish-compatible parasail aligner module.

This plugin is intentionally parasail-only. The mappy backend is not used for
real alignment work here; it is only kept as a logging-compatibility surface
when the `mappy` Python package is present.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from itertools import chain, repeat
from pathlib import Path
from typing import Iterable, Optional

from Bio import SeqIO
from readfish._config import Barcode, Region
from readfish._loggers import setup_logger
from readfish._utils import nice_join
from readfish.plugins.abc import AlignerABC
from readfish.plugins.utils import (
    Result,
    Strand,
    _summary_percent_reference_covered,
    count_dict_elements,
)
import parasail

UNMAPPED_PAF = "0\t0\t*\t*\t0\t0\t0\t0\t0\t0"


class Aligners(Enum):
    PARASAIL = "parasail"


try:
    from mappy import Alignment as _MappyAlignment
except Exception:  # pragma: no cover - optional dependency
    _MappyAlignment = None


if _MappyAlignment is not None:
    Alignment = _MappyAlignment
else:

    @dataclass(frozen=True)
    class Alignment:
        """Fallback compatibility object used only when `mappy` is unavailable."""

        ref_name: str
        target_length: int
        target_start: int
        target_end: int
        strand: int
        chunk_start: int
        chunk_end: int
        num_matches: int
        mapping_quality: str
        alignment_score: int
        read_length: int
        ref_length: int
        flags: int
        canonical: int
        secondary: int
        cigar: str
        cig: str


class _Aligner(AlignerABC):
    """Parasail-based aligner wrapper for Readfish."""

    def __init__(self, backend: Aligners, debug_log: Optional[str] = None, **kwargs):
        self.backend = backend
        self.logger = setup_logger(__name__, log_file=debug_log)
        self.aligner_params = kwargs
        self.score_rate = kwargs.pop("score_rate", 0.6)
        self.validate()
        self.aligner = None
        self.reference_lengths = self._load_reference_lengths()

    def validate(self) -> None:
        index: str = self.aligner_params["fn_idx_in"]
        file_extensions = [".fasta", ".fna", ".fsa", ".fa", ".fastq", ".fq"]
        file_extensions.extend([f"{f}.gz" for f in file_extensions])
        file_extensions.append(".mmi")

        if index and not Path(index).is_file():
            raise FileNotFoundError(f"{index} does not exist")
        if not any(index.lower().endswith(suffix) for suffix in file_extensions):
            raise RuntimeError(
                f"Provided index file appears to be of an incorrect type - should be one of {file_extensions}"
            )

    def _load_reference_lengths(self) -> dict[str, int]:
        index: str = self.aligner_params["fn_idx_in"]
        try:
            ref_list = list(SeqIO.parse(index, "fasta"))
        except Exception as exc:
            raise RuntimeError(f"Could not read reference file {index}") from exc

        return {ref.name: len(ref.seq) for ref in ref_list}

    def disconnect(self) -> None:
        return

    @property
    def initialised(self) -> bool:
        """Return whether the reference backing the aligner has been loaded."""
        return bool(self.reference_lengths)

    def map_reads(self, basecall_results: Iterable[Result]) -> Iterable[Result]:
        """Map reads with the parasail backend and emit log-friendly alignment records."""
        for result in self._parasail_wrapper(basecall_results):
            paf_info = f"{result.read_id}\t{len(result.seq)}"
            for al in result.alignment_data:
                self.logger.debug(f"{paf_info}\t{al}")
            if not result.alignment_data:
                self.logger.debug(f"{paf_info}\t{UNMAPPED_PAF}")
            yield result

    def _parasail_wrapper(self, basecalls: Iterable[Result]) -> Iterable[Result]:
        index: str = self.aligner_params["fn_idx_in"]
        try:
            ref_list = list(SeqIO.parse(index, "fasta"))
        except Exception as exc:
            raise RuntimeError(f"Could not read reference file {index}") from exc

        for result in basecalls:
            result.alignment_data = []
            for ref in ref_list:
                ref_name = ref.name
                ref_seq = str(ref.seq)
                rev_ref_seq = str(ref.seq.complement())

                score_threshold = len(ref_seq) * 5 * self.score_rate
                al_forward = parasail.sw_trace(
                    str(result.seq), ref_seq, 10, 1, parasail.nuc44
                )
                al_reverse = parasail.sw_trace(
                    str(result.seq), rev_ref_seq, 10, 1, parasail.nuc44
                )
                al, strand = (
                    (al_forward, +1)
                    if al_forward.score >= al_reverse.score
                    else (al_reverse, -1)
                )

                score = al.score
                target_start, target_end = 0, al.end_query + 1
                chunk_start, chunk_end = 0, al.end_ref + 1
                cig = al.cigar.decode.decode("utf-8")

                if score >= score_threshold:
                    mapped_name = ref_name
                else:
                    mapped_name = "miss"

                alignment = Alignment(
                    mapped_name,
                    target_end - target_start,
                    target_start,
                    target_end,
                    strand,
                    chunk_start,
                    chunk_end,
                    int(score / 5), # Convert score to number of matches (approximation)
                    "",
                    1,
                    1,
                    1,
                    0,
                    0,
                    0,
                    "",
                    cig,
                )
                result.alignment_data.append(alignment)

            yield result

    def describe(self, regions: list[Region], barcodes: list[Barcode]) -> str:
        description = []
        if self.initialised:
            description.append(
                f"Using the {self.backend.value} plugin. Using reference: {self.aligner_params['fn_idx_in']}.\n"
            )
            seq_names = set(self.reference_lengths)
            genome = self.reference_lengths
            ref_len = sum(genome.values()) * 2

            for condition, region_or_barcode_str in chain(
                zip(regions, repeat("Region", len(regions))),
                zip(barcodes.values(), repeat("Barcode", len(barcodes))),
            ):
                unique_contigs = set(condition.targets._targets[Strand.forward].keys())
                unique_contigs.update(
                    set(condition.targets._targets[Strand.reverse].keys())
                )
                num_unique_contigs = len(unique_contigs)
                pluralise = {1: ""}.get(num_unique_contigs, "s")
                num_in_ref_contigs = len(unique_contigs & seq_names)
                num_not_in_ref_contigs = len(unique_contigs - seq_names)
                warn_not_found = (
                    f"NOTE - The following {num_not_in_ref_contigs} {'contigs are listed as targets but have' if num_not_in_ref_contigs > 1 else 'contig is listed as a target but has'} not been found on the target reference:\n {nice_join(sorted(unique_contigs - seq_names), conjunction='and')}"
                    if num_not_in_ref_contigs
                    else ""
                )
                if warn_not_found:
                    raise SystemExit(warn_not_found)

                num_targets = count_dict_elements(condition.targets._targets)
                ref_covered = _summary_percent_reference_covered(
                    ref_len, condition.targets, genome
                )
                description.append(
                    f"""{region_or_barcode_str} {condition.name} has targets on {num_unique_contigs} contig{pluralise}, with {num_in_ref_contigs} found in the provided reference.
This {region_or_barcode_str.lower()} has {num_targets} total targets (+ve and -ve strands), covering approximately {ref_covered:.2%} of the genome.\n"""
                )
            return "\n".join(description)

        return "Aligner is not initialised yet. No reference has been provided, readfish will not proceed until the Aligner is initialised."
