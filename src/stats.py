from collections import Counter
from dataclasses import dataclass, field
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction
import pandas as pd


@dataclass
class SequenceStats:
    seq_id: str
    description: str
    length: int
    gc_content: float
    nucleotide_counts: dict[str, int]
    ambiguous_bases: int
    codon_counts: dict[str, int] = field(default_factory=dict)

    @property
    def at_content(self) -> float:
        return 1.0 - self.gc_content


def compute_sequence_stats(record: SeqRecord) -> SequenceStats:
    seq = str(record.seq).upper()
    counts = Counter(seq)

    standard_bases = {'A', 'T', 'G', 'C'}
    ambiguous = sum(v for k, v in counts.items() if k not in standard_bases)

    codon_counts = {}
    clean_seq = ''.join(b for b in seq if b in standard_bases)
    for i in range(0, len(clean_seq) - 2, 3):
        codon = clean_seq[i:i+3]
        if len(codon) == 3:
            codon_counts[codon] = codon_counts.get(codon, 0) + 1

    return SequenceStats(
        seq_id=record.id,
        description=record.description,
        length=len(seq),
        gc_content=gc_fraction(record.seq),
        nucleotide_counts=dict(counts),
        ambiguous_bases=ambiguous,
        codon_counts=codon_counts,
    )


def compute_all_stats(records: list[SeqRecord]) -> pd.DataFrame:
    stats_list = [compute_sequence_stats(r) for r in records]
    rows = []
    for s in stats_list:
        rows.append({
            "ID":                s.seq_id,
            "Description":       s.description,
            "Length (bp)":       s.length,
            "GC Content (%)":    round(s.gc_content * 100, 2),
            "AT Content (%)":    round(s.at_content * 100, 2),
            "A":                 s.nucleotide_counts.get("A", 0),
            "T":                 s.nucleotide_counts.get("T", 0),
            "G":                 s.nucleotide_counts.get("G", 0),
            "C":                 s.nucleotide_counts.get("C", 0),
            "Ambiguous Bases":   s.ambiguous_bases,
        })
    return pd.DataFrame(rows)


def aggregate_summary(df: pd.DataFrame) -> dict:
    return {
        "Total sequences":       len(df),
        "Total bases (bp)":      df["Length (bp)"].sum(),
        "Mean length (bp)":      round(df["Length (bp)"].mean(), 1),
        "Median length (bp)":    round(df["Length (bp)"].median(), 1),
        "Min length (bp)":       df["Length (bp)"].min(),
        "Max length (bp)":       df["Length (bp)"].max(),
        "Mean GC content (%)":   round(df["GC Content (%)"].mean(), 2),
        "Std GC content (%)":    round(df["GC Content (%)"].std(), 2),
        "Total ambiguous bases": df["Ambiguous Bases"].sum(),
    }