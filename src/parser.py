import gzip
from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from typing import Generator


def _open_fasta(filepath: Path):
    if filepath.suffix == ".gz":
        return gzip.open(filepath, "rt")
    return open(filepath, "r")


def parse_fasta(filepath: str | Path) -> list[SeqRecord]:
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    with _open_fasta(path) as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    if not records:
        raise ValueError(f"No sequences parsed from: {path}")
    return records


def parse_fasta_streaming(filepath: str | Path) -> Generator[SeqRecord, None, None]:
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    with _open_fasta(path) as handle:
        yield from SeqIO.parse(handle, "fasta")