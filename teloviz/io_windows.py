"""Input readers for teloviz (spec section 3).

- ``load_windows``: the required tidk ``*_telomeric_repeat_windows.tsv``.
- ``load_fai``: an optional ``samtools faidx`` ``.fai`` for exact lengths.
- ``load_ends``: an optional ``tidk ends`` ``*.ends.tsv`` for position-aware calls.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

# tidk column -> internal column
_COLMAP = {
    "id": "id",
    "window": "window",
    "forward_repeat_number": "forward",
    "reverse_repeat_number": "reverse",
    "telomeric_repeat": "motif",
}


class TelovizInputError(ValueError):
    """Raised when an input file is missing required columns or malformed."""


def load_windows(path: Path) -> pd.DataFrame:
    """Load a tidk windows TSV into columns id/window/forward/reverse/motif."""
    df = pd.read_csv(path, sep="\t")
    missing = [c for c in _COLMAP if c not in df.columns]
    if missing:
        raise TelovizInputError(
            f"{path}: missing required column(s): {', '.join(missing)} "
            f"(found: {', '.join(map(str, df.columns))})"
        )
    df = df[list(_COLMAP)].rename(columns=_COLMAP)
    for col in ("window", "forward", "reverse"):
        df[col] = pd.to_numeric(df[col], errors="raise").astype("int64")
    df["id"] = df["id"].astype(str)
    df["motif"] = df["motif"].astype(str)
    return df


def load_fai(path: Path) -> dict[str, int]:
    """Load sequence lengths from a ``.fai`` (columns: name, length, ...)."""
    fai = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["id", "length"])
    return {str(k): int(v) for k, v in zip(fai["id"], fai["length"])}


_ENDS_REQUIRED = ("id", "side", "status", "telomere_length", "offset")


def load_ends(path: Path) -> dict:
    """Load ``tidk ends`` TSV into ``{(id, "start"|"end"): EndRecord}``."""
    from .calling import EndRecord

    df = pd.read_csv(path, sep="\t", na_values=["NA"], keep_default_na=True)
    missing = [c for c in _ENDS_REQUIRED if c not in df.columns]
    if missing:
        raise TelovizInputError(
            f"{path}: not a tidk ends table; missing column(s): {', '.join(missing)} "
            f"(found: {', '.join(map(str, df.columns))})"
        )
    out: dict = {}
    for row in df.itertuples(index=False):
        side = str(row.side)
        if side not in ("start", "end"):
            raise TelovizInputError(f"{path}: unexpected side {side!r} (start/end)")
        tl = None if pd.isna(row.telomere_length) else int(row.telomere_length)
        off = None if pd.isna(row.offset) else int(row.offset)
        out[(str(row.id), side)] = EndRecord(status=str(row.status),
                                             telomere_length=tl, offset=off)
    return out
