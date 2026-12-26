"""Read QuantStudio / Applied Biosystems qPCR exports.

The instrument writes an Excel workbook in which every sheet begins with a
block of run metadata (block type, calibration dates, chemistry, instrument
serial, and so on) before the real table starts. The number of preamble rows
is not fixed, so each sheet is scanned for its header row rather than assuming
a row index.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

# Sheets the pipeline knows how to read, and the first column of each table.
_SHEET_ANCHORS = {
    "Sample Setup": "Well",
    "Amplification Data": "Well",
    "Results": "Well",
    "Melt Curve Raw Data": "Well",
    "Melt Curve Result": "Well",
}

# The instrument writes the Ct column as "CT", "Ct" or "Cт" (Cyrillic te)
# depending on firmware version and locale.
_CT_ALIASES = ("CT", "Ct", "Cт", "Cq")


@dataclass
class Run:
    """One qPCR run loaded from a single instrument export."""

    path: Path
    metadata: dict[str, str] = field(default_factory=dict)
    results: pd.DataFrame = field(default_factory=pd.DataFrame)
    amplification: pd.DataFrame = field(default_factory=pd.DataFrame)
    melt: pd.DataFrame = field(default_factory=pd.DataFrame)
    setup: pd.DataFrame = field(default_factory=pd.DataFrame)

    @property
    def name(self) -> str:
        return self.metadata.get("Experiment Name", self.path.stem)

    @property
    def chemistry(self) -> str:
        return self.metadata.get("Chemistry", "unknown")

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return f"<Run {self.name!r} wells={len(self.results)}>"


def _load_xls(path: Path, sheet: str) -> pd.DataFrame:
    """Read a sheet from a legacy .xls workbook using xlrd directly.

    pandas cannot help here. The instrument writes BIFF8 ``.xls``, which only
    xlrd 1.x can read, but pandas 3 refuses any xlrd older than 2.0.2 and
    xlrd 2.x dropped ``.xls`` support altogether. Calling xlrd ourselves
    sidesteps that conflict and keeps the dependency honest.
    """
    try:
        import xlrd
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError(
            "Reading legacy .xls exports needs xlrd 1.2: pip install 'xlrd<2.0'"
        ) from exc

    book = xlrd.open_workbook(path)
    if sheet not in book.sheet_names():
        return pd.DataFrame()

    worksheet = book.sheet_by_name(sheet)
    rows = [worksheet.row_values(r) for r in range(worksheet.nrows)]
    return pd.DataFrame(rows, dtype=object)


def _load_workbook(path: Path, sheet: str) -> pd.DataFrame:
    """Read one sheet with no header, or an empty frame if it is absent."""
    if path.suffix.lower() == ".xls":
        return _load_xls(path, sheet)
    try:
        return pd.read_excel(path, sheet_name=sheet, header=None,
                             dtype=object, engine="openpyxl")
    except ValueError:
        # Raised when the workbook has no sheet by that name.
        return pd.DataFrame()


def _read_sheet(path: Path, sheet: str, anchor: str) -> pd.DataFrame:
    """Return one sheet as a table, skipping the instrument's metadata preamble.

    The header row is found by scanning the first column for ``anchor``. Rows
    after the table (the instrument appends analysis settings below it) are
    dropped by cutting at the first row whose first column is blank.
    """
    raw = _load_workbook(path, sheet)
    if raw.empty:
        return pd.DataFrame()

    first_col = raw[0].astype(str).str.strip()
    matches = first_col.index[first_col == anchor]
    if len(matches) == 0:
        return pd.DataFrame()
    header_row = int(matches[0])

    header = [str(v).strip() for v in raw.iloc[header_row]]
    table = raw.iloc[header_row + 1 :].copy()
    table.columns = header

    # Keep only the contiguous block of real rows: the instrument writes a
    # blank line and then a settings block beneath the table.
    keep = table.iloc[:, 0].astype(str).str.strip().ne("")
    if (~keep).any():
        table = table.iloc[: int((~keep).idxmax()) - header_row - 1]

    table = table.loc[:, [c for c in table.columns if c and c != "nan"]]
    return table.reset_index(drop=True)


def _read_metadata(path: Path) -> dict[str, str]:
    """Pull the key/value preamble that precedes the Results table."""
    raw = _load_workbook(path, "Results")
    meta: dict[str, str] = {}
    if raw.empty:
        return meta
    for _, row in raw.iterrows():
        key = str(row[0]).strip()
        if key == "Well":
            break
        if key and key != "nan":
            value = row[1] if len(row) > 1 else ""
            meta[key] = "" if pd.isna(value) else str(value).strip()
    return meta


def _normalise_ct(df: pd.DataFrame) -> pd.DataFrame:
    """Rename whichever Ct spelling the instrument used to a plain ``Ct``."""
    for alias in _CT_ALIASES:
        if alias in df.columns:
            if alias != "Ct":
                df = df.rename(columns={alias: "Ct"})
            break
    if "Ct" in df.columns:
        # "Undetermined" wells become NaN so they propagate through the maths.
        df["Ct"] = pd.to_numeric(df["Ct"], errors="coerce")
    return df


def read_run(path: str | Path) -> Run:
    """Load one instrument export into a :class:`Run`.

    Works with the legacy ``.xls`` exports (which need ``xlrd``) and the newer
    ``.xlsx`` ones. Sheets the export does not contain are left empty rather
    than raising, because melt-curve sheets are absent when no melt stage ran.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)

    sheets = {name: _read_sheet(path, name, anchor)
              for name, anchor in _SHEET_ANCHORS.items()}

    results = _normalise_ct(sheets["Results"])
    for numeric in ("Ct Mean", "Ct SD", "Cq Conf", "Tm1", "Tm2", "Tm3",
                    "Quantity", "Ct Threshold"):
        if numeric in results.columns:
            results[numeric] = pd.to_numeric(results[numeric], errors="coerce")

    amp = sheets["Amplification Data"]
    for numeric in ("Cycle", "Rn", "Delta Rn"):
        if numeric in amp.columns:
            amp[numeric] = pd.to_numeric(amp[numeric], errors="coerce")

    melt = sheets["Melt Curve Raw Data"]
    for numeric in ("Temperature", "Fluorescence", "Derivative", "Reading"):
        if numeric in melt.columns:
            melt[numeric] = pd.to_numeric(melt[numeric], errors="coerce")

    return Run(
        path=path,
        metadata=_read_metadata(path),
        results=results,
        amplification=amp,
        melt=melt,
        setup=sheets["Sample Setup"],
    )


def read_runs(paths) -> list[Run]:
    """Load several exports, skipping duplicates of the same experiment.

    Re-exporting a run from the instrument software produces a new file with
    the same ``Experiment Name``; keeping both would double-count every well.
    """
    runs: list[Run] = []
    seen: set[str] = set()
    for p in paths:
        run = read_run(p)
        key = run.metadata.get("Experiment Name") or run.path.stem
        if key in seen:
            continue
        seen.add(key)
        runs.append(run)
    return runs
