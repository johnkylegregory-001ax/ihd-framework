"""Data inventory and audit helpers for Jewel Statistics notebooks."""

from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import re
from typing import Iterable

import numpy as np


IGNORED_FILENAMES = {".gitkeep", ".DS_Store"}


@dataclass(frozen=True)
class FileRecord:
    """Metadata for one input file."""

    path: Path
    relative_path: Path
    suffix: str
    byte_count: int
    sha256: str | None = None


def file_sha256(path: Path, *, chunk_size: int = 1024 * 1024) -> str:
    """Return a SHA-256 digest for a file."""

    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def iter_data_files(root: Path, *, ignored_filenames: Iterable[str] = IGNORED_FILENAMES) -> list[Path]:
    """Return sorted data files below ``root``."""

    ignored = set(ignored_filenames)
    root = Path(root)
    if not root.exists():
        return []
    return sorted(path for path in root.glob("**/*") if path.is_file() and path.name not in ignored)


def build_file_inventory(raw_dir: Path, project_root: Path, *, include_hashes: bool = True):
    """Build a Pandas inventory table for raw data files."""

    import pandas as pd

    raw_dir = Path(raw_dir).resolve()
    project_root = Path(project_root).resolve()
    records: list[FileRecord] = []
    for path in iter_data_files(raw_dir):
        records.append(
            FileRecord(
                path=path,
                relative_path=path.relative_to(project_root),
                suffix=path.suffix.lower(),
                byte_count=path.stat().st_size,
                sha256=file_sha256(path) if include_hashes else None,
            )
        )

    return pd.DataFrame(
        [
            {
                "path": str(record.relative_path),
                "suffix": record.suffix,
                "bytes": record.byte_count,
                "sha256": record.sha256,
            }
            for record in records
        ],
        columns=["path", "suffix", "bytes", "sha256"],
    )


def compare_expected_files(inventory, expected):
    """Compare an observed inventory with an expected file manifest."""

    observed = inventory.copy()
    observed["filename"] = observed["path"].map(lambda value: Path(value).name)
    observed_files = observed[["filename", "path", "bytes", "sha256"]].drop_duplicates("filename")

    comparison = expected.merge(observed_files, on="filename", how="left")
    comparison["present"] = comparison["path"].notna()
    return comparison[
        ["filename", "present", "priority", "notebook", "jewel_role", "path", "bytes", "sha256"]
    ]


def standardize_column_names(columns: Iterable[object]) -> list[str]:
    """Convert incoming column labels to stable snake-case labels."""

    standardized: list[str] = []
    for column in columns:
        label = str(column).strip().lower()
        label = label.replace("%", "percent")
        for character in "[]()/\\{}":
            label = label.replace(character, " ")
        label = "_".join(label.replace("-", " ").split())
        standardized.append(label)
    return standardized


def safe_table_name(value: object) -> str:
    """Return a filesystem-safe snake-case name."""

    label = standardize_column_names([value])[0]
    label = re.sub(r"[^a-z0-9_]+", "_", label)
    label = re.sub(r"_+", "_", label).strip("_")
    return label or "table"


def column_audit(frame):
    """Return dtype and missing-value diagnostics for a Pandas DataFrame."""

    import pandas as pd

    row_count = len(frame)
    return pd.DataFrame(
        [
            {
                "column": column,
                "dtype": str(frame[column].dtype),
                "non_null": int(frame[column].notna().sum()),
                "missing": int(frame[column].isna().sum()),
                "missing_fraction": float(frame[column].isna().mean()) if row_count else 0.0,
            }
            for column in frame.columns
        ],
        columns=["column", "dtype", "non_null", "missing", "missing_fraction"],
    )


def _parse_numeric_sequence(raw: str) -> list[float]:
    return [
        float(match.group(0))
        for match in re.finditer(
            r"[-+]?(?:(?:\d+\.\d*)|(?:\.\d+)|(?:\d+))(?:[Ee][-+]?\d+)?",
            raw,
        )
    ]


def parse_key_value_array_text(path: Path):
    """Parse text files made of named numeric arrays into a rectangular table."""

    import pandas as pd

    arrays: dict[str, list[float]] = {}
    notes: list[str] = []
    section: str | None = None

    for raw_line in Path(path).read_text(errors="replace").splitlines():
        line = raw_line.strip()
        if not line:
            continue

        if "[" not in line or "]" not in line:
            if line.endswith(":"):
                section = safe_table_name(line[:-1])
            else:
                notes.append(line)
            continue

        bracket_start = line.find("[")
        prefix = line[:bracket_start]
        if ":" in prefix:
            key = prefix.rsplit(":", 1)[0]
        elif "=" in prefix:
            key = prefix.rsplit("=", 1)[0]
        else:
            notes.append(line)
            continue

        key = key.strip().strip("'\"")
        if section:
            key = f"{section}_{key}"
        key = safe_table_name(key)

        bracket_end = line.rfind("]")
        values = _parse_numeric_sequence(line[bracket_start + 1 : bracket_end])
        arrays[key] = values

    if not arrays:
        return pd.DataFrame(), notes

    max_length = max(len(values) for values in arrays.values())
    padded = {
        key: values + [np.nan] * (max_length - len(values))
        for key, values in arrays.items()
    }
    return pd.DataFrame(padded), notes


def _looks_like_header(row) -> bool:
    values = [value for value in row.tolist() if not _is_missing(value)]
    if len(values) < 2:
        return False
    return all(not _is_number_like(value) for value in values)


def _is_missing(value: object) -> bool:
    try:
        return bool(np.isnan(value))
    except TypeError:
        return value is None


def _is_number_like(value: object) -> bool:
    try:
        float(value)
    except (TypeError, ValueError):
        return False
    return True


def read_excel_sheets(path: Path) -> dict[str, object]:
    """Read workbook sheets into cleaned Pandas DataFrames."""

    import pandas as pd

    workbook = pd.read_excel(path, sheet_name=None, header=None)
    sheets = {}
    for sheet_name, raw in workbook.items():
        frame = raw.dropna(how="all").dropna(axis=1, how="all").reset_index(drop=True)
        if frame.empty:
            sheets[sheet_name] = frame
            continue

        if _looks_like_header(frame.iloc[0]):
            frame.columns = standardize_column_names(frame.iloc[0])
            frame = frame.iloc[1:].reset_index(drop=True)
        else:
            frame.columns = [f"col_{index:03d}" for index in range(frame.shape[1])]

        sheets[sheet_name] = frame
    return sheets


def clean_tabular_files(raw_root: Path, processed_dir: Path, project_root: Path):
    """Convert readable raw tables to standardized CSV and optional Parquet files."""

    import pandas as pd

    raw_root = Path(raw_root).resolve()
    processed_dir = Path(processed_dir).resolve()
    project_root = Path(project_root).resolve()
    processed_dir.mkdir(parents=True, exist_ok=True)

    outputs: list[dict[str, object]] = []
    for path in iter_data_files(raw_root):
        relative_source = path.relative_to(project_root)
        source_stem = safe_table_name(path.stem)

        if path.suffix.lower() == ".xlsx":
            for sheet_name, frame in read_excel_sheets(path).items():
                table_name = f"{source_stem}__{safe_table_name(sheet_name)}"
                outputs.append(
                    _write_clean_table(
                        frame,
                        processed_dir,
                        table_name,
                        relative_source,
                        sheet_name=sheet_name,
                    )
                )
        elif path.suffix.lower() == ".txt":
            frame, notes = parse_key_value_array_text(path)
            if frame.empty:
                continue
            record = _write_clean_table(
                frame,
                processed_dir,
                source_stem,
                relative_source,
                sheet_name=None,
            )
            record["notes"] = " | ".join(notes)
            outputs.append(record)
        elif path.suffix.lower() == ".csv":
            frame = pd.read_csv(path)
            frame.columns = standardize_column_names(frame.columns)
            outputs.append(
                _write_clean_table(
                    frame,
                    processed_dir,
                    source_stem,
                    relative_source,
                    sheet_name=None,
                )
            )

    return pd.DataFrame(outputs)


def _write_clean_table(frame, processed_dir: Path, table_name: str, relative_source: Path, *, sheet_name: str | None):
    csv_path = processed_dir / f"{table_name}.csv"
    parquet_path = processed_dir / f"{table_name}.parquet"

    frame.to_csv(csv_path, index=False)
    wrote_parquet = False
    try:
        frame.to_parquet(parquet_path, index=False)
        wrote_parquet = True
    except Exception:
        parquet_path = None

    return {
        "table_name": table_name,
        "source_path": str(relative_source),
        "sheet_name": sheet_name,
        "rows": int(frame.shape[0]),
        "columns": int(frame.shape[1]),
        "csv_path": str(csv_path),
        "parquet_path": str(parquet_path) if wrote_parquet else None,
    }

