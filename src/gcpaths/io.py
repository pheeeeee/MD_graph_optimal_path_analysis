"""Tables, configuration hashes and run manifests."""
from __future__ import annotations

import datetime
import hashlib
import json
import platform
import sys
from pathlib import Path
from typing import Any, Dict, Union

import numpy as np
import pandas as pd
import scipy

PathLike = Union[str, Path]


def read_table(path: PathLike) -> pd.DataFrame:
    """Read a ``.parquet``, ``.csv`` or ``.tsv`` table (text floats parsed exactly, ``float_precision="round_trip"``)."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".parquet":
        return pd.read_parquet(path)
    if suffix == ".csv":
        return pd.read_csv(path, float_precision="round_trip")
    if suffix == ".tsv":
        return pd.read_csv(path, sep="\t", float_precision="round_trip")
    raise ValueError(f"{path}: unsupported table format (use .parquet, .csv or .tsv)")


def write_table(df: pd.DataFrame, path: PathLike) -> Path:
    """Write a table as ``.parquet`` (list columns kept) or ``.csv`` (list columns as space-separated text)."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".parquet":
        df.to_parquet(path, index=False)
    elif suffix == ".csv":
        out = df.copy()
        for c in out.columns:
            if out[c].map(lambda x: isinstance(x, (list, tuple, np.ndarray))).any():
                out[c] = out[c].map(lambda x: " ".join(str(v) for v in x))
        out.to_csv(path, index=False)
    else:
        raise ValueError(f"{path}: unsupported table format (use .parquet or .csv)")
    return path


def sha256(path: PathLike, chunk: int = 1 << 24) -> str:
    """SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(chunk):
            h.update(block)
    return h.hexdigest()


def config_hash(config: Dict[str, Any]) -> str:
    """``"sha256:"`` + the first 12 hex digits of the SHA-256 of the config as sorted, compact JSON."""
    blob = json.dumps(config, sort_keys=True, separators=(",", ":"), default=str)
    return "sha256:" + hashlib.sha256(blob.encode()).hexdigest()[:12]


def environment() -> Dict[str, str]:
    """Versions of Python and of the numerical libraries."""
    from . import __version__
    return {"gcpaths": __version__, "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "pandas": pd.__version__, "platform": sys.platform}


def _plain(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_plain(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [_plain(v) for v in obj.tolist()]
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_manifest(path: PathLike, manifest: Dict[str, Any]) -> Path:
    """Write a run manifest as JSON (numpy values converted)."""
    path = Path(path)
    path.write_text(json.dumps(_plain(manifest), indent=2, sort_keys=False) + "\n")
    return path


def now() -> str:
    return datetime.datetime.now().isoformat(timespec="seconds")
