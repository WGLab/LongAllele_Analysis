"""Table IO: parquet preferred (schema contract, ROADMAP §3); transparent csv.gz
fallback when no parquet engine is installed (e.g. local test env). The reader
accepts either, so artifacts stay portable between local and server environments."""

import os

import pandas as pd


def _parquet_available():
    try:
        import pyarrow  # noqa: F401
        return True
    except ImportError:
        try:
            import fastparquet  # noqa: F401
            return True
        except ImportError:
            return False


def write_table(df, path_parquet):
    """Write df to `<name>.parquet` (preferred) or `<name>.csv.gz` (fallback).
    Returns the path actually written."""
    if _parquet_available():
        df.to_parquet(path_parquet, index=False)
        return path_parquet
    fallback = path_parquet[:-len(".parquet")] + ".csv.gz" \
        if path_parquet.endswith(".parquet") else path_parquet + ".csv.gz"
    df.to_csv(fallback, index=False)
    return fallback


def read_table(path):
    """Read a table written by write_table. Accepts EITHER physical name:
    a literal .csv.gz/.csv path is read as csv (8-27: passing the on-disk
    csv.gz name used to hit the exists-check and be fed to read_parquet);
    a .parquet name falls back to its .csv.gz sibling when absent."""
    if path.endswith((".csv.gz", ".csv")):
        if os.path.exists(path):
            return pd.read_csv(path)
        raise FileNotFoundError(path)
    if os.path.exists(path):
        return pd.read_parquet(path)
    fallback = path[:-len(".parquet")] + ".csv.gz" \
        if path.endswith(".parquet") else path + ".csv.gz"
    if os.path.exists(fallback):
        return pd.read_csv(fallback)
    raise FileNotFoundError(f"neither {path} nor {fallback} exists")
