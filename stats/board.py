"""Read the DORAS pins board (parquet pins) from Python.

The board ``round1/figures_repro/DORASboard`` is the single analysis-ready
store: R reads it with ``pins::pin_read``; Python reads the same parquet pins
here, so both languages draw figures from one place.

Usage::

    from board import read_pin
    df = read_pin("exp25_reference_sweep")

Override the board location with the ``DORAS_BOARD`` environment variable.
"""

from __future__ import annotations

import glob
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_BOARD = os.path.normpath(os.path.join(HERE, "..", "DORASboard"))


def board_path() -> str:
    return os.environ.get("DORAS_BOARD", DEFAULT_BOARD)


def _latest_version_dir(board: str, name: str) -> str:
    pin_dir = os.path.join(board, name)
    if not os.path.isdir(pin_dir):
        raise FileNotFoundError(f"pin {name!r} not found in board {board}")
    versions = sorted(v for v in os.listdir(pin_dir) if os.path.isdir(os.path.join(pin_dir, v)))
    if not versions:
        raise FileNotFoundError(f"pin {name!r} has no versions")
    return os.path.join(pin_dir, versions[-1])


def read_pin(name: str, board: str | None = None) -> pd.DataFrame:
    """Read a board pin as a DataFrame (parquet pins only)."""
    board = board or board_path()
    latest = _latest_version_dir(board, name)
    parquet = glob.glob(os.path.join(latest, "*.parquet"))
    if parquet:
        return pd.read_parquet(parquet[0])
    rds = glob.glob(os.path.join(latest, "*.rds"))
    raise NotImplementedError(
        f"pin {name!r} is stored as rds (needs R to convert): {rds}"
    )


def list_pins(board: str | None = None) -> list[str]:
    """Names of every pin on the board."""
    board = board or board_path()
    return sorted(
        d for d in os.listdir(board) if os.path.isdir(os.path.join(board, d))
    )
