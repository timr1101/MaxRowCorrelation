"""Read scalar Monte Carlo measurements written by the C++ simulation drivers."""

from pathlib import Path
import warnings

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def parse_filename(filename: str) -> tuple[int, float, int]:
    """Return lattice size, temperature and trial index from an L_T_p file stem."""
    try:
        size, temperature, trial = filename.split("_")
        return int(size), float(temperature), int(trial)
    except ValueError as error:
        raise ValueError(f"Expected filename format L_T_p, got {filename!r}") from error


def _measurements(directory):
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(f"No such run directory: {directory}")

    files = []
    for path in directory.glob("*.npy"):
        try:
            key = parse_filename(path.stem)
        except ValueError:
            warnings.warn(f"Skipping unrelated file {path.name}", stacklevel=2)
            continue
        files.append((key, path))
    if not files:
        raise FileNotFoundError(f"No L_T_p.npy measurements in {directory}")

    for key, path in sorted(files):
        values = np.load(path, allow_pickle=False)
        if values.ndim != 1:
            raise ValueError(f"Expected a 1-D measurement array in {path}, got {values.shape}")
        yield key, values.astype(np.float64, copy=False)


def load_run(directory) -> pd.DataFrame:
    """Return samples in L, T, p order, with a missing value for an empty trial."""
    frames = (
        pd.DataFrame({
            "L": size, "T": temperature, "p": trial,
            "O": values if values.size else [np.nan],
        })
        for (size, temperature, trial), values in _measurements(directory)
    )
    return pd.concat(frames, ignore_index=True)


def trial_stats(directory) -> pd.DataFrame:
    """Reduce each measurement file to its count, mean and population variance."""
    rows = []
    for (size, temperature, trial), values in _measurements(directory):
        values = values[~np.isnan(values)]
        mean = values.mean() if values.size else np.nan
        variance = values.var() if values.size else np.nan
        rows.append((size, temperature, trial, values.size, mean, variance))
    return pd.DataFrame(rows, columns=["L", "T", "p", "count", "meanO", "variance"])


def pooled_stats(trials: pd.DataFrame, dim: int, sites_per_cell: int = 1) -> pd.DataFrame:
    """Pool within- and between-trial variance, weighting every measurement equally."""
    rows = []
    for (size, temperature), group in trials.groupby(["L", "T"]):
        measured = group.loc[group["count"] > 0]
        if measured.empty:
            rows.append((size, temperature, np.nan, np.nan))
            continue
        counts = measured["count"]
        means = measured["meanO"]
        mean = np.average(means, weights=counts)
        variance = np.average(measured["variance"] + (means - mean) ** 2, weights=counts)
        rows.append((size, temperature, mean, sites_per_cell * size**dim * variance))
    return pd.DataFrame(rows, columns=["L", "T", "meanO", "dO"])


def compute_stats(df_long: pd.DataFrame, dim: int, sites_per_cell: int = 1) -> pd.DataFrame:
    """Compute the pooled mean and N times the population variance from individual samples."""
    values = df_long["O"].astype(np.float64)
    groups = values.groupby([df_long["L"], df_long["T"]])
    stats = pd.DataFrame({"meanO": groups.mean(), "dO": groups.var(ddof=0)}).reset_index()
    stats["dO"] *= sites_per_cell * stats["L"] ** dim
    return stats


def plot_by_size(series, column, ylabel, T_crit=None, path=None):
    """Plot one curve per observable and lattice size, showing or saving the figure."""
    from matplotlib import pyplot as plt

    if any(frame.empty for _, frame in series):
        raise ValueError("Cannot plot an empty statistics table.")

    fig, ax = plt.subplots(figsize=(6, 4))
    try:
        for name, frame in series:
            for size, group in frame.sort_values(["L", "T"]).groupby("L"):
                label = f"{name}, L = {size}" if name else f"L = {size}"
                ax.plot(group["T"], group[column], marker="o", ms=3, lw=1.4, label=label)
        if T_crit is not None:
            ax.axvline(T_crit, ls="--", color="gray", label=fr"$T_c = {T_crit:.3f}$")
        ax.set(xlabel="Temperature $T$", ylabel=ylabel)
        ax.legend()
        fig.tight_layout()
        if path is None:
            plt.show()
        else:
            fig.savefig(path, dpi=400)
            print(f"Saved {path}")
    finally:
        plt.close(fig)
