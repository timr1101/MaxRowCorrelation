"""Analysis of maximal row correlation on lattices with N = L**dim sites."""

from pathlib import Path

if __package__ and "." in __package__:
    from .. import spin_analysis
else:
    # Support the standalone plotting script and interactive imports from this directory.
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import spin_analysis


MRC_DATA_DIR = spin_analysis.PROJECT_ROOT / "data" / "max_row_corr"
parse_filename = spin_analysis.parse_filename
compute_stats = spin_analysis.compute_stats


def load_run(run_id: str):
    """Load individual measurements for one maximal-row-correlation run."""
    return spin_analysis.load_run(MRC_DATA_DIR / run_id)


def run_stats(run_id: str, dim: int):
    """Summarize a run one measurement file at a time."""
    trials = spin_analysis.trial_stats(MRC_DATA_DIR / run_id)
    return spin_analysis.pooled_stats(trials, dim)


def plot_O(df_stats, T_crit=None, path=None):
    spin_analysis.plot_by_size([("", df_stats)], "meanO", r"$\langle O \rangle$", T_crit, path)


def plot_dO(df_stats, T_crit=None, path=None):
    spin_analysis.plot_by_size([("", df_stats)], "dO", r"$\delta O$", T_crit, path)
