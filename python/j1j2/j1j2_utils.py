"""Order-parameter analysis for the honeycomb lattice with N = 2L² sites."""

from pathlib import Path

if __package__ and "." in __package__:
    from .. import spin_analysis
else:
    # Support the standalone plotting script and interactive imports from this directory.
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import spin_analysis


parse_filename = spin_analysis.parse_filename
load_run = spin_analysis.load_run
trial_stats = spin_analysis.trial_stats


def compute_stats(df_long):
    return spin_analysis.compute_stats(df_long, dim=2, sites_per_cell=2)


def pooled_stats(trials):
    return spin_analysis.pooled_stats(trials, dim=2, sites_per_cell=2)


def plot_O(df_stats_O, df_stats_Q, T_crit=None, path=None, *, labels=("O", "Q")):
    series = [(labels[0], df_stats_O), (labels[1], df_stats_Q)]
    spin_analysis.plot_by_size(series, "meanO", "Mean order parameter", T_crit, path)


def plot_dO(df_stats, T_crit=None, path=None, *, ylabel=r"$\delta O$"):
    spin_analysis.plot_by_size([("", df_stats)], "dO", ylabel, T_crit, path)
