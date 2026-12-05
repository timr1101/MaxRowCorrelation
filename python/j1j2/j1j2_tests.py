"""Plot Q and invariant Q from a honeycomb J1–J2 run."""

import argparse
from pathlib import Path

if __package__:
    from . import j1j2_utils
else:
    import j1j2_utils


T_C = 0.87
PROJECT_ROOT = Path(__file__).resolve().parents[2]
J1J2_FIG_DIR = PROJECT_ROOT / "figures" / "j1j2"
Q_DATA_DIR = PROJECT_ROOT / "data" / "experimental_Q"
INVARIANT_Q_DATA_DIR = PROJECT_ROOT / "data" / "experimental_InvariantQ"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run_id", default="R_1_AFM_test1", help="run ID used by the C++ simulation")
    parser.add_argument("--file_id", help="save PNGs with this prefix instead of displaying them")
    args = parser.parse_args()

    q_trials = j1j2_utils.trial_stats(Q_DATA_DIR / args.run_id)
    invariant_trials = j1j2_utils.trial_stats(INVARIANT_Q_DATA_DIR / args.run_id)
    for name, trials in [("Q", q_trials), ("Invariant Q", invariant_trials)]:
        zero_temperature = trials.loc[trials["T"] == 0, ["L", "T", "p", "meanO"]]
        if not zero_temperature.empty:
            print(f"{name} at T = 0")
            print(zero_temperature.to_string(index=False))

    q_stats = j1j2_utils.pooled_stats(q_trials)
    invariant_stats = j1j2_utils.pooled_stats(invariant_trials)
    mean_path = fluctuation_path = None
    if args.file_id:
        directory = J1J2_FIG_DIR / args.run_id
        directory.mkdir(parents=True, exist_ok=True)
        mean_path = directory / f"{args.file_id}_meanO.png"
        fluctuation_path = directory / f"{args.file_id}_dO.png"

    j1j2_utils.plot_O(q_stats, invariant_stats, T_C, mean_path, labels=("Q", "Invariant Q"))
    j1j2_utils.plot_dO(q_stats, T_C, fluctuation_path, ylabel=r"$\delta Q$")


if __name__ == "__main__":
    main()
