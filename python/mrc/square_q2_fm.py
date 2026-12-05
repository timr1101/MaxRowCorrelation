"""Plot maximal row correlation for the square-lattice two-state Potts model."""

import argparse
from pathlib import Path

if __package__:
    from . import mrc_utils
else:
    import mrc_utils


T_C = 1.135
DIM = 2
MRC_FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "max_row_corr"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run_id", required=True, help="run ID used by the C++ simulation")
    parser.add_argument("--file_id", help="save PNGs with this prefix instead of displaying them")
    args = parser.parse_args()

    stats = mrc_utils.run_stats(args.run_id, DIM)
    mean_path = fluctuation_path = None
    if args.file_id:
        directory = MRC_FIG_DIR / args.run_id
        directory.mkdir(parents=True, exist_ok=True)
        mean_path = directory / f"{args.file_id}_meanO.png"
        fluctuation_path = directory / f"{args.file_id}_dO.png"

    mrc_utils.plot_O(stats, T_C, mean_path)
    mrc_utils.plot_dO(stats, T_C, fluctuation_path)


if __name__ == "__main__":
    main()
