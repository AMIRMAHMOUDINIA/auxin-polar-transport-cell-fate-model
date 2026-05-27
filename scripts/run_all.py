"""Run all example simulations and regenerate project figures/data."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(PROJECT_ROOT / "src"))

from auxin_model import (  # noqa: E402
    SingleCellParams,
    TissueParams,
    simulate_single_cell,
    simulate_tissue,
    fate_switch,
    run_fate_parameter_scan,
)
from plotting import (  # noqa: E402
    plot_single_cell_comparison,
    plot_tissue_heatmap,
    plot_final_distribution,
    plot_fate_threshold,
    plot_fate_parameter_scan,
)

FIGURES = PROJECT_ROOT / "figures"
PROCESSED = PROJECT_ROOT / "data" / "processed"
FIGURES.mkdir(exist_ok=True)
PROCESSED.mkdir(parents=True, exist_ok=True)


def main() -> None:
    # Notebook 1-equivalent: single-cell dynamics.
    single_results = {
        "baseline": simulate_single_cell(SingleCellParams()),
        "high production": simulate_single_cell(SingleCellParams(production=0.55)),
        "high degradation": simulate_single_cell(SingleCellParams(degradation=0.35)),
    }
    plot_single_cell_comparison(
        single_results,
        FIGURES / "single_cell_parameter_comparison.png",
    )

    # Notebook 2-equivalent: multicell polar transport.
    tissue_params = TissueParams()
    tissue_profile, auxin_matrix = simulate_tissue(params=tissue_params)
    final_auxin = auxin_matrix[-1]
    plot_tissue_heatmap(auxin_matrix, t_end=80.0, output_path=FIGURES / "polar_transport_heatmap.png")
    plot_final_distribution(final_auxin, FIGURES / "final_auxin_distribution.png")

    final_profile = pd.DataFrame({
        "cell": np.arange(1, tissue_params.n_cells + 1),
        "final_auxin": final_auxin,
    })
    final_profile.to_csv(PROCESSED / "final_auxin_profile.csv", index=False)

    # Notebook 3-equivalent: fate switching and parameter scan.
    threshold = 0.75
    fate = fate_switch(final_auxin, threshold=threshold)
    plot_fate_threshold(final_auxin, threshold, fate, FIGURES / "fate_switch_threshold.png")

    scan = run_fate_parameter_scan(
        input_strength_values=np.linspace(0.15, 0.75, 7),
        threshold_values=np.linspace(0.50, 1.20, 8),
        base_params=tissue_params,
    )
    scan.to_csv(PROCESSED / "fate_parameter_scan.csv", index=False)
    plot_fate_parameter_scan(scan, FIGURES / "fate_parameter_scan.png")

    print("Finished. Figures and processed CSV files were regenerated.")


if __name__ == "__main__":
    main()
