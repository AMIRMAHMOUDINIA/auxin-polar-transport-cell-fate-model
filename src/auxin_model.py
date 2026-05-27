"""Core ODE models for simplified auxin dynamics and fate switching.

The functions in this module are intentionally compact and interpretable.
They are not intended to be a calibrated biological model; instead they provide
an educational and portfolio-ready implementation of hormone dynamics,
polarized transport, and threshold-based cell fate decisions.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class SingleCellParams:
    """Parameters for the single-cell auxin ODE.

    Attributes
    ----------
    production:
        Constant auxin production rate.
    degradation:
        First-order auxin degradation coefficient.
    export:
        First-order export coefficient.
    import_rate:
        Constant auxin import term.
    """

    production: float = 0.35
    degradation: float = 0.20
    export: float = 0.10
    import_rate: float = 0.05


@dataclass(frozen=True)
class TissueParams:
    """Parameters for the multicell tissue model.

    Attributes
    ----------
    n_cells:
        Number of cells in the one-dimensional tissue.
    basal_production:
        Baseline auxin production rate in each cell.
    input_strength:
        Extra auxin production added to the input zone.
    input_width:
        Number of cells receiving additional auxin input.
    degradation:
        First-order degradation coefficient.
    diffusion:
        Passive transport coefficient between neighboring cells.
    pin_left:
        Active export coefficient from a cell toward its left neighbor.
    pin_right:
        Active export coefficient from a cell toward its right neighbor.
    """

    n_cells: int = 20
    basal_production: float = 0.05
    input_strength: float = 0.45
    input_width: int = 3
    degradation: float = 0.12
    diffusion: float = 0.025
    pin_left: float = 0.02
    pin_right: float = 0.12


def single_cell_ode(t: float, A: np.ndarray, params: SingleCellParams) -> np.ndarray:
    """Single-cell auxin ODE.

    dA/dt = production - degradation*A - export*A + import_rate
    """

    return np.array([
        params.production
        - params.degradation * A[0]
        - params.export * A[0]
        + params.import_rate
    ])


def simulate_single_cell(
    params: SingleCellParams = SingleCellParams(),
    initial_auxin: float = 0.0,
    t_end: float = 40.0,
    n_points: int = 300,
) -> pd.DataFrame:
    """Simulate auxin dynamics in a single cell."""

    t_eval = np.linspace(0, t_end, n_points)
    solution = solve_ivp(
        fun=lambda t, y: single_cell_ode(t, y, params),
        t_span=(0, t_end),
        y0=[initial_auxin],
        t_eval=t_eval,
        rtol=1e-8,
        atol=1e-10,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    return pd.DataFrame({"time": solution.t, "auxin": solution.y[0]})


def make_production_profile(params: TissueParams) -> np.ndarray:
    """Create a production profile with extra input on the left side of the tissue."""

    production = np.full(params.n_cells, params.basal_production, dtype=float)
    production[: params.input_width] += params.input_strength
    return production


def tissue_ode(t: float, A: np.ndarray, params: TissueParams) -> np.ndarray:
    """ODE system for a one-dimensional file of plant cells.

    Transport has two components:
    1. Passive diffusion between neighboring cells.
    2. Directional PIN-like active export to left and right neighbors.

    The active term is deliberately simplified. It captures the modelling idea
    of directional polarity without claiming to reproduce real PIN trafficking.
    """

    n = params.n_cells
    dA = make_production_profile(params) - params.degradation * A

    for i in range(n - 1):
        j = i + 1

        # Passive diffusion from i to j. Positive means net movement i -> j.
        passive_flux = params.diffusion * (A[i] - A[j])

        # Active export terms. pin_right moves auxin i -> j; pin_left moves j -> i.
        active_i_to_j = params.pin_right * A[i]
        active_j_to_i = params.pin_left * A[j]

        net_flux_i_to_j = passive_flux + active_i_to_j - active_j_to_i

        dA[i] -= net_flux_i_to_j
        dA[j] += net_flux_i_to_j

    return dA


def simulate_tissue(
    params: TissueParams = TissueParams(),
    initial_auxin: float | Iterable[float] = 0.0,
    t_end: float = 80.0,
    n_points: int = 500,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Simulate auxin dynamics across a one-dimensional tissue.

    Returns
    -------
    profile_long:
        Long-format dataframe with columns time, cell, auxin.
    auxin_matrix:
        Matrix with shape (n_time_points, n_cells).
    """

    t_eval = np.linspace(0, t_end, n_points)
    if np.isscalar(initial_auxin):
        y0 = np.full(params.n_cells, float(initial_auxin))
    else:
        y0 = np.asarray(list(initial_auxin), dtype=float)
        if len(y0) != params.n_cells:
            raise ValueError("initial_auxin must have length equal to n_cells")

    solution = solve_ivp(
        fun=lambda t, y: tissue_ode(t, y, params),
        t_span=(0, t_end),
        y0=y0,
        t_eval=t_eval,
        rtol=1e-7,
        atol=1e-9,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    auxin_matrix = solution.y.T
    records = []
    for time_index, time_value in enumerate(solution.t):
        for cell_index in range(params.n_cells):
            records.append(
                {
                    "time": time_value,
                    "cell": cell_index + 1,
                    "auxin": auxin_matrix[time_index, cell_index],
                }
            )
    profile_long = pd.DataFrame.from_records(records)
    return profile_long, auxin_matrix


def fate_switch(auxin_values: np.ndarray, threshold: float = 0.8) -> np.ndarray:
    """Apply a threshold-based fate switch.

    Returns a binary array where 1 indicates that the simplified
    regeneration-competence threshold has been crossed.
    """

    return (np.asarray(auxin_values) >= threshold).astype(int)


def run_fate_parameter_scan(
    input_strength_values: Iterable[float],
    threshold_values: Iterable[float],
    base_params: TissueParams = TissueParams(),
) -> pd.DataFrame:
    """Scan hormone input strength and fate threshold values.

    The output summarizes the number of cells crossing the fate threshold for
    each parameter combination.
    """

    rows = []
    for input_strength in input_strength_values:
        params = TissueParams(**{**base_params.__dict__, "input_strength": float(input_strength)})
        _, matrix = simulate_tissue(params=params)
        final_auxin = matrix[-1]
        for threshold in threshold_values:
            fate = fate_switch(final_auxin, threshold=float(threshold))
            rows.append(
                {
                    "input_strength": float(input_strength),
                    "threshold": float(threshold),
                    "n_switched_cells": int(fate.sum()),
                    "fraction_switched": float(fate.mean()),
                }
            )
    return pd.DataFrame(rows)
