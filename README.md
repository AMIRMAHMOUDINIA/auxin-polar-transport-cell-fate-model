# Auxin Dynamics and Cell Fate Switching Model

A compact Python project exploring how simplified auxin dynamics, polar transport, and threshold-based responses can generate spatial cell-state patterns in a one-dimensional plant tissue.

This is a conceptual model, not a calibrated regeneration model. The aim is to practise mechanistic thinking in plant developmental biology: starting from a biological assumption, expressing it as an ordinary differential equation, solving the system, and checking how the behaviour changes when parameters are modified.

## Why this project

Plant regeneration depends on coordinated changes in cell identity, hormone signalling, and tissue organisation. Auxin is one of the main hormones involved in plant development, and polar auxin transport is a classic example of how local cell-level processes can produce tissue-level patterns.

I built this project to make that idea more concrete. Instead of treating regeneration only as a descriptive biological process, I wanted to work through a small quantitative example where hormone input, directional transport, and a threshold-like response are all visible in the model output.

## What the model does

The project is organised into three steps:

1. **Single-cell auxin dynamics**  
   A single cell produces, degrades, imports, and exports auxin. The model shows how auxin concentration approaches a steady state under different parameter settings.

2. **Multicell polar transport**  
   A row of cells exchanges auxin with neighbouring cells. Passive movement and a simplified PIN-like directional export term are used to explore how polarity changes the final auxin profile.

3. **Threshold-based cell fate switching**  
   Cells that exceed a defined auxin threshold are marked as crossing a simplified regeneration-competence threshold. This is a proxy for a cell-state decision, not a real gene-expression model.

## Model overview

For the single-cell model:

```text
dA/dt = production - degradation*A - export*A + import
```

For the multicell model:

```text
dA_i/dt = production_i - degradation_i*A_i
          + incoming fluxes from neighbouring cells
          - outgoing fluxes to neighbouring cells
```

The fate rule is deliberately simple:

```text
cell fate = 1 if auxin >= threshold
cell fate = 0 if auxin < threshold
```

Here, `1` represents a cell that crossed the simplified threshold used in this project.

## Example outputs

Single-cell auxin dynamics under different parameter settings:

![Single-cell auxin dynamics](figures/single_cell_parameter_comparison.png)

Auxin dynamics across a polarised cell file:

![Polar transport heatmap](figures/polar_transport_heatmap.png)

Final auxin profile and threshold-based fate switching:

![Final auxin distribution](figures/final_auxin_distribution.png)

![Threshold-based cell fate switching](figures/fate_switch_threshold.png)

## Repository structure

```text
auxin-regeneration-model/
├── README.md
├── requirements.txt
├── environment.yml
├── LICENSE
├── notebooks/
│   ├── 01_single_cell_auxin_dynamics.ipynb
│   ├── 02_multicell_polar_transport.ipynb
│   └── 03_cell_fate_switching.ipynb
├── src/
│   ├── auxin_model.py
│   └── plotting.py
├── scripts/
│   └── run_all.py
├── figures/
└── data/
    └── processed/
```

## How to run

Install the required packages:

```bash
pip install -r requirements.txt
```

Regenerate all figures and processed outputs:

```bash
python scripts/run_all.py
```

Or open the notebooks in order:

```text
notebooks/01_single_cell_auxin_dynamics.ipynb
notebooks/02_multicell_polar_transport.ipynb
notebooks/03_cell_fate_switching.ipynb
```

## Main outputs

The workflow generates:

- simulated single-cell auxin trajectories,
- a time-by-cell auxin heatmap,
- final spatial auxin profiles,
- a threshold-based fate-switching visualisation,
- a parameter scan showing how input strength and threshold affect the number of switched cells.

Processed numerical outputs are saved in `data/processed/`, and figures are saved in `figures/`.

## Interpretation

The model shows that even a small set of assumptions can produce interpretable spatial patterns. Increasing auxin input raises the local concentration near the input zone, while directional transport changes where auxin accumulates across the cell file. Once a threshold is applied, a continuous hormone profile is converted into a discrete cell-state pattern.

The main value of the project is not prediction. Its value is in the modelling workflow: defining assumptions, checking the output, and keeping the biological interpretation proportionate to the simplicity of the model.

## Limitations

This project does not include:

- real tissue geometry,
- measured kinetic parameters,
- dynamic PIN localisation,
- auxin-cytokinin interactions,
- gene regulatory networks,
- cell division,
- mechanical feedback,
- stochastic cell behaviour,
- reporter-expression or microscopy data.

The results should therefore be interpreted qualitatively. The model is an exploratory tool for thinking about hormone-driven pattern formation, not a validated model of plant regeneration.

## Possible extensions

Future work could include:

- two-dimensional tissue geometry,
- dynamic PIN localisation,
- stochastic fate switching,
- auxin-cytokinin interaction,
- coupling to cell division,
- calibration with reporter data,
- comparison with microscopy-based pattern measurements.

## References

Grieneisen, V. A., Xu, J., Marée, A. F. M., Hogeweg, P., & Scheres, B. (2007). Auxin transport is sufficient to generate a maximum and gradient guiding root growth. *Nature*, 449, 1008–1013. https://doi.org/10.1038/nature06215

Jönsson, H., Heisler, M. G., Shapiro, B. E., Meyerowitz, E. M., & Mjolsness, E. (2006). An auxin-driven polarized transport model for phyllotaxis. *Proceedings of the National Academy of Sciences*, 103(5), 1633–1638. https://doi.org/10.1073/pnas.0509839103

Smith, R. S., Guyomarc'h, S., Mandel, T., Reinhardt, D., Kuhlemeier, C., & Prusinkiewicz, P. (2006). A plausible model of phyllotaxis. *Proceedings of the National Academy of Sciences*, 103(5), 1301–1306. https://doi.org/10.1073/pnas.0510457103
