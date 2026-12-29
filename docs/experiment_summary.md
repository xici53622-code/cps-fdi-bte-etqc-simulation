# Experiment Summary

This note summarizes the six simulation studies used in the thesis. All experiments use four single-link manipulators (N = 4), output bound 3.0, and an FDI attack on the reference / communication channel.

Metrics:
- **Output peak** — max |y_i(t)|; must stay below the bound.
- **RMSE (last 30 s)** — steady-state tracking accuracy.
- **Trigger count / average interval** — communication and computation cost.

## Exp.1 Barrier weight sweep
- Vary `s_BTE` from 0.25× to 3.0× benchmark.
- Larger weight → lower output peak (worst subsystem 2.955 → 0.845, −71.4%; safety margin 1.5% → 71.8%).
- Side effect: RMSE increases monotonically (worst subsystem 0.118 → 1.126), and trigger count is non-monotonic (decreases ~20.6% at 1.0×, then rises again).
- Takeaway: weight is a safety/accuracy knob; the thesis gives a tuning range per scenario.

## Exp.2 ETQC parameters
- Vary trigger threshold and quantization step across four configurations (fine / benchmark / standard / coarse).
- Coarser settings reduce updates only up to a point; overly coarse quantization degrades accuracy and triggers compensatory high-frequency updates.
- Output peak and RMSE remain nearly identical across configurations (e.g. worst-subsystem peak 1.873–1.874, RMSE 0.157–0.158), showing strong robustness of the closed-loop performance to quantization / delay, while trigger frequency is sensitive.
- Recommended setting around 2.0 in the normalized sweep for this benchmark.

## Exp.3 FDI attack strength
- Compare BTE controller with a conventional tracking-error controller under 0.2×–2.0× benchmark attack.
- Conventional controller: only 25% of subsystems satisfy the output bound (two subsystems peak around 3.91, the worst exceeds 10).
- BTE: 100% constraint satisfaction; at 2.0× attack the worst subsystem peaks at 2.289 (23.7% margin), attack suppression ratio > 4.37.

## Exp.4 Communication topology
- Topologies: original directed graph, chain, ring.
- BTE keeps all outputs within the bound in all three, without retuning.
- Chain topology: tracking error decays along the chain; the end node prioritizes safety over tracking and triggers most often.
- Ring topology: balances trigger loads across nodes.
- Algebraic connectivity analysis: the existence of a feedback loop matters more than mere connectivity strength.

## Exp.5 External disturbance
- Matched sinusoidal disturbance with amplitude up to 1.0.
- Output peak and RMSE almost unchanged, indicating the RBF adaptive approximation and finite-time feedback absorb the disturbance.

## Reproducing figures
Run each script in its folder; the `.xlsx` files are also stored in `results/tables/`. Figure files were renamed from the thesis' working names for clarity (e.g. `Exp1_sBTE_Effect（新）.png` → `exp1_bte_weight.png`).
