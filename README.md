# Output-Constrained Secured Tracking Control for Distributed CPS under FDI Attacks

MATLAB simulation code and experiment records for my undergraduate thesis at Nanjing University of Information Science and Technology (NUIST):

> **输出约束下分布式信息物理系统抗 FDI 攻击控制性能研究**  
> *Output-Constrained Secured Tracking Control for Distributed Cyber-Physical Systems Against FDI Attacks*

The project studies how to keep a networked multi-manipulator system inside its **output safety bounds** while rejecting **false data injection (FDI) attacks**, and how to reduce **communication / control-update cost** via event-triggered quantized control.

---

## 1. What is inside

| Module | Idea |
|---|---|
| **BTE — Barrier Tracking Error** | Replaces the conventional tracking error with a barrier-shaped error. When the (possibly attacked) reference approaches the output boundary, the barrier term grows sharply and pushes the output back into the safe region. |
| **ETQC — Event-Triggered Quantized Control** | The control command is quantized and transmitted only when a trigger condition is satisfied, reducing the number of control updates over the network. |
| **Adaptive NN backstepping controller** | Backstepping + RBF neural network approximation + non-singular finite-time compensation, to handle unknown dynamics and disturbances. |
| **FDI attack model** | Corrupts the reference / neighbor information received by the distributed controllers. |
| **Plant** | Four single-link manipulators connected over a directed communication graph (N = 4). |

Everything is implemented as standalone MATLAB scripts (`R2019b+`, no extra toolbox required). Each experiment saves its result tables (`.xlsx`) and figures (`.png`) to the current folder.

---

## 2. Key results (from the thesis)

| Metric | Result |
|---|---|
| Constraint satisfaction under attack | **BTE: 100%** of subsystems stay within the output bound; conventional tracking-error controller: **25%** |
| 2× benchmark FDI attack | Worst subsystem peak **2.289** (bound 3.0) → **23.7% safety margin**, attack suppression ratio **> 4.37** |
| Barrier weight sweep (0.25× → 3.0×) | Worst-subsystem output peak **2.955 → 0.845 (−71.4%)**, but steady-state RMSE increases — a clear safety / accuracy trade-off |
| ETQC | Trigger count and quantization step have a **non-monotonic** effect: too coarse a setting can provoke compensatory high-frequency triggering |
| External disturbance | Peak and RMSE almost unchanged for matched sinusoidal disturbances up to amplitude 1.0 |
| Topologies | Original, chain and ring topologies all keep outputs within bounds without retuning; chain pushes the triggering burden toward the end node, ring balances it |

> These numbers are simulation results of the thesis. They are reproduced in `results/tables/*.xlsx`; see `docs/experiment_summary.md` for details.

---

## 3. Repository layout

```
.
├── src/
│   ├── exp1_bte_weight/      # Exp.1: barrier weight s_BTE sweep
│   ├── exp2_etqc/            # Exp.2: ETQC trigger threshold / quantization step
│   ├── exp3_fdi_attack/      # Exp.3: FDI attack strength robustness (BTE vs. conventional)
│   ├── exp4_topology/        # Exp.4: communication topology (original / chain / ring)
│   └── exp5_disturbance/     # Exp.5: external disturbance robustness
├── results/
│   ├── tables/               # Excel records exported by the scripts
│   └── figures/              # Key figures (renamed for readability)
└── docs/
    └── experiment_summary.md # Design of experiments, metrics and findings
```

### Mapping: thesis experiments → scripts

| Thesis experiment | Script | Output table | Key figure |
|---|---|---|---|
| 2× / 4.3 barrier weight | `src/exp1_bte_weight/Exp1_sBTE.m` (helper: `run_sim_exp1_fixed.m`) | `results/tables/exp1_bte_weight.xlsx` | `exp1_bte_weight.png` |
| 4.4 ETQC parameters | `src/exp2_etqc/Exp2_ETQC.m` | `results/tables/exp2_etqc.xlsx` | `exp2_etqc.png`, `exp2_trigger_interval.png` |
| 4.5 FDI attack strength | `src/exp3_fdi_attack/Exp3_Attack.m` | `results/tables/exp3_fdi_attack.xlsx` | `exp3_attack_robustness.png` |
| 4.7 Communication topology | `src/exp4_topology/Exp4_Topology.m` | `results/tables/exp4_topology.xlsx` | `exp4_topology.png`, `exp4_trigger_comparison.png` |
| 4.6 External disturbance | `src/exp5_disturbance/Exp5_Disturbance.m` | `results/tables/exp5_disturbance.xlsx` | `exp5_state_compare.png` |

---

## 4. How to run

```matlab
% MATLAB R2019b or newer
cd src/exp1_bte_weight
Exp1_sBTE            % runs the sweep, writes figures + xlsx to the current folder
```

Each script is self-contained; `Run_Exp1_sBTE.m` and `run_sim_exp1_fixed.m` are helper / alternative runners for the first experiment. A full sweep takes a few minutes on a laptop CPU (the original runs used a normal desktop and no GPU).

---

## 5. Notes and limitations

- This repository contains **simulation code**, not real robot experiments. The plant is a four-single-link-manipulator model.
- Parameters follow the thesis' benchmark configuration; they are written at the top of each script so you can change `N`, `Mi/Ci/Gi`, attack magnitude, topology matrix, trigger threshold `delta` / quantization step `v`, etc.
- The scripts were written during thesis work; some comments are in Chinese.
- The full thesis PDF is not included in the repository to avoid exposing personal information; I can share the abstract / results on request.

## 6. License

MIT License. See [LICENSE](LICENSE).
