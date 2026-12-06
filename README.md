# Sweden Electrical Grid Optimization — AC Optimal Power Flow (AC-OPF)

[![Julia](https://img.shields.io/badge/Language-Julia-9558B2.svg?logo=julia&logoColor=white)](https://julialang.org/)
[![JuMP](https://img.shields.io/badge/Optimization-JuMP.jl-389826.svg)](https://jump.dev/)
[![Ipopt](https://img.shields.io/badge/Solver-Ipopt%20Interior--Point-blue.svg)](https://coin-or.github.io/Ipopt/)
[![Technical Report](https://img.shields.io/badge/Report-PDF-red.svg)](docs/Planning_of_Electricity_Production_and_Transmission.pdf)

A nonlinear **AC Optimal Power Flow (AC-OPF)** economic dispatch optimization model built in **Julia** using `JuMP` and `Ipopt`. The model minimizes total active power generation cost across an **11-node**, **15-corridor** electrical transmission grid serving **9 generators** and **7 consumers**, subject to nonlinear nodal active/reactive power balance equations, generation limits, voltage magnitude envelopes, and phase angle bounds.

📄 **Full Technical Report:** [`Planning_of_Electricity_Production_and_Transmission.pdf`](docs/Planning_of_Electricity_Production_and_Transmission.pdf)

---

## Table of Contents
- [Grid Topology & Network Data](#grid-topology--network-data)
- [Mathematical Formulation](#mathematical-formulation)
- [Optimization Results & Analysis](#optimization-results--analysis)
  - [Generator Dispatch & Production Cost](#generator-dispatch--production-cost)
  - [Power Flow Visualization & Voltage Profile](#power-flow-visualization--voltage-profile)
  - [Convexity & Reactive Flow Observations](#convexity--reactive-flow-observations)
- [Constraint Verification Suite](#constraint-verification-suite)
- [Repository Structure](#repository-structure)
- [Running the Solver](#running-the-solver)

---

## Grid Topology & Network Data

The transmission network comprises **11 nodes** connected by **15 undirected transmission lines** modeled with complex admittance $Y = G + jB$:

<p align="center">
  <img src="docs/assets/grid_topology.png" width="320" alt="11-Node Electrical Grid Topology" />
</p>

### Generators ($n = 9$) & Consumer Loads ($7$ nodes)

| Generator | Node | Max Capacity $M_i$ `[pu]` | Marginal Cost $h_i$ `[SEK/pu]` | Consumer | Node | Active Demand $D_j$ `[pu]` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $G_1$ | 2 | `0.02` | `175` | $C_1$ | 1 | `0.10` |
| $G_2$ | 2 | `0.15` | `100` | $C_2$ | 4 | `0.19` |
| $G_3$ | 2 | `0.08` | `150` | $C_3$ | 6 | `0.11` |
| $G_4$ | 3 | `0.07` | `150` | $C_4$ | 8 | `0.09` |
| $G_5$ | 4 | `0.04` | `300` | $C_5$ | 9 | `0.21` |
| $G_6$ | 5 | `0.17` | `350` | $C_6$ | 10 | `0.05` |
| $G_7$ | 7 | `0.17` | `400` | $C_7$ | 11 | `0.04` |
| $G_8$ | 9 | `0.26` | `300` | **Total Load** | — | **`0.79`** |
| $G_9$ | 9 | `0.05` | `200` | | | |

---

## Mathematical Formulation

### Objective Function
Minimize total active power production cost across all 9 generators:
$$\min_{A, R, v, \theta} \sum_{i=1}^{9} h_i A_i$$

### AC Power Flow & Nodal Conservation Constraints
For each transmission edge $(k, l)$ with conductance $g_{kl}$ and susceptance $b_{kl}$, active ($p_{kl}$) and reactive ($q_{kl}$) power flows are governed by voltage magnitudes $v_k, v_l$ and phase angles $\theta_k, \theta_l$:
$$p_{kl} = v_k^2 g_{kl} - v_k v_l g_{kl} \cos(\theta_k - \theta_l) - v_k v_l b_{kl} \sin(\theta_k - \theta_l)$$
$$q_{kl} = -v_k^2 b_{kl} + v_k v_l b_{kl} \cos(\theta_k - \theta_l) - v_k v_l g_{kl} \sin(\theta_k - \theta_l)$$

At every node $k \in \{1, \dots, 11\}$, active and reactive power balance equations enforce Kirchhoff's conservation laws via the nodal admittance matrix $Y = G + jB$:
$$P_k = \sum_{l=1}^{11} v_k v_l \bigl(G_{kl} \cos(\theta_k - \theta_l) + B_{kl} \sin(\theta_k - \theta_l)\bigr) = \sum_{i \in \mathcal{G}_k} A_i - D_k$$
$$Q_k = \sum_{l=1}^{11} v_k v_l \bigl(G_{kl} \sin(\theta_k - \theta_l) - B_{kl} \cos(\theta_k - \theta_l)\bigr) = \sum_{i \in \mathcal{G}_k} R_i$$

### Operational Bounds
- **Active Generation:** $0 \le A_i \le M_i,\quad \forall i \in \{1, \dots, 9\}$
- **Reactive Generation / Absorption:** $-0.03 M_i \le R_i \le 0.03 M_i,\quad \forall i \in \{1, \dots, 9\}$
- **Voltage Magnitude:** $0.98 \le v_k \le 1.02\ \text{pu},\quad \forall k \in \{1, \dots, 11\}$
- **Phase Angle:** $-\pi \le \theta_k \le \pi\ \text{rad},\quad \forall k \in \{1, \dots, 11\}$

---

## Optimization Results & Analysis

Solved with `Ipopt.Optimizer` in **21 iterations**, achieving an optimal total generation cost of **`SEK 183.2443`** (`0.790698 pu` total active generation meeting `0.79 pu` total consumer demand plus `0.000698 pu` transmission losses).

### Generator Dispatch & Production Cost

| Generator | Active Power $A_i$ `[pu]` | Reactive Power $R_i$ `[pu]` | Max Capacity $M_i$ `[pu]` | Cost Rate $h_i$ `[SEK/pu]` | Total Cost `[SEK]` | Utilization |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **G1** | `0.020000` | `-0.000043` | `0.02` | `175.0` | `3.5000` | Full capacity (absorbs $R$) |
| **G2** | `0.150000` | `-0.001960` | `0.15` | `100.0` | `15.0000` | Full capacity (absorbs $R$) |
| **G3** | `0.080000` | `-0.000641` | `0.08` | `150.0` | `12.0000` | Full capacity (absorbs $R$) |
| **G4** | `0.070000` | `+0.001819` | `0.07` | `150.0` | `10.5000` | Full capacity |
| **G5** | `0.040000` | `+0.001147` | `0.04` | `300.0` | `12.0000` | Full capacity |
| **G6** | `0.120698` | `+0.000633` | `0.17` | `350.0` | `42.2443` | Marginal balancing unit (`71.0%`) |
| **G7** | `0.000000` | `+0.000963` | `0.17` | `400.0` | `0.0000` | Offline for active power |
| **G8** | `0.260000` | `+0.001483` | `0.26` | `300.0` | `78.0000` | Full capacity |
| **G9** | `0.050000` | `+0.000057` | `0.05` | `200.0` | `10.0000` | Full capacity |
| **Total** | **`0.790698`** | **`+0.003458`** | **`1.01`** | — | **`183.2443`** | |

### Power Flow Visualization & Voltage Profile

<p align="center">
  <img src="docs/assets/power_flow_visualization.png" width="95%" alt="Active and Reactive Power Flows Across the 11-Node Grid" />
</p>

Across all 11 buses, optimal voltage magnitudes remain close to the upper `1.02 pu` limit (between `1.017161 pu` at Node 8 and `1.020000 pu` at Node 2) to minimize resistive $I^2 R$ transmission losses, while voltage phase angles remain small within `[-0.006207, +0.007550] rad`.

### Convexity & Reactive Flow Observations
- **Non-Convexity & Local Optimality:** Although the cost objective and variable bounds are linear/box-constrained, the nonlinear AC power balance equalities introduce trigonometric couplings $\cos(\theta_k - \theta_l)$ and $\sin(\theta_k - \theta_l)$. Consequently, the feasible set is non-convex, so `Ipopt`'s interior-point solution (`SEK 183.2443`) is guaranteed locally optimal rather than provably global.
- **Bidirectional Reactive Flow on Edge $(2, 11)$:** Under the unconstrained edge formulation, $q_{2,11} = +0.000105\ \text{pu}$ and $q_{11,2} = +0.000265\ \text{pu}$ are both positive (consistent with reactive power absorption at Node 2 and line charging/reactive dynamics). Adding opposite-sign flow constraints on edges eliminates simultaneous bidirectional reactive flow without changing the minimum active power production cost.

---

## Constraint Verification Suite

[`gridOptimization.jl`](gridOptimization.jl) includes `verify_constraints(...)`, which validates post-solve feasibility within `1e-6` tolerance across all constraint classes:
1. Active power generator bounds ($A_i \in [0, M_i]$)
2. Reactive power limits ($R_i \in [-0.03 M_i, +0.03 M_i]$)
3. Bus voltage magnitude bounds ($v_k \in [0.98, 1.02]\ \text{pu}$)
4. Bus voltage phase angle bounds ($\theta_k \in [-\pi, \pi]\ \text{rad}$)
5. Exact active and reactive nodal Kirchhoff balance ($P_k, Q_k$)

---

## Repository Structure

```text
Sweden-electrical-grid-optimization/
├── README.md
├── .gitignore
├── .gitattributes
├── gridOptimization.jl                                          # Julia/JuMP/Ipopt AC-OPF solver & constraint verifier
├── generator_results.csv                                        # Optimal generator active/reactive dispatch & costs
├── node_voltage_results.csv                                     # Optimal bus voltage magnitudes & phase angles
├── power_flow_results.csv                                       # Edge-level active & reactive line flows
├── lagrange_multipliers.csv                                     # Dual multipliers (μ) for active generation limits
└── docs/
    ├── Planning_of_Electricity_Production_and_Transmission.pdf  # Full mathematical formulation & analysis report
    └── assets/
        ├── grid_topology.png                                    # 11-node electrical transmission network graph
        └── power_flow_visualization.png                         # Active & reactive power flows per edge
```

---

## Running the Solver

### Prerequisites
- [Julia](https://julialang.org/downloads/) (1.9+ recommended)
- Required Julia packages: `JuMP`, `Ipopt`, `DataFrames`, `CSV`

### Execution
```bash
git clone https://github.com/MahdiTheGreat/Sweden-electrical-grid-optimization.git
cd Sweden-electrical-grid-optimization

# Install Julia dependencies (first run)
julia -e 'using Pkg; Pkg.add(["JuMP", "Ipopt", "DataFrames", "CSV"])'

# Run the AC-OPF optimization and constraint verification
julia gridOptimization.jl
```

This solves the nonlinear AC-OPF model, exports `generator_results.csv`, `node_voltage_results.csv`, and `power_flow_results.csv`, and prints a full post-optimization constraint verification report.

---

## Authors
**Mahdi Afarideh**, **Noah Márquez Vara**, **Naman Dhaval Desai**
