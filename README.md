# Multi-Agent Optimal Control via Hamilton-Jacobi Methods

**Honors Thesis — Adan Baca**
[Read the full thesis (PDF)](AdanBacaHonorsThesis.pdf)

This repository implements numerical solvers for three families of multi-agent optimal control and differential-game problems. All solvers share a common computational core: a **Primal-Dual Hybrid Gradient (PDHG)** algorithm applied directly to the optimality conditions of the relevant Hamilton-Jacobi (HJ) equation, avoiding the exponential state-space cost of grid-based HJ solvers.

---

## Background

### Vehicle Dynamics

Two agent models appear throughout the code.

**Isotropic agent** — an omnidirectional point moving at unit speed:

$$\dot{x} = u, \quad \|u\| \leq 1, \quad x \in \mathbb{R}^2$$

**Dubins / Reeds-Shepp car** — a nonholonomic vehicle:

$$\dot{x} = \cos\theta,\quad \dot{y} = \sin\theta,\quad \dot{\theta} = \omega, \quad |\omega| \leq W$$

The car's heading $\theta$ is part of the state, and the control $\omega$ is the angular velocity (turning rate).

---

### Hamilton-Jacobi-Bellman (HJB) Equation

For a single agent minimising a running cost $L$ subject to dynamics $\dot{x} = f(x,u)$, the value function $V(x,t)$ satisfies

$$-\partial_t V + H(x, \nabla_x V) = 0$$

where $H(x, p) = \min_u \{ p^\top f(x,u) + L(x,u) \}$ is the Hamiltonian.
For a Dubins car with $L^1$ control cost this evaluates to

$$H_{\text{car}}(x,p) = |g^\top p_{xy}| + W|p_\theta|, \qquad g = (\cos\theta,\,\sin\theta)^\top$$

For a multi-agent system the HJB is solved jointly over all agents' states, with additional penalty terms enforcing **collision avoidance** and **obstacle repulsion** via smooth $\tanh$-based approximations.

---

### PDHG Optimisation

Rather than discretising the PDE on a grid (which is exponential in dimension), all solvers reformulate the HJB/HJI optimality conditions as a **saddle-point problem** and solve it iteratively via PDHG (Chambolle-Pock):

$$\min_x \max_p \; \mathcal{L}(x, p)$$

Each iteration alternates between a **dual step** (closed-form proximal update on $p$, often a soft-thresholding) and a **primal step** (gradient descent on $x$), with an extrapolation step to accelerate convergence. The algorithm scales polynomially in the number of agents and time steps.

---

## Repository Structure

```
Honors/
├── AdanBacaHonorsThesis.pdf
│
├── LBAP/                           # Multi-agent path planning + task assignment
│   ├── HJBSolveCollabPlanning.m    # HJB-PDHG trajectory optimiser
│   ├── threshold_algorithm.m       # LBAP solver
│   ├── max_matching.m              # Bipartite matching (DFS)
│   ├── feasibility_check.m         # Matching feasibility check
│   ├── find_matching.m             # Perfect matching extractor
│   ├── rank_mat.m                  # Cost matrix → rank matrix
│   ├── generateDisjointCircles.m   # Random obstacle generator
│   ├── drawCar.m / car.mat         # Visualisation utility
│   ├── exampleA.m                  # 8-car crossing, fixed positions (no LBAP)
│   ├── exampleB.m                  # 3 cars, random positions, with LBAP
│   ├── LBAPDriver1.m               # 3 cars, fixed near-triangle positions
│   ├── LBAPDriver2.m               # 8 cars, random start/end, no obstacles
│   ├── LBAPDriver3.m               # 8 cars with random obstacles in the middle
│   ├── ObsDetection.m              # Online obstacle detection + replanning (random)
│   ├── ObsDiscDriver.m             # Online obstacle detection + replanning (fixed)
│   └── thresholdDriver.m / thresholdDriver2.m  # Threshold algorithm in isolation
│
└── Formation/                      # Multi-agent formation control
    ├── Triangle/                   # Equilateral triangle formation (isotropic agents)
    ├── Triangle2/                  # Square formation (mixed: isotropic + Dubins cars)
    └── FollowTheLeader/            # Line formation (isotropic agents)
```

---

## Module 1 — Multi-Agent Path Planning with Task Assignment

**Directory:** `LBAP/`

### Problem

Given $N$ Dubins cars and $N$ goal positions, find:
1. The optimal **assignment** of cars to goals (minimising the bottleneck travel distance), and
2. A set of **collision-free trajectories** that bring each car to its assigned goal.

### Step 1 — Linear Bottleneck Assignment Problem (LBAP)

The assignment step minimises the *maximum* pairwise distance rather than the sum:

$$\min_{\sigma \in S_N} \max_i \; \|x_i^{\text{start}} - x_{\sigma(i)}^{\text{goal}}\|$$

This is solved in `threshold_algorithm.m` via a binary-search over candidate thresholds combined with bipartite maximum matching (`max_matching.m`). Working with the rank matrix (`rank_mat.m`) instead of raw distances removes the dependence on scale.

| File | Role |
|---|---|
| `threshold_algorithm.m` | LBAP solver (binary search + matching) |
| `feasibility_check.m` | Checks if a perfect matching exists at threshold $c$ |
| `find_matching.m` | Extracts a perfect matching from the bipartite graph $G[c]$ |
| `max_matching.m` | DFS-based maximum bipartite matching |
| `rank_mat.m` | Converts cost matrix to ordinal rank matrix |

### Step 2 — HJB-PDHG Trajectory Optimisation

With the assignment fixed, `HJBSolveCollabPlanning.m` computes optimal joint trajectories. The objective is

$$\min_{x(\cdot),\, u(\cdot)} \int_0^T \Bigl[\chi_\text{collision}(x) \cdot \sum_i O_i(x_i) \cdot H_i(p_i) - 1\Bigr] dt$$

where:
- $\chi_\text{collision}$ is a smooth multi-agent collision-avoidance penalty
- $O_i$ is a smooth obstacle-avoidance indicator for vehicle $i$
- $H_i$ is the Dubins-car Hamiltonian

**With online obstacle discovery** (`ObsDetection.m`, `ObsDiscDriver.m`): obstacles are initially unknown. Each car detects an obstacle when it comes within `obs_tol` of its boundary; the fleet then **replans** from the current position with the newly discovered obstacle added to the known map.

### Running

```matlab
exampleA           % 8-car crossing (4 bottom -> top, 4 top -> bottom), no LBAP
exampleB           % 8 cars on unit circle crossing to opposite side, random obstacles

LBAPDriver1        % 3 cars, fixed near-triangle positions, with LBAP
LBAPDriver2        % 8 cars, random start/end, no obstacles, with LBAP
LBAPDriver3        % 8 cars, random obstacles in the middle, with LBAP

ObsDetection       % Online obstacle discovery + replanning (random start/goal)
ObsDiscDriver      % Online obstacle discovery + replanning (fixed start/goal)

thresholdDriver    % 3 cars with LBAP assignment + path planning
thresholdDriver2   % Same with different fixed start/goal geometry
```

**Key parameters** (set in driver scripts):

| Parameter | Meaning |
|---|---|
| `cars` | Number of vehicles |
| `d` | Collision-avoidance radius |
| `W` | Max angular speed per car |
| `T`, `dt` | Time horizon and step size |
| `sigma`, `tau`, `kappa` | PDHG step sizes and extrapolation |
| `max_iter`, `tol` | Convergence criteria |

---

## Module 2 — Formation Control

**Directory:** `Formation/`

### Problem

A team of agents must navigate to individual goal positions while maintaining a prescribed geometric formation (triangle, square, or line). The cost balances **travel time** (weight `W1`) against **formation error** (weight `W2`).

### Formations

**Equilateral triangle** (`Triangle/`):
Three isotropic agents maintain equal pairwise distances. `SolveHJB.m` encodes the penalty as

$$P = \sum_{i < j} \Bigl(\|x_i - x_j\|^2 - d^2\Bigr)^2$$

**Square with mixed dynamics** (`Triangle2/`):
Two isotropic agents (1–2) and two Dubins cars (3–4) maintain a square of side $d$. The formation constraint uses diagonal-equality, midpoint-coincidence, and perpendicularity terms:

$$P = \bigl(\|a\|^2 - \|b\|^2\bigr)^2 + \|m\|^2 + (a^\top b)^2$$

where $a = x_1 - x_3$, $b = x_2 - x_4$, and $m = (x_1+x_3) - (x_2+x_4)$ are the diagonals and their midpoint difference. `SolveHJB.m` handles the mixed Hamiltonians: isotropic soft-thresholding for agents 1–2 and the Dubins-car $L^1$ Hamiltonian for agents 3–4.

**Follow-the-leader line** (`FollowTheLeader/`):
Three isotropic agents maintain fixed spacings along a line. `SolveHJBFollow.m` enforces colinearity and spacing via

$$P = \bigl(\|x_1-x_2\| - d\bigr)^2 + \bigl(\|x_2-x_3\| - d\bigr)^2 + \bigl(\hat{u}_{12}^\top \hat{u}_{23} - 1\bigr)^2$$

### Running

```matlab
% Equilateral triangle formation (3 isotropic agents):
cd Formation/Triangle
driver

% Square formation with mixed dynamics (isotropic + Dubins cars):
cd Formation/Triangle2
driver

% Follow-the-leader line (3 isotropic agents):
cd Formation/FollowTheLeader
driver
```

---

## Dependencies

- **MATLAB** (R2020b or later recommended)
- No additional toolboxes required

`car.mat` — precomputed car outline polygon used by `drawCar.m` for visualisation; must remain in the same directory as `drawCar.m`.

---

## Citation

If you use this code, please cite the accompanying thesis:

> Adan Baca, *Interpretable and Efficient Path Planning Problems in the Hamilton-Jacobi Formulation*, Honors Thesis, University of Arizona, 2025.

A copy of the thesis is included in this repository ([PDF](AdanBacaHonorsThesis.pdf)) and is also available through the [University of Arizona Campus Repository](https://repository.arizona.edu/handle/10150/677772).

The PDHG framework follows Chambolle & Pock (2011): *A First-Order Primal-Dual Algorithm for Convex Problems with Applications to Imaging*, Journal of Mathematical Imaging and Vision.
