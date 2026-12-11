"""
Cell-Abundance Sensitivity Analysis of Lactate-Coupling Onset under ATPM

The community gives the astrocyte, presynaptic neuron and postsynaptic neuron
equal weight (1/3 each). Here the astrocyte fraction x of community dry mass
is swept from 0.1 to 0.9, with the rest split equally between the neurons:

    X_AST = x        X_PRE = X_POST = (1 - x) / 2

x = 1/3 is the baseline composition.

Biomass is blocked in all three cells and summed ATPM (AST + PRE + POST) is
the objective. At each composition, maximum community ATPM and the
lactate-coupling onset are recomputed.

Input:  models/06_community_TPS/enzyme_constrained_tps/ecMMU1868-TPS.mat
Output: results/08_ANLS_lactate_coupling/04_cell_abundance_sweep/cell_abundance_sweep.xlsx
"""

import sys
import time
import numpy as np
import pandas as pd
from pathlib import Path

# Paths
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
RESULTS = REPO_ROOT / "results" / "08_ANLS_lactate_coupling" / "04_cell_abundance_sweep"
MAT_MODEL = REPO_ROOT / "models" / "06_community_TPS" / "enzyme_constrained_tps" / "ecMMU1868-TPS.mat"
OUTPUT_XLSX = RESULTS / "cell_abundance_sweep.xlsx"

# Load MATLAB v7.3 community model
sys.path.insert(0, str(SCRIPT_DIR.parent))
from mat73_to_cobra import load_mat73_cobra

CELLS = ["AST", "PRE", "POST"]
BIOMASS = [f"{cell}_BIOMASS_reaction" for cell in CELLS]
ATPM = [f"{cell}_ATPM" for cell in CELLS]
LACTATE = "EX_lac__L[u]"
POOLS = [f"{cell}_prot_pool_exchange" for cell in CELLS]

# Astrocyte fraction of community dry mass
ASTRO_FRACTIONS = [0.1, 0.2, 0.3, 1 / 3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]

# Bound values that do not scale with cell mass: closed, open and blocked.
UNSCALED = {0.0, 1000.0, -1000.0, 1e-6, -1e-6}

# Baseline composition at the protein-pool bound of 10
REFERENCE_MAX_ATPM = 20.233466
REFERENCE_RTOL = 1e-5

# Solver and coupling settings
SOLVER_TOLERANCE = 1e-7
REL_TOL = 0.01                # min lactate counts as obligate above 1% of max
BISECT_STEPS = 9
TOP_BACKOFF = [1.0, 0.999, 0.998, 0.995, 0.99]
PIN_FREE = 1e4                # leaves summed ATPM unconstrained


def cell_weights(x):
    # Units of cell mass per cell (3 * X_k), rounded so x = 1/3 gives exactly 1.
    return {
        "AST": round(3.0 * x, 12),
        "PRE": round(1.5 * (1.0 - x), 12),
        "POST": round(1.5 * (1.0 - x), 12),
    }


def apply_composition(m, weights):
    # Multiply every finite per-cell bound by that cell's mass units.
    for rxn_id, cell, lb, ub in scaled_bounds:
        w = weights[cell]
        m.reactions.get_by_id(rxn_id).bounds = (
            lb if lb in UNSCALED else lb * w,
            ub if ub in UNSCALED else ub * w,
        )


def solve(m, objective, direction):
    # Optimize one objective and return NaN if the solve is not optimal.
    m.objective = objective
    m.objective_direction = direction
    solution = m.optimize()

    return (float(solution.objective_value)
            if solution.status == "optimal" else float("nan"))


def pin_atpm(level):
    # Fix summed ATPM at one level.
    pin.ub = PIN_FREE
    pin.lb = level - 1e-9
    pin.ub = level + 1e-9


def free_atpm():
    pin.ub = PIN_FREE
    pin.lb = 0.0


def coupling_onset(m, max_atpm):
    # Find the lowest ATPM fraction where lactate becomes obligatory.

    def probe(frac):
        # Test whether minimum lactate exceeds 1% of the feasible maximum.
        pin_atpm(frac * max_atpm)

        high = solve(m, lactate, "max")
        low = solve(m, lactate, "min")

        if np.isnan(high) or np.isnan(low):
            return None
        if high <= 1e-9:
            return False

        return low > REL_TOL * high

    # Exact maximum ATPM can be numerically fragile, so back off if needed.
    top_frac, top_ok = None, False

    for frac in TOP_BACKOFF:
        ok = probe(frac)

        if ok is None:
            continue

        top_frac, top_ok = frac, ok
        break

    if top_frac is None:
        return float("nan"), "no probe near the top would solve"

    if not top_ok:
        return float("nan"), "no coupling: minimum lactate stays near zero"

    # Locate the coupling onset by bisection.
    low_frac, high_frac = 0.0, top_frac

    for _ in range(BISECT_STEPS):
        mid = 0.5 * (low_frac + high_frac)
        ok = probe(mid)

        if ok:
            high_frac = mid
        else:
            low_frac = mid

    return high_frac, "ok"


# Load the enzyme-constrained tripartite synapse model.
t0 = time.time()
print(f"Loading {MAT_MODEL} ...", flush=True)

model = load_mat73_cobra(str(MAT_MODEL), var="modelCom")

try:
    model.solver = "gurobi"
except Exception:
    pass

model.tolerance = SOLVER_TOLERANCE

# Confirm that every reaction used below is present.
rxn_ids = {r.id for r in model.reactions}
missing = [r for r in POOLS + BIOMASS + ATPM + [LACTATE] if r not in rxn_ids]
assert not missing, f"reactions absent from the model: {missing}"

print(f"  {len(model.reactions)} rxns, "
      f"solver={model.solver.interface.__name__}", flush=True)


# Per-cell reactions with a finite bound, stored at their baseline values.
scaled_bounds = []

for rxn in model.reactions:
    cell = rxn.id.split("_")[0]

    if cell in CELLS and (rxn.lower_bound not in UNSCALED
                          or rxn.upper_bound not in UNSCALED):
        scaled_bounds.append((rxn.id, cell, rxn.lower_bound, rxn.upper_bound))

assert set(POOLS) <= {b[0] for b in scaled_bounds}, "a protein pool has no finite bound"

print(f"  {len(scaled_bounds)} per-cell bounds scale with abundance", flush=True)

# Block biomass so that summed ATPM is the only objective.
for rxn_id in BIOMASS:
    model.reactions.get_by_id(rxn_id).bounds = (0.0, 0.0)

atpm_total = sum(model.reactions.get_by_id(r).flux_expression for r in ATPM)
lactate = model.reactions.get_by_id(LACTATE).flux_expression

pin = model.problem.Constraint(atpm_total, lb=0.0, ub=PIN_FREE, name="atpm_pin")
model.add_cons_vars([pin])


# Sweep the astrocyte fraction.
rows = []

for x in ASTRO_FRACTIONS:
    t_point = time.time()
    weights = cell_weights(x)

    # Each composition starts from the same unmodified model.
    with model as m:
        apply_composition(m, weights)

        free_atpm()
        max_atpm = solve(m, atpm_total, "max")

        if np.isnan(max_atpm):
            onset, note = float("nan"), "ATPM infeasible at this composition"
        else:
            onset, note = coupling_onset(m, max_atpm)

        free_atpm()

    rows.append({
        "Astrocyte fraction": x,
        "Presynaptic fraction": (1.0 - x) / 2.0,
        "Postsynaptic fraction": (1.0 - x) / 2.0,
        "AST protein pool": 10.0 * weights["AST"],
        "PRE protein pool": 10.0 * weights["PRE"],
        "POST protein pool": 10.0 * weights["POST"],
        "Max community ATPM": max_atpm,
        "Lactate coupling onset fraction": onset,
        "Obligate lactate coupling": bool(not np.isnan(onset)),
        "ATPM at onset": onset * max_atpm if not np.isnan(onset) else float("nan"),
    })

    shown = "none" if np.isnan(onset) else f"{onset:.4f}"

    print(f"  x_AST={x:.4f}  max ATPM={max_atpm:.6f}  onset={shown}"
          f"  [{note}]  {time.time() - t_point:.1f}s", flush=True)


sweep = pd.DataFrame(rows)


# Use "NA" to distinguish absence of coupling in the exported table.
export = sweep.copy()

for column in ("Lactate coupling onset fraction", "ATPM at onset"):
    export[column] = export[column].astype(object).where(export[column].notna(), "NA")


# Save before the check below, so a long run is not lost.
RESULTS.mkdir(parents=True, exist_ok=True)
export.to_excel(OUTPUT_XLSX, sheet_name="01_sweep", index=False)

print(f"total runtime {time.time() - t0:.0f}s", flush=True)
print(f"\nSaved: {OUTPUT_XLSX}\n")
print(export.to_string(index=False))


# The baseline composition must reproduce the baseline maximum ATPM.
reference = sweep.loc[sweep["Astrocyte fraction"].round(6) == round(1 / 3, 6),
                      "Max community ATPM"].iloc[0]

assert abs(reference - REFERENCE_MAX_ATPM) <= REFERENCE_RTOL * REFERENCE_MAX_ATPM, (
    f"x = 1/3 gives max ATPM {reference:.6f}, not the baseline {REFERENCE_MAX_ATPM:.6f}"
)

print("\nthe baseline composition reproduces the baseline maximum ATPM", flush=True)
