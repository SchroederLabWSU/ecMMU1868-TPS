"""
Protein-Pool Sensitivity Analysis of Lactate-Coupling Onset under ATPM

The three GECKO protein-pool bounds are scaled together across 43 values from
0.1 to 1000 mg/gDW (0.01x to 100x the baseline bound of 10).
At each bound, maximum community ATPM and the lactate-coupling onset are recomputed.

Input:  models/06_community_TPS/enzyme_constrained_tps/ecMMU1868-TPS.mat
Output: results/08_ANLS_lactate_coupling/03_protein_pool_sweep/atpm_protein_pool_sweep.xlsx
"""

import sys
import time
import numpy as np
import pandas as pd
from pathlib import Path

# Paths
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
RESULTS = REPO_ROOT / "results" / "08_ANLS_lactate_coupling" / "03_protein_pool_sweep"
MAT_MODEL = REPO_ROOT / "models" / "06_community_TPS" / "enzyme_constrained_tps" / "ecMMU1868-TPS.mat"
OUTPUT_XLSX = RESULTS / "atpm_protein_pool_sweep.xlsx"

# Load MATLAB v7.3 community model
sys.path.insert(0, str(SCRIPT_DIR.parent))
from mat73_to_cobra import load_mat73_cobra

BIOMASS = ["AST_BIOMASS_reaction", "PRE_BIOMASS_reaction", "POST_BIOMASS_reaction"]
ATPM = ["AST_ATPM", "PRE_ATPM", "POST_ATPM"]
LACTATE = "EX_lac__L[u]"
POOLS = [
    "AST_prot_pool_exchange",
    "PRE_prot_pool_exchange",
    "POST_prot_pool_exchange"
]

# Protein-pool sweep: the biomass grid, extended to 1000 because ATPM needs far more protein than growth before the pool stops binding.
BASELINE_POOL = 10.0
UNLIMITED_POOL = 1000.0
GRID = [
    0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 9, 10, 12, 14, 15,
    16, 16.5, 17, 18, 19, 20, 21, 22, 25, 30, 40, 50, 75, 100,
    125, 150, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000
]

# Solver and coupling settings
SOLVER_TOLERANCE = 1e-7
REL_TOL = 0.01                # min lactate counts as obligate above 1% of max
BISECT_STEPS = 9
TOP_BACKOFF = [1.0, 0.999, 0.998, 0.995, 0.99]
CEILING_TOL = 1e-4
MONO_RTOL = 1e-6              # Small slack so ceiling points are not falsely flagged
PIN_FREE = 1e4                # leaves summed ATPM unconstrained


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


def smallest_pool(m, t):
    # Minimize the common pool bound t (NaN if not optimal).
    m.objective = m.problem.Objective(t, direction="min")
    solution = m.optimize(objective_sense=None)

    return float(t.primal) if solution.status == "optimal" else float("nan")


# Load the enzyme-constrained tripartite synapse model.
t0 = time.time()
print(f"Loading {MAT_MODEL} ...", flush=True)

model = load_mat73_cobra(str(MAT_MODEL), var="modelCom")

try:
    model.solver = "gurobi"
except Exception:
    pass

model.tolerance = SOLVER_TOLERANCE

# Confirm that all three cell-specific protein pools are present.
missing = [p for p in POOLS if p not in {r.id for r in model.reactions}]
assert not missing, f"pool reactions absent from the model: {missing}"

print(f"  {len(model.reactions)} rxns, "
      f"solver={model.solver.interface.__name__}", flush=True)

# Block biomass so that summed ATPM is the only objective.
for rxn_id in BIOMASS:
    model.reactions.get_by_id(rxn_id).bounds = (0.0, 0.0)

atpm_total = sum(model.reactions.get_by_id(r).flux_expression for r in ATPM)
lactate = model.reactions.get_by_id(LACTATE).flux_expression

pin = model.problem.Constraint(atpm_total, lb=0.0, ub=PIN_FREE, name="atpm_pin")
model.add_cons_vars([pin])


# ATPM ceiling when protein no longer limits.
with model as m:
    for rxn_id in POOLS:
        m.reactions.get_by_id(rxn_id).bounds = (-UNLIMITED_POOL, 0.0)

    ATPM_CEILING = solve(m, atpm_total, "max")

print(f"  ATPM ceiling at pool {UNLIMITED_POOL:g}: {ATPM_CEILING:.6f}", flush=True)


# Sweep all three protein-pool bounds together.
rows = []

for bound in GRID:
    t_point = time.time()

    # Each bound starts from the same unmodified model.
    with model as m:
        for rxn_id in POOLS:
            m.reactions.get_by_id(rxn_id).bounds = (-float(bound), 0.0)

        free_atpm()
        max_atpm = solve(m, atpm_total, "max")
        at_ceiling = abs(max_atpm - ATPM_CEILING) < CEILING_TOL * ATPM_CEILING

        if np.isnan(max_atpm):
            onset, note = float("nan"), "ATPM infeasible at this pool bound"
        else:
            onset, note = coupling_onset(m, max_atpm)

        free_atpm()

    rows.append({
        "Protein pool bound": float(bound),
        "Pool relative to baseline": float(bound) / BASELINE_POOL,
        "Max community ATPM": max_atpm,
        "Enzyme constraint binding": not at_ceiling,
        "Lactate coupling onset fraction": onset,
        "Obligate lactate coupling": bool(not np.isnan(onset)),
        "ATPM at onset": onset * max_atpm if not np.isnan(onset) else float("nan"),
    })

    shown = "none" if np.isnan(onset) else f"{onset:.4f}"

    print(f"  bound={bound:>5g}  max ATPM={max_atpm:.6f}"
          f"{'  [ATPM ceiling]' if at_ceiling else ''}"
          f"  onset={shown}  [{note}]  {time.time() - t_point:.1f}s",
          flush=True)


sweep = (
    pd.DataFrame(rows)
    .sort_values("Protein pool bound")
    .reset_index(drop=True)
)


# Use "NA" to distinguish absence of coupling in the exported table.
export = sweep.copy()

for column in ("Lactate coupling onset fraction", "ATPM at onset"):
    export[column] = export[column].astype(object).where(export[column].notna(), "NA")


# Save before the checks below, so a long run is not lost.
RESULTS.mkdir(parents=True, exist_ok=True)
export.to_excel(OUTPUT_XLSX, sheet_name="01_sweep", index=False)

print(f"total runtime {time.time() - t0:.0f}s", flush=True)
print(f"\nSaved: {OUTPUT_XLSX}\n")
print(export.to_string(index=False))


# Maximum ATPM should not decrease as the protein budget increases.
tail_min = sweep["Max community ATPM"][::-1].cummin()[::-1].shift(-1)
bad = (sweep["Max community ATPM"] > tail_min * (1.0 + MONO_RTOL)).fillna(False)

assert not bad.any(), (
    "ATPM monotonicity check failed; the LP did not converge at "
    + ", ".join(f"{v:g}" for v in sweep.loc[bad, "Protein pool bound"])
)

print("\nall bounds pass the ATPM monotonicity check", flush=True)


# Exact bounds at which maximum ATPM stops being protein-limited and at which
# lactate coupling is lost.
with model as m:
    for rxn_id in POOLS:
        m.reactions.get_by_id(rxn_id).bounds = (-UNLIMITED_POOL, 0.0)

    pin_atpm(ATPM_CEILING)
    max_lactate = solve(m, lactate, "max")

    # Common bound t on the protein drawn by each cell (use = -flux <= t).
    t = m.problem.Variable("pool_bound", lb=0.0, ub=UNLIMITED_POOL)
    caps = [
        m.problem.Constraint(m.reactions.get_by_id(r).flux_expression + t,
                             lb=0.0, name=f"cap_{r}")
        for r in POOLS
    ]
    m.add_cons_vars([t] + caps)

    ceiling_bound = smallest_pool(m, t)

    m.reactions.get_by_id(LACTATE).upper_bound = REL_TOL * max_lactate
    lost_bound = smallest_pool(m, t)

free_atpm()

transitions = pd.DataFrame([
    {"Event": "Maximum ATPM no longer protein-limited",
     "Lactate export": "unrestricted",
     "Smallest protein pool bound": ceiling_bound,
     "Maximum ATPM": ATPM_CEILING},
    {"Event": "Lactate coupling lost",
     "Lactate export": f"<= {REL_TOL:.0%} of maximum",
     "Smallest protein pool bound": lost_bound,
     "Maximum ATPM": ATPM_CEILING},
])

with pd.ExcelWriter(OUTPUT_XLSX) as writer:
    export.to_excel(writer, sheet_name="01_sweep", index=False)
    transitions.to_excel(writer, sheet_name="02_transition_bounds", index=False)

print(f"\nSaved: {OUTPUT_XLSX} (sheet 02_transition_bounds)\n")
print(transitions.to_string(index=False))

# Every sampled bound must fall on the side of each transition bound that its flags say.
assert ceiling_bound <= lost_bound, "transition bounds out of order"
assert (sweep["Enzyme constraint binding"]
        == (sweep["Protein pool bound"] < ceiling_bound)).all(), \
    "binding flags disagree with the exact transition bound"
assert (sweep["Obligate lactate coupling"]
        == (sweep["Protein pool bound"] < lost_bound)).all(), \
    "coupling flags disagree with the exact transition bound"
