"""
Uniform kcat Scaling of Lactate-Coupling Onset in ecMMU1868-TPS

Every assigned turnover number is multiplied by the same factor, from 0.1x to
10x, with the three protein-pool bounds held at the baseline of 10 mg/gDW.
Biomass is blocked in all three cells and summed ATPM (AST + PRE + POST) is
the objective. At each scale, maximum community ATPM and the lactate-coupling
onset are recomputed.

In GECKO each enzyme-catalysed reaction draws its enzyme with the coefficient
MW/kcat, so scaling kcat by a factor, s divides every enzyme coefficient by s. The
protein-pool and enzyme-usage reactions are left unchanged.

Input:  models/06_community_TPS/enzyme_constrained_tps/ecMMU1868-TPS.mat
Output: results/08_ANLS_lactate_coupling/02_kcat_bootstrap/kcat_uniform_scaling.xlsx
"""

import re
import sys
import time
import numpy as np
import pandas as pd
from pathlib import Path

# Paths
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
RESULTS = REPO_ROOT / "results" / "08_ANLS_lactate_coupling" / "02_kcat_bootstrap"
MAT_MODEL = REPO_ROOT / "models" / "06_community_TPS" / "enzyme_constrained_tps" / "ecMMU1868-TPS.mat"
OUTPUT_XLSX = RESULTS / "kcat_uniform_scaling.xlsx"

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

# Enzyme metabolites such as AST_prot_P12345 or AST_prot_standard, but not the pool.
# Real metabolites such as AST_gpi_prot_hs[r] also contain "_prot_", hence the strict pattern.
ENZYME_MET = re.compile(r"^(AST|PRE|POST)_prot_(?!pool$)[A-Za-z0-9]+$")

# kcat scales
BASELINE_POOL = 10.0
SCALES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]

# Solver and coupling settings
SOLVER_TOLERANCE = 1e-7
REL_TOL = 0.01                # min lactate counts as obligate above 1% of max
BISECT_STEPS = 9
TOP_BACKOFF = [1.0, 0.999, 0.998, 0.995, 0.99]
MONO_RTOL = 1e-6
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


def set_kcat_scale(scale):
    # Set every enzyme coefficient to original / scale (kcat x scale).
    for rxn, original in ENZYME_COEF.items():
        rxn.add_metabolites(
            {met: coef / scale - rxn.metabolites[met] for met, coef in original.items()},
            combine=True
        )


# Load the enzyme-constrained tripartite synapse model.
t0 = time.time()
print(f"Loading {MAT_MODEL} ...", flush=True)

model = load_mat73_cobra(str(MAT_MODEL), var="modelCom")

try:
    model.solver = "gurobi"
except Exception:
    pass

model.tolerance = SOLVER_TOLERANCE

print(f"  {len(model.reactions)} rxns, "
      f"solver={model.solver.interface.__name__}", flush=True)

# Hold the three protein pools at the baseline bound.
for rxn_id in POOLS:
    model.reactions.get_by_id(rxn_id).bounds = (-BASELINE_POOL, 0.0)

# Block biomass so that summed ATPM is the only objective.
for rxn_id in BIOMASS:
    model.reactions.get_by_id(rxn_id).bounds = (0.0, 0.0)

atpm_total = sum(model.reactions.get_by_id(r).flux_expression for r in ATPM)
lactate = model.reactions.get_by_id(LACTATE).flux_expression

pin = model.problem.Constraint(atpm_total, lb=0.0, ub=PIN_FREE, name="atpm_pin")
model.add_cons_vars([pin])


# Store the original enzyme coefficients of every enzyme-catalysed reaction.
ENZYME_COEF = {}

for rxn in model.reactions:
    if "_usage_prot_" in rxn.id or rxn.id in POOLS:
        continue

    enzymes = {met: coef for met, coef in rxn.metabolites.items()
               if ENZYME_MET.match(met.id)}

    if enzymes:
        ENZYME_COEF[rxn] = enzymes

print(f"  {len(ENZYME_COEF)} enzyme-catalysed reactions, "
      f"{sum(len(e) for e in ENZYME_COEF.values())} enzyme coefficients", flush=True)


# Sweep the kcat scale.
rows = []

for scale in SCALES:
    t_point = time.time()
    set_kcat_scale(scale)

    free_atpm()
    max_atpm = solve(model, atpm_total, "max")

    if np.isnan(max_atpm):
        onset, note = float("nan"), "ATPM infeasible at this kcat scale"
    else:
        onset, note = coupling_onset(model, max_atpm)

    free_atpm()

    rows.append({
        "kcat scale": float(scale),
        "Equivalent protein pool bound": BASELINE_POOL * scale,
        "Max community ATPM": max_atpm,
        "Lactate coupling onset fraction": onset,
        "Obligate lactate coupling": bool(not np.isnan(onset)),
        "ATPM at onset": onset * max_atpm if not np.isnan(onset) else float("nan"),
    })

    shown = "none" if np.isnan(onset) else f"{onset:.4f}"

    print(f"  kcat x{scale:<5g} max ATPM={max_atpm:.6f}"
          f"  onset={shown}  [{note}]  {time.time() - t_point:.1f}s",
          flush=True)


sweep = pd.DataFrame(rows)


# Use "NA" to distinguish absence of coupling in the exported table.
export = sweep.copy()

for column in ("Lactate coupling onset fraction", "ATPM at onset"):
    export[column] = export[column].astype(object).where(export[column].notna(), "NA")


# Save before the check below, so a long run is not lost.
RESULTS.mkdir(parents=True, exist_ok=True)
export.to_excel(OUTPUT_XLSX, sheet_name="01_kcat_scaling", index=False)

print(f"total runtime {time.time() - t0:.0f}s", flush=True)
print(f"\nSaved: {OUTPUT_XLSX}\n")
print(export.to_string(index=False))


# Maximum ATPM should not decrease as kcats increase.
tail_min = sweep["Max community ATPM"][::-1].cummin()[::-1].shift(-1)
bad = (sweep["Max community ATPM"] > tail_min * (1.0 + MONO_RTOL)).fillna(False)

assert not bad.any(), (
    "ATPM monotonicity check failed; the LP did not converge at kcat scale "
    + ", ".join(f"{v:g}" for v in sweep.loc[bad, "kcat scale"])
)

print("\nall kcat scales pass the ATPM monotonicity check", flush=True)
