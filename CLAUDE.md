# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

BME 260L PBL2 group project (Jake, Alisha, Camryn, Chukwudumaga): an ODE model of *V. cholerae* infection and its treatment. The core states are bacterial load in the small-intestine lumen `N_SI`, activated epithelial fraction `E`, whole-body fluid `V`, and whole-body potassium `K`. The model compares three scenarios: no treatment, ORS alone, and ORS + ciprofloxacin.

**All active work is in one notebook, `Notebook Working Plots.ipynb`.** Everything in `legacy/` is superseded, including `jakes_cholera_model.ipynb`, which the current notebook's model and solver grew out of. There is no package, test suite, or script yet. `SPEC.md` describes a planned `src/cholera/` package. Its core equations (1)–(7) still match the notebook, but it predates the antibiotic model, the Monte Carlo, and the change to η ∈ [0, 1.5]. Treat the notebook as authoritative where they differ.

## Running

Use the project venv (Python 3.14, with numpy, scipy, matplotlib, and ipykernel). In VS Code, pick the `.venv` kernel for the notebook. Install dependencies with:

```bash
.venv/bin/python -m pip install numpy scipy matplotlib ipykernel
```

Jupyter/nbconvert aren't installed. To run the notebook headless (e.g. to verify an edit), concatenate its code cells and run them with a non-interactive backend:

```bash
.venv/bin/python -c "import json; nb=json.load(open('Notebook Working Plots.ipynb')); exec('\n\n'.join(''.join(c['source']) for c in nb['cells'] if c['cell_type']=='code'))"
```

Set `MPLBACKEND=Agg` first so `plt.show()` doesn't block. The section 9 Monte Carlo (`n_runs = 1000`, two solves per run) dominates the runtime; lower `n_runs` temporarily when you only need to check other sections. The "checks" are plain `assert`s in section 10. A failing one raises, and a passing one prints `passed`.

## Notebook architecture

Sections are numbered in the first markdown cell. The parts that take reading several cells to understand:

- **`Params`** (section 2) is one frozen dataclass holding model, ORS, and drug parameters. It's validated in `__post_init__`; copy it with `p.with_(...)`. `p` is the default (η = 0, no ORS) and `p_ors = p.with_(eta=1.0)`. It must stay hashable, because `cipro_rates` is `lru_cache`d on it. So `missed` must be a tuple, not a list.
- **`rhs(t, y, p)`** (section 3) is the 4-state model from SPEC.md. The antibiotic variants wrap it and only modify `dN`:
  - `rhs_with_antibiotic` adds a constant-rate kill, `−k_ab·N`;
  - `rhs_bacteriostatic` scales down growth by α (old form, used only in section 8);
  - `rhs_cipro` adds 2 drug states, `S` (gut, mg) and `M` (SI lumen, mg). Its kill rate `k_ab_of_a(a)` depends on lumen concentration `a = M/V_lumen` in mg/L, relative to the MIC. **State 2 uses this cipro model** (`cipro=True`), not a fixed `k_ab`, despite some stale markdown that says otherwise.
- **`simulate_treatment(p, k_ab, t_A, t_end, ab_rhs, cipro)`** (section 5) is the single solver every scenario goes through.
  - It integrates piecewise with LSODA. It restarts at `t_R`, at `t_A`, and (with cipro) at every dose boundary `t_A + k·tau_dose`, plus at each terminal event where `Q_SI` crosses `A_max`. After a crossing, the event direction is flipped so it can't re-fire immediately.
  - It holds treatments constant within a segment by rewriting `t_R` in a per-segment copy (`t_R=0` when ORS is on, `t_end+1` when off). `Result.ORS` is then recomputed with the original `p`.
  - Dose release is constant within an interval and evaluated at the segment midpoint. Missed doses (`missed`, numbered from 1) release nothing.
  - `atol` is per state: N, E, V, K, then `(1e-10, 1e-10)` for S, M.
- **`outcomes(r, p)`** (section 6) reports the metrics: stool volume after ORS start, total stool, ORS needed, when diarrhea ends, minimum V, and final K.

## Conventions and gotchas

- Units: time h, `N` cells, volume mL, flow mL/h, potassium mmol, K⁺ concentrations mmol/**mL**, drug mg, drug concentration mg/L. When adding a sourced value, convert it into these units. A per-litre value entered as per-mL is off by 1000×.
- Open items are marked `NEED TO COME BACK` (group convention) or `TODO placeholder` (unsourced value). Don't remove a marker without resolving the item it flags.
- Discontinuities are handled by segment splits and events, not `max_step`. A new time-switched term needs its switch time added to `stops` in `simulate_treatment`.
- `r_min` in `Params` has no type annotation, so it is a class attribute, not a dataclass field: `with_(r_min=...)` will fail. `k_ab_of_a` ignores it anyway and hard-codes `r_min = −r_growth`.
- ORS affects only `V` and `K`. So the no-ORS and ORS-alone curves overlap exactly for `N_SI`, `E`, and stool. That's expected, not a bug.
- The repeated peaks in `N_SI` before treatment are a real feedback loop. More bacteria raise `E` and therefore washout, which lowers `N_SI`, which lowers `E` again.
