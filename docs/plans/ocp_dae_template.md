# Plan: `ocp_pp_dae.hpp.tem` — ocp++ DAE continuous-time model template

## Goal

Add a new gentran template that generates, for any CADyn/CAGEM model, a
self-contained C++ header exposing the model as an **ocp++ continuous-time
DAE model** (the duck-typed contract in
`ocp++/include/ocp/integrators/dae_model.hpp`, consumed by
`ocp::ImplicitRkIntegrator`) together with a **user-supplied parameter
struct** that exposes every model parameter by name through the **ocp++
inspect protocol** (`ocp++/include/ocp/utils/inspect.hpp`).

Starting point / semantic reference: `gen/templates/cadyn_acados.m.tem`
(implicit second-order model, `f_impl_expr`), with code-generation
mechanics copied from `gen/templates/cadyn_ode1.hpp.tem` (symbolic C++
emission via `genopt` / `do_assign` / `genmat`, externals).

## Deliverable

`gen/templates/ocp_pp_dae.hpp.tem` — invoked through the existing
infrastructure with one infrastructure tweak (below):

```matlab
makeCAGEM(model_path, target_path, 0, {'_ocp_pp_dae.hpp'})
% -> <target>/<model>_ocp_pp_dae.hpp
```

`cadyn_gen_template.mac` resolves `templ_ext` by stripping `.tem` and an
optional `cadyn_` prefix, so `ocp_pp_dae.hpp.tem` (deliberately **without**
the `cadyn_` prefix) produces the output name `<model>_ocp_pp_dae.hpp`.

### Infrastructure tweak: `makeCAGEM.m` → `get_generator()`

`get_generator()` only looked for `templates/cadyn_<gen>.tem` before
falling back to a `cadyn_gen_<gen>.mac` script. It now tries a **bare**
`templates/<gen>.tem` when the `cadyn_`-prefixed file is absent, so
non-`cadyn_` templates (like this one) work unchanged.

### Pipeline fixes found during validation (separate from the template)

- `gen/cagem_input.mac`: `TrefG` / `elastic_dof` empty-array guards moved
  before the first `listarray` use (crashed on T0_opt, which declares no
  `TrefG`).
- `gen/cagem_generalize.mac`: `eps` was missing from the block-local
  variable list. It leaked into `fullratsubst([eps^2=0, ...])`, which
  reduced to `[1=0, ...]` and wiped **all** EOMs to `f = [0]`.

## Generated header contents (`<model>_ocp_pp_dae.hpp`)

Include guard `<model>_OCP_PP_DAE_HPP` (lowercase filename — `upcase` is
undefined in the Maxima build this was developed against); includes
`<array>`, `<cmath>`, `<Eigen/Dense>`, `"ocp/utils/inspect.hpp"`; file-scope
`typedef double real_type;` (required by `genopt`'s temp emission).

1. **`<Model>Parameters`** — user-facing parameter struct
   - one member per entry of `sysdef@all_params`:
     scalar → `double <name> = 0.0;`
     matrix R×C → `Eigen::Matrix<double, R, C> <name>;` (zero-initialized
     in the constructor; only emitted when subvar params exist)
   - cagem keeps parameter symbols unbound, so no numeric defaults are
     available at generation time; zero-init is the v1 default.
   - `template <class Visitor> static constexpr void inspect(Visitor&& vis)`
     listing every leaf: `vis("<name>", &<Model>Parameters::<name>);`
     (scalars and fixed-size Eigen matrices are both valid inspect leaves;
     no bounds declared — physical parameters may be negative).
     Empty for zero-param models (e.g. pendulum); `has_inspect` still
     reports true.
   - This makes every parameter readable/writable by name from the host
     (`ocp::inspect::leaf_names`, `get_double`/`set_double`,
     `get_matrix`/`set_matrix_double`).

2. **`<Model>Dims`** — `ocp::Problem` Dims tag:
   `nx` (see layout below), `nu`, `ng = ne = nl = ng_t = ne_t = nl_t = 0`,
   `np = 0` (model parameters live in the duck-typed `Parameters` struct,
   not the NLP sensitivity vector), `fixed_initial_state = false`,
   `has_dynamics_hess = false`, `has_constr_hess = false`,
   `state_names` / `control_names` (`std::array<const char*, N>` from the
   C-slot symbol names, e.g. `"q[1]"`, `"Tgen"`), and all 12 empty
   `std::array<int, 0>` box/soft index sets. Documented as the starting
   point a concrete problem extends (adding constraints, box sets, …).

3. **`<Model>`** (class named after the model file, e.g. `T0_opt`) —
   duck-typed ocp++ DAE model (all methods `const`; the class carries
   `state_t` / `control_t` / `jac_t` / `jac_u_t` typedefs of the
   `Problem<Dims>` Eigen types):
   - `state_t F(const state_t& x, const state_t& xdot, const control_t& u,
     double t) const`
   - `void F_jac(const state_t& x, const state_t& xdot, const control_t& u,
     double t, jac_t& dFdx, jac_t& dFxdot, jac_u_t& dFdu) const`
   - `<Model>Parameters param;` — member named `param` (the aero external
     code references `param.<name>` through the `SYSTEM` macro).
   - `F_hess_prod` is **intentionally omitted**: the
     `dae_supports_hess_prod` SFINAE probe then reports false and
     `ImplicitRkIntegrator` falls back to the zero composed HVP
     (Gauss-Newton). Exact HVP is a possible phase-2 extension.
   - time: models are time-invariant; `t` is ignored (`(void)t;`).
   - outputs (`y`) are **not** emitted: the DAE contract has no outputs
     hook. `y` is only used in the state-elimination test (a state that
     appears only in `y` is kept, so a user problem can still constrain it).

### Externals contract

If `sysdef@sys_rel@external` is non-empty:
- plain `double <external>;` / `double <d_external>;` members, zeroed in
  the constructor;
- the class declares **non-const** `void calculateExternal();` /
  `void calculateExternalWithDeriv();` — the definitions live in the
  user's `<model>_Externals.hpp`, which the generated header includes at
  the bottom (the user file uses `#define SYSTEM <Model>` +
  `#include "aerodynamics.hpp"`, mirroring the ode1/descriptor templates);
- `F` / `F_jac` are `const` (the IRK integrator stores the DAE by value
  and its `value()` / `value_jac()` are const), so they invoke the
  externals via
  `const_cast<<Model>*>(this)->calculateExternal…()`.
  (Pointer form deliberately: gentran mangles `literal` string arguments
  that *start with* `&` — it drops the `&` — so
  `const_cast<<Model>&>(*this)` cannot be emitted from a template.
  Acceptable: UB only if the user itself holds a `const` DAE and mutates
  through a second reference; documented in the header comment.)
- `mutable` `states` / `inputs` named-accessor structs of plain doubles
  (e.g. `states.phi_rot_d`, `inputs.theta` — exactly what the aero code
  reads), populated at the top of `F` / `F_jac` **before** the
  `calculateExternal` call. `states_t` carries one member per model state
  (positions + velocities); non-kept slots stay 0.

## State / residual layout

The acados implicit model emitted by `cadyn_acados.m.tem` is a **square
DAE** (`x`, `xdot`, `F` all of length `nx`), so it maps 1:1 onto ocp++'s
DAE contract — no projection or dimension surgery is needed. Verified on
both validation models:

- `nx = n_kept_pos + n_kept_velo`, where a DOF's position is kept iff
  `not (freeof(states[i], f) and freeof(states[i], y))` and its velocity
  iff `not (freeof(states_dd[i], f) and freeof(states_dd[i], y))` (same
  elimination test the acados/ode1 templates run).
- `x` (length `nx`): `[ kept positions (DOF order); kept velocities (DOF order) ]`
- `xdot` (length `nx`): `[ dot(kept positions); qdd of kept velocities ]`
- `F` rows (length `nx`, the template's `f_` list):
  - the EOM rows (`sysdef@f`, one per DOF), after the velocity-elimination
    substitution `states_d[j] -> xdotph[j]` for velo-eliminated DOFs `j`,
    where `xdotph[j]` is a **gensym placeholder** (the acados template's
    `concat('dot, states[j])` is a latent bug: it breaks on default states
    `q[i]` and can collide with model symbols);
  - plus the auxiliary **direct-integrator** row `xdotph[i] - states_d[i]`
    for every DOF with both position and velocity kept.
- Generation-time check: `length(f_) == nx`, else hard error (a DOF with
  neither position nor velocity kept would desynchronize the layout).
- `dF/dxdot` is block triangular with diagonal blocks
  `(M_kept, I)` — structurally invertible; numerically invertible iff the
  kept mass/inertia submatrix is nonsingular, which is the same condition
  that makes the acados implicit model well-posed.

Verified layouts:
- pendulum (1 DOF, fully kept): `nx = 2`, `x = [q1, qd1]`,
  `xdot = [dot(q1), qdd1]`, `f_ = [M*qdd1 + 2000*sin(q1) - 981*q1*...;
  dot(q1) - qd1]` (the integrator row), `dFdx(1,1) = -1`.
- T0_opt (3 DOF, custom states): `nx = 3`, `x = [Tgen, theta, phi_rot_d]`,
  `xdot = [dotTgen, dottheta, phi_rot_dd]` — DOF1 (phi_rot) keeps only the
  velocity; DOF2/DOF3 (Tgen, theta) keep only the positions, their EOM
  rows `Tgen_d - dTgen` / `theta_d - dtheta` becoming the integrator rows
  via the velo-elim substitution. `dFxdot` block-diagonal
  `[[0, 0, M], [1, 0, 0], [0, 1, 0]]`.

Symbol → C++ mapping (built into the template's `subst_list`, applied
through `genopt` / `do_assign` / `genmat` C output):
- `states[i]` → `x[kpos_i]`, `states_d[i]` → `x[kvel_i]`
- `xdotph[i]` → `xdot[kpos_i]`, `states_dd[i]` → `xdot[kvel_i]`
- `u[j]` → `u(j-1)`
- each scalar parameter symbol → `param.<name>` (subvar/matrix params are
  **not** in the mapping — they only live in the Parameters struct and
  reach the model through externals)
- externals / d_external → class members (no mapping needed)

Generation-time sanity check (maxima, in the template header block): after
applying `subst_list`, every free symbol of (f_ rows ∪ all Jacobian
entries) must be a C slot (`x[..]`, `xdot[..]`, `u[..]`), a `param.*`
symbol, or an external/d_external name — otherwise `error(...)`.
(`free()` only returns atoms/symbols, so C math functions such as `sin`
never trip the check.)

## Jacobians

Computed symbolically in maxima (as in `cadyn_ode1.hpp.tem`):
`dFdx = jacobian(f_, x_syms)`, `dFxdot = jacobian(f_, xdot_syms)`,
`dFdu = jacobian(f_, u)` (omitted when `nu = 0`), all `simplify`d.

`F()` emits one `genopt([f_])`; `F_jac()` emits one
`genopt([dFdx, dFxdot(, dFdu)])` followed by `genmat` per block. Without
varargs, `genopt` wraps all inputs in a single shared `optimize` block and
emits scalar temps as `real_type tempN = …;` (matrix-valued temps are
inlined, same as ode1).

`precalcConsts` is **dropped** (vs. the original plan): it is not part of
the ocp++ DAE contract, and `makeCAGEM` forces `reduce_consts = 0` (its
"Reduce constants seems to be broken" guard), so the
`const_matrix_once` / `with_only_consts` split path would be dead code.
Full matrices are always emitted; no `setZero` pre-pass needed.

## Validation plan

Models:
- `examples/pendulum.mac` (1 DOF, default states; `u = []`, `y = []`,
  `all_params = []` — exercises the zero-input / zero-param / no-external
  edge cases).
- `CADynTurb-T0_opt/model/T0_opt/generated_tracking_ocp/T0_opt.mac`
  (custom states, velo-elimination, mixed-case parameter names (`GBRatio`,
  `GenIner`), a matrix parameter (`cp_lut[25,91]`), and externals).

Tests (C++ driver in `/tmp/opencode/cadyn_test/`, g++ 13, Eigen at
`/usr/local/include/eigen3`, ocp++ includes at `…/ocp++/include`):
1. **FD check**: `F` and `F_jac` blocks vs 5-point central differences.
2. **inspect round-trip**: `leaf_names` lists all params incl. the
   `cp_lut` matrix leaf; `set_double`/`get_double` round-trip a scalar;
   `set_matrix_double` round-trips `cp_lut`; confirm `F` changes with the
   new values.
3. **`dFxdot` invertibility**: `Eigen::FullPivLU` (`rank() == nx` +
   `determinant()` finite/nonzero; this Eigen 3.3.x has no `info()` on the
   LU classes) at a few sample points (informational; the
   block-triangular `(M_kept, I)` structure is the real guard).
   FD tolerance is roundoff-aware: the 5-point stencil error bound is
   `~1.5·eps·|F_row|/h`, so the check accepts
   `|err| <= max(1e-9, 50·bound, 1e-7·|ref|)` — a fixed 1e-7 absolute
   tolerance fails for `|F| ~ 1e6` (T0_opt) purely from FD roundoff.

**T0_opt externals caveat**: the user's real
`model/T0_opt/T0_opt_Externals.hpp` (→ `simulator/aerodynamics.hpp`) does
**not** compile against the T0_opt model — the aero code unconditionally
needs `param.cm_lut` / `inputs.theta` while T0_opt exposes only
`cp_lut[25,91]` and inputs `[dTgen, dtheta]` (written for a different T0
variant). The test driver therefore uses a **stub**
`T0_opt_Externals.hpp` that implements `T0_opt::calculateExternal` /
`calculateExternalWithDeriv` with the `cp_lut` bilinear LUT mirroring
`T0_opt_acados_external.m` (`cp = LUT(lam, theta_deg)`,
`P = rho/2·Arot·vwind³·cp`, `Trot = P/phi_rot_d`, plus derivatives).

## Validation results (2026-10-28)

`test_dae` (C++17, g++ 13.3, Eigen 3.3.9 at `/usr/local/include/eigen3`,
ocp++ includes at `/home/jgeisler-ai/repos/ocp++/include`):
**ALL TESTS PASSED** for both models.

- pendulum: 0-param struct (empty `leaf_names`), F matches the analytic
  reference, all of `dFdx`/`dFxdot` match 5-point FD to ~8e-12, `dFxdot`
  rank 2/2.
- T0_opt: 25 leaves (24 scalars + `cp_lut` 25x91); `set_double`/`get_double`
  and `set_matrix_double`/`get_matrix_double` (column-major) round-trips
  pass; F row 0 matches the independent analytic reference (bilinear LUT is
  exact) at three samples — unclamped, theta-clamped, and lambda-clamped —
  confirming the LUT grid orientation (rows = lambda, cols = theta_deg) and
  clamping semantics; all Jacobian blocks match 5-point FD within the
  roundoff bound; `dFxdot` rank 3/3 at all samples.

## Phase 2 (optional, separate step):
- end-to-end `ocp::ContinuousProblem` + `ImplicitRkIntegrator`
  (Gauss-Legendre 2-stage) SQP solve on a small pendulum OCP;
- exact `F_hess_prod` (full-z bilinear HVP from maxima) for the
  Newton/Hessian path.

## Files touched

| File | Change |
|---|---|
| `gen/templates/ocp_pp_dae.hpp.tem` | new — the template |
| `gen/makeCAGEM.m` | `get_generator()`: bare-`templates/<gen>.tem` fallback |
| `gen/cagem_input.mac` | pipeline fix: `TrefG`/`elastic_dof` empty-array guards |
| `gen/cagem_generalize.mac` | pipeline fix: `eps` added to block locals |
| `README.md` / `TODO.md` | mention the new generator (`'_ocp_pp_dae.hpp'`) |

## Resolved open questions (original list)

1. **Template name**: `ocp_pp_dae.hpp.tem` (output
   `<model>_ocp_pp_dae.hpp`), invoked as `makeCAGEM(…, {'_ocp_pp_dae.hpp'})`;
   enabled by the `makeCAGEM.m` fallback above.
2. **Identifier case**: gentran with `gentranlang 'c'` preserves symbol
   case (verified on T0_opt: `param.GBRatio`, `param.blade_mass`, …). No
   name-remap needed.
3. **Parameter defaults**: zero-init (scalars `= 0.0`, matrices
   `setZero()`). A generation-time default file is out of scope for v1.
4. **Scope of emitted code**: model-only (`Parameters` + `Dims` + model
   class). Emitting a full `ContinuousProblem` + integrator + driver is
   out of scope — cost/constraints are user-specific.
