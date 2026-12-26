# Code_Aster R5.03.52 (CONTINUE) — extracted algorithm specification

> Source-verified extraction of the Code_Aster contact-friction algorithm
> ("lagrangien stabilisé", DEFI_CONTACT FORMULATION='CONTINUE'), master branch
> (`/DISK2/codes/code_aster/master/src`), for faithful reproduction in
> mfem-mgis. Manual: `docaster/source/manuals/man_r/r5/r5.03.52/`.
> Source: `src/bibfor/cont_algo/` (loop mgmt, chatter layer),
> `src/bibfor/cont_elem/` (element-level law/matrix/vector),
> `src/bibfor/te/te0364.F90` (matrix element RIGI_CONT),
> `src/bibfor/te/te0365.F90` (vector element CHAR_MECA_CONT).
> Where manual and source disagree, the source wins (noted inline).

## 1. Unknowns and discrete system

Monolithic: per contact point (collocation = integration point on the slave
surface), the DOFs are the displacements `u`, the contact multiplier `λ_n`
(LAGS_C, scalar) and the friction semi-multiplier `Λ` (LAGS_F1[/LAGS_F2],
tangent-plane components: `dim` in 2D… 1 tangent comp in 2D, 2 in 3D;
`Λ = [T][ψ]{Λ_h}`, `T = [τ1 τ2]`). Multipliers are TOTAL quantities, reset
to 0 at the beginning of each time step (manual eq-232/233).

Per point, with `n` the normal (Code_Aster orientation: `d_n > 0` at
penetration; `λ_n ≤ 0` compression), `P^τ = I − n⊗n`, `P^n = n⊗n`:

- gap `d_n = ⟦x⟧_n` (current), augmented multiplier `g_n = λ_n − ρ_n d_n`;
- slip `s = ⟦u − u_ref⟧_τ = P^τ⟦u − u_ref⟧` (from beginning of step;
  `v_τ = ⟦Δu⟧_τ/Δt`, `Δt` absorbed: `ρ̄_t = ρ_t/Δt`, eq-202/278);
- augmented semi-multiplier `h_τ = Λ + ρ̄_t s` (eq-129/278);
- slip direction `τ̂ = h_τ/‖h_τ‖` (eq-133);
- ball projection `Proj_{B(0,1)}(h) = h if ‖h‖≤1 else τ̂` (eq-132);
- its differential `P^B = (I − τ̂⊗τ̂)/‖h‖` in slip, `I` in stick (eq-134/135).

### Statuses (sign fields, frozen during a Newton iteration)

- `S_u = 1` (contact) iff `g_n < 0` (source `mmstac`: strict `< 0`; manual
  eq-115/280 says `≤ 0`), else 0 (open).
- `S_f = 1` (stick) iff `‖h_τ‖ ≤ 1` (source `mmstaf`/`mmtrpr`: plain norm,
  NO band in the primary status test), else 0 (slip). Friction statuses are
  evaluated only in contact; `λ_n == 0` exactly ⇒ phase NCON (friction
  released, `Λ ← 0`).
- Statuses are evaluated BEFORE the Newton iteration from the current DOFs
  (eq-282) and frozen during it (`mmstac`/`mmstaf` → `mm_cycl_algo` →
  fields → element passes).

### Rows of the coupled system (manual eq-210/217, source-verified)

**u-row** (equilibrium, `L_u = G_ext − G_int − G_c − G_f`):

- contact force (stabilized, eq-158/159/206): `−G_c = −S_u g_n n` — the
  force uses the AUGMENTED multiplier `g_n`, not `λ_n` (this is the
  stabilization trick: in contact at the root `d_n = 0` so `g_n = λ_n`).
- friction force (eq-160/207): `−G_f = −μλ_n[S_f h_τ + (1−S_f)τ̂]` — stick
  uses `h_τ` (elastic-predictor-like), slip saturates at `μλ_nτ̂`.
- `J_uu` additions (annex A/C, variant 5):
  - contact: `+ρ_n S_u n⊗n` (eq-394-396; the geometric curvature terms
    `J_uu^{c,1}` are nonzero only for GEOM=NEWTON on curved masters — zero
    for plane node-to-point; the second variation of the NORMAL gap is kept
    through `g_n`, that of the TANGENTIAL gap is dropped, eq-319);
  - friction stick: `-μρ̄_tλ_n S_u P^τP^τ = +μρ̄_t|λ_n| S_u P^τ` (PSD,
    eq-408/409); slip: `-μρ̄_tλ_n S_u P^τP^BP^τ` (eq-410/411).
- `J_uc` (variant 5 coupling, ONLY when friction = ALGO_NEWT; zero for
  POINT_FIXE ⇒ symmetric variant 1):
  - contact part: `-S_u n` (eq-333/412-414: `∂(−G_c)/∂λ_n·Δλ_n`);
  - friction stick: `-μ S_u [P^τδu]·h_τ` (eq-337/338/415-417 — the source
    `MATR_EC` uses `P^τ(Λ + ρ̄_t s) = P^τ h_τ`; manual eq-417 drops `h_τ`,
    source wins); slip: `-μ S_u [P^τδu]·τ̂` (eq-339/418/419).
- `J_uf` (friction only): stick `-μλ_n S_u [P^τδu]·ΔΛ` (eq-340/345/421/422);
  slip `-μλ_n S_u [P^τδu]·P^BΔΛ` (eq-346/423/424).

**c-row** (Signorini weak form, eq-161/208; source `mmmvcc`):

- residual: `-(1/ρ_n)(λ_n − S_u g_n)·δλ_n`; roots: contact ⇒ `d_n = 0`
  (exact Lagrange constraint), open ⇒ `λ_n = 0` (release).
- `J_cu = −S_u n·δu` (eq-349/425-427); `J_cc = −(1−S_u)/ρ_n` (eq-352/428-430:
  ZERO in contact, `−1/ρ_n` open). Penalty contact: residual
  `-(1/ρ_n)(λ_n + ρ_n d_n)`, `J_cc = −1/ρ_n` always (eq-177).

**f-row** (Coulomb weak form, eq-162/209; source `mmmvff`):

- residual (manual eq-162, the mathematically consistent form):
  `(μλ_n/ρ̄_t)[Λ − S_f h_τ − (1−S_f)τ̂]·δΛ + (1−S_u)Λ·δΛ`. Roots: stick ⇒
  `s = 0` (via `h_τ = Λ + ρ̄_t s`), slip ⇒ `Λ = τ̂`, open ⇒ `Λ = 0`.
  NOTE (source quirk): `mmmvff` evaluates the stick AND slip branches as
  `(μλ̂/ρ̄_t)(Λ − h_τ)·δΛ = −μλ̂ s·δΛ` (the `(Λ−h)` form), which does NOT
  vanish at the slip solution; Code_Aster tolerates this with loose
  convergence criteria (RESI_GLOB_MAXI=10 in ssnp153a; RESI_FROT=10 in
  sdnl140a). The reproduction uses the eq-162 form (vanishes exactly at the
  Coulomb solution in all three phases; linearized by exactly the J blocks
  below) — reliability first.
- `J_fu`: stick `−μλ_n S_u S_f [P^τΔu]·δΛ` (eq-355-358/431-433); slip
  `−μλ_n S_u (1−S_f) [P^τP^BΔu]·δΛ` (eq-359/434/435).
- `J_fc = 0` (variant 5: `Δ_{λ_n}G̃_f = 0`, eq-360).
- `J_ff`: stick (contact) `0`; slip (contact) `(μλ_n/ρ̄_t)(I − P^B)` in the
  tangent plane (eq-365/437/438); open `−δΛ` (eq-439). Penalty friction
  adds `(μλ_n/ρ̄_t)T^tT` terms (stick and slip).

**Symmetry rule (source `te0364`)**: the element matrix is written UNSYMMETRIC
iff `(penalty contact and no friction) or (friction = ALGO_NEWT) or
(penalty friction)`; otherwise SYMMETRIC (variant 1: POINT_FIXE friction +
standard AL contact). GNM ⇒ unsymmetric (MUMPS); FPM ⇒ symmetric.

## 2. Resolution algorithms (manual ch. 5, `ALGO_RESO_*`)

Three nested fixed-point loops over the three contact-friction
nonlinearities: `<J>` geometry (pairing + local frame), `<L>` friction
threshold `λ_s` (Tresca fixed point), `<I>` contact statuses (active-set-like
from the discrete contact). Each `ALGO_RESO_{GEOM,FROT,CONT}` ∈
{POINT_FIXE, NEWTON} ⇒ 8 variants, 3 useful:

- **GNM** (NEWTON/NEWTON/NEWTON): one Newton loop; fastest; "manque parfois
  de robustesse", "très dépendant du choix des paramètres d'augmentation",
  needs the cycle control. Unsymmetric tangent (variant 5/8 coupling).
- **PNM** (POINT_FIXE/NEWTON/NEWTON) — Code_Aster DEFAULT: geometry frozen
  per step (pairing + normal fixed; re-paired only at step start or via
  NB_ITER_GEOM), friction threshold and statuses coupled Newton. "Excellent
  compromis".
- **FPM** (POINT_FIXE×3): "le plus robuste", expensive (many Newton
  iterations), "relativement insensible au choix des paramètres
  d'augmentation"; symmetric (variant 1). Threshold `λ_s` fixed during the
  `<L>` loop (`mmlagc`: `λ = λ_s` unless ALGO_NEWT; `λ_s` init 0 or
  SEUIL_INIT), statuses fixed during `<I>`.

Quasi-static incremental form; dynamics via θ-scheme/Moreau (out of scope
for the node-to-node tests; the incremental displacement form eq-202 is the
common core).

## 3. Per-Newton-iteration orchestration (source `mmbclc`/`mmmbca`)

1. (GEOM=NEWTON) re-pairing (`mmctcg`) + create late contact elements
   (`mmligr`/LIGREL).
2. `mmstat`→`mmmbca` — per contact point:
   - extract `λ_n` (LAGS_C) and `Λ` (LAGS_F1/F2) from the CURRENT solution
     fields; displacement increments from the beginning of the step
     (`disp_cumu_inst`);
   - evaluate gap `d_n`, normal, tangents at the point (`mmeval_prep`);
   - `mmstac`: `S_u = [g_n < 0]`; `mmstaf`: `S_f = [‖Λ + ρ̄_t s‖ ≤ 1]`;
   - `mm_cycl_algo`: chatter layer (below) ⇒ final statuses
     (`indi_cont_curr`, `indi_frot_curr`), adapted coefficients, blending
     flags, penalty-fallback decisions;
   - geometry residual `RESI_GEOM` = ‖current − previous contact/projection
     coordinates‖/arete_max (Newton geometry loop criterion);
   - global: mean contact pressure criterion `RESI_CONT`
     (`|p_prev − p_curr| < RESI_CONT·|p_curr|` ⇒ contact loop converged).
3. `mmchml`→`mmchml_c`: push per-point statuses, coefficients (ρ_n, ρ̄_t, μ),
   blending α's, previous-iteration state (pressure, status, gap, tangents,
   coordinates) and flags into the element input record (PCONFR/CYCHIS).
4. Element passes: vector (te0365: forces + law residuals) and matrix
   (te0364: coupled J blocks, α-blended when cycling flags set) ⇒ assemble
   the global coupled system ⇒ Newton solve ⇒ convergence check:
   standard MECA_NL criteria + `RESI_FROT` (relative variation of LAGS_C,
   `mmmcrf`) + RESI_GEOM + RESI_CONT.

## 4. Chatter-treatment layer (manual ch. 8, source `mm_cycl_*`)

Keyword `ADAPTATION` ∈ {NON (default), ADAPT_COEF, CYCLAGE, TOUT} maps to
`type_adap` (cazocc): ADAPT_COEF ⇒ 1 (friction NEWTON, standard contact),
2 (+penalty contact ⇒ Bussetta), 3 (penalty contact, no friction NEWTON),
7 (ALGO_FROT=PENA + ALGO_CONT=STANDARD); CYCLAGE ⇒ 4; TOUT ⇒ 4 + the above.
In `mm_cycl_algo`: `l_coef_adap = type ∈ {1,2,5,6}` (coefficient
adaptation), `treatment = type ∈ {4,5,6,7,11}` (blending/status treatments).
Treatment disabled per point when the master element changed.

### 4.1 Detection (per point, histories in CYCHIS/CYCNBR/CYCETA)

- **d1 contact/open**: bitmask status history over a window
  (`cycl_long_acti`), period-2 detection (`iscycl`); zoning by the augmented
  multiplier `g_n` vs grazing pressure `1e-3·arete_min` (`mm_cycl_zonc`:
  zone 4 deep contact `g<−pres_near`, 3 near contact, 2 near open, 1 deep
  open); sub-types 1..5 (`mm_cycl_d1_ss`); sub-type 1 = grazing cycling.
- **d2 stick/slip**: 3-iteration window bitmask; erased when the point
  opens; on detection compute `‖h_τ‖` prev/curr, zone with the ±2% band
  (`mm_cycl_zonf(0.98, 1.02)`: −2 deep stick, −1 near-stick [0.98,1],
  0 near-slip (1,1.02), +2 deep slip >1.02; +1 unreachable); sub-cyclings
  11..14 pick α_frot ∈ {0.1, 0.5, 0.9} by zone pairs. **The ADHE_GLIS
  treatment is DISCONNECTED in master** (V14.1: "test sur ssnv128p: on
  passe de 10 iterations a 182 iterations") — flags set to α=1.
- **d3 slip forward/backward**: only while slipping (both prev and eval
  slip); reversal = angle between `s_prev` and `s_curr` ≥ 180°−5°;
  sub-types by magnitudes (1e-6 thresholds).
- **d4 old flip-flop**: pressure-stabilization residual
  `|p_curr − p_prev|/F_refe` (or `|p_curr|/F_refe` on re-contact),
  `F_refe = max(1e12·n_pts·(arete_max/arete_min)·arete_min, 1, p̄)`;
  treatment currently commented out.

### 4.2 Treatment (order in `mm_cycl_algo`)

1. **Coefficient adaptation** (`l_coef_adap` ⇒ `mm_cycl_trait`): stick/slip
   cycling ⇒ `mm_cycl_t2`: band ±5% (`mm_cycl_zonf(0.95, 1.05)`), pick the
   prev/curr pair near the discontinuity ('Sticking'/'Sliding'), then
   `mm_cycl_adaf`: from the current ρ̄_t, ×2 up to 30 steps while
   `‖h‖` not ≤ 0.95 ('Sticking') / ≥ 1.05 ('Sliding'), bounds [1e-8, 1e8];
   on bound: revert, switch direction (÷2), again 30 steps; failure ⇒
   stat −10, no adaptation. Zone-wide min/max of ρ̄_t tracked (CYCCOE).
2. **Glissière** (bilateral): force contact, converged.
3. History save (12 slots: statuses, coefficients, pressures, distances).
4. **Contact cycling** (d1 detected, `iter_newton ≥ 3`, treatment):
   - sub-type 1 (grazing): declare the point's contact loop converged
     ("critère contact ignoré: grezillant");
   - else: set `l_prev_cont` flag ⇒ elements use the PREVIOUS status
     (frozen) and blend matrices with α = 0.9 (cychis+59/+56); then
     `search_opt_coef`: find ρ_n ∈ [1e-8, 1e8] (scan ×4, log-dichotomy
     refine, ≤500 iters) such that the contact status evaluated with
     (λ_prev, d_prev) equals that with (λ_curr, d_curr) after projecting
     both pairs onto the admissible cone (gap>1e-6→0, pres>1e-6→−1e-15);
     if found (ALGO_NEWT): set both history statuses to the agreed status
     and ρ_n := coef_opt (current AND previous slots).
5. **Stick/slip cycling** (d2): disconnected (α := 1, flag off).
6. **Slip forward/backward** (d3, iter ≥ 3, treatment): force stick
   (`indadhe2` flag + `l_prev_fric` flag ⇒ `mmmsta` overrides `ladhe =
   TRUE`), α_frot := 0.9.
7. **Bussetta** (type ∈ {2,3,6,7} or robust mode 4; penalty contact):
   penetration control — if `d_n > dist_max` (`PENE_MAXI` or relative
   `1e-2·arete_min`): `ρ_n ×= |d_n|/dist_max`, `bussetta_algorithm`,
   ×3 if `continue_pene==1`, cap `max_coefficient` (×0.01, `continue_pene=2`
   "critère trop sévère"); `continue_pene=1` if `dist_max > arete_min`
   ("critère trop lâche").
8. **Penalty friction deep slip** (`ALGO_FROT=PENA`, standard contact):
   if `‖s‖ > 1e-6·GLIS_MAXI`: `ρ̄_t := 10·arete_max/arete_min/GLIS_MAXI`.
9. **Contact-loop convergence**: `mmcvca = (status_prev == status_curr)`;
   if not converged AND treatment AND `iter_newton > it_cycl_maxi + 3`
   (`it_cycl_maxi = 6` ⇒ iteration 10): **automatic penalty fallback**
   ("On bascule en mode pénalisé automatiquement jusqu'à convergence puis
   on revient en standard quand le statut se stabilise: ssnv128z"):
   project (gap, pres) onto the negative cone, re-evaluate statuses, set
   `l_prev_cont`, α_matr = 0.99, α_vect = 1.0, robust mode 4 (Bussetta),
   `ρ_n := 1/arete_min` if not already penalized; converged when statuses
   agree. `mmcvca &= (no point changed status)`.
10. **Propagation** (`mm_cycl_prop`, end of `mmmbca`, type ∈ {1,2,5,6}):
    per friction point with adaptation history: compute `‖h‖` with the
    point's ρ̄_t, with the zone max and min; zone-classify (±5% band);
    propagate the max coefficient if: same zone, OR point near (−1/0/+1)
    and the trial moves it away (−1→−2, +1→+2) or stays in the band;
    else try the min coefficient (≤100 retries). Propagated:
    `ρ̄_t := max(ρ̄_t, ρ̄_t^zone_max)`.

### 4.3 Blending formula (source `mmCombLineMatr`, quirk preserved)

Effective coefficient `coef = (α+1)/2` (α=0.9 ⇒ 0.95; α=0.99 ⇒ 0.995);
`blend = coef·M_curr + (1−coef)·M_prev`; accept if
`‖blend − M_curr‖ ≤ 1e-6‖M_curr‖`, else `M := 0.9999·M_curr + 0.0001·blend`.
(The first assignment `α·M+(1−α)·M_prev` in the source is dead code; the
damped loop degenerates. Reproduce the effective formula.) Vector blending
fields (α_vect) exist in the records but the CONTINUE element path does not
consume them in master.

## 5. Penalty formulation and initialization (fallback)

`ALGO_CONT/FROT='PENALISATION'`: `λ_n = −(κ_n d_n)^+`,
`Λ = Proj_{B}(κ_τ v_τ)` (eq-173/176); multiplier DOFs kept for architecture
(eq-177/178 rows). Coefficient initialization from the assembled matrix
diagonal (eq-297-301): `r_min`/`r_max` on the diagonal ⇒
`ρ_n = 10^{log(r_max)/3}` (case 1), `10^{16}·a_min` (`r_min` null),
`10^{log(r_min)}` (`r_max` huge); penalized friction:
`ρ̄_t = 1e-3·estimated_coefficient·arete_min/GLIS_MAXI` (source
`mmchml_c`). First-iteration contact coefficient:
`max(estimated, stored)`, ×1e-6 if standard AL.

## 6. Parameters

- `COEF_CONT` (ρ_n), `COEF_FROT` (ρ̄_t = ρ_t/Δt, user absorbs Δt),
  `COULOMB` (μ, per zone), `SEUIL_INIT` (λ_s init), `CONTACT_INIT`
  (initial statuses; hypostatic problems), `GLISSIERE` (bilateral),
  `NB_ITER_GEOM`, `GRAND_GLIS` (slip writing: projected increment vs
  continuous master-point kinematics), `EXCL_FROT_*` (excluded friction
  directions), `DIST_ESCL/DIST_MAIT` (initial gaps), `PENE_MAXI`,
  `GLIS_MAXI`, `RESI_CONT/RESI_FROT/RESI_GEOM` (criteria), `ADAPTATION`,
  `TYPE_RESOL` (MUMPS for unsymmetric).
- `it_cycl_maxi = 6`; `cycl_long_acti` (d1/d3 window); d2/d4 windows = 3.

## 7. Verification anchors (astest)

- `ssnp153a`: CONTINUE + COULOMB(0.3), GNM (geom/cont NEWTON, frot default
  NEWTON), MUMPS, `RESI_GLOB_MAXI=10`, LISSAGE — smoothed normals.
- `sdnl140a/b/c`: two contact definitions on the same model: (1) geom FIXE,
  cont NEWTON, frot NEWTON, RESI_FROT=10; (2) geom FIXE, cont NEWTON, frot
  POINT_FIXE, RESI_FROT=0.1, RESI_GEOM=1e-3, COEF_FROT=1e6, COEF_CONT=1e9,
  CONTACT_INIT, DIST_APPA=0.2 — μ=0.2, ramped loads.
- `cont014a`: CONTINUE without friction (geometry/newton).
- Cautionary tale preserved in source: ADHE_GLIS blending disconnected
  (ssnv128p 10→182 iterations).

## 8. Conventions mapping to mfem-mgis

Code_Aster: `λ_n ≤ 0` (compression), `d_n > 0` penetration, friction force
on slave `μλ_n[...]` (negative ⇒ opposes). mfem-mgis (current friction
hooks): `P ≥ 0` compression, gap positive open (row gaps), friction
contribution `+μP[...]` to the residual. Mapping: `λ_n^CA = −P`,
`d_n^CA = −gap`, `g_n^CA = −(P + ρ_n·pen)`, statuses identical under the
sign flip (`S_u = [g_n < 0] = [P + ρ_n pen > 0]`... verify per row scale).
`Λ` (unit-ball semi-multiplier) maps directly to our normalized
semi-multiplier; `ρ̄_t` ↔ our `AugmentationParameter`; `μ` ↔
`FrictionCoefficient`.