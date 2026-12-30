.. _mfem_mgis_theory_contact_friction:

=======================================
Unilateral contact and Coulomb friction
=======================================

This page describes the algorithms of the unilateral contact with Coulomb
friction of the rigid body, implemented in the
``mfem_mgis::RigidBodyUnilateralContact`` constraint on top of the
multi-point constraint enforcement machinery described in
:ref:`Constraint enforcement <mfem_mgis_theory_constraint_enforcement>`.

The reference of the reproduction is the contact-friction resolution
algorithm of Code_Aster, reference document R5.03.52: the stabilized Lagrangian
formulation of the contact-friction problem, its augmented Lagrangian
friction law and its generalized Newton resolution. The parts which differ
from the reference are listed below, as well as the failure modes of the
earlier attempts.

Two enforcement routes are available, selected by the ``Strategy``
parameter of the constraint:

- ``LagrangeMultipliers``: the contact rows are the rows of the coupled
  Karush-Kuhn-Tucker system and the contact pressures are its exact
  multipliers. This is the acceptance route of the reproduction: the
  friction law is resolved monolithically, as the generalized Newton of
  the reference algorithm, and the Coulomb bound is the exact multiplier
  of the normal row.
- ``Elimination``: the rows are slaved and the reduced system has no
  multiplier unknown: it is generally symmetric positive definite and
  solvable by CG preconditioned by BoomerAMG. This is the HPC-friendly route, at the
  price of the back-computed normal-force estimates which drive the
  friction bound (see below).

Notation
========

Let :math:`f(\mathbf{x}, t) = 0` be the outer surface of the rigid body,
:math:`d(\mathbf{x}, t)` the signed distance to this surface, positive as
long as the point does not penetrate the body, and
:math:`\mathbf{n} = \nabla f / |\nabla f|` its outward unit normal. For
each node :math:`i` of the contacted elastic boundary, with
:math:`\mathbf{x}_i` its reference position, :math:`\mathbf{n}_{b,i}` the
outward unit normal of the elastic boundary and
:math:`h_i` the boundary element scale of the node:

- the contact normal is :math:`\mathbf{n}_{r,i} =
  \sigma_i\, \mathbf{n}(\mathbf{x}_i, t)`, where
  :math:`\sigma_i = \mathrm{sign}(\mathbf{n} \cdot
  \mathbf{n}_{b,i})`: the sign of the implicit surface being free, the
  normal of the rigid body is aligned with the outward normal of the
  elastic boundary, which makes the initial gap positive. The contacted
  boundary must be a true boundary whose normals point outward;
- under the finite strain hypothesis, which is the default, the gap is
  measured at the deformed position of the node:
  :math:`g_i(t, \mathbf{u}_i) = \mathbf{n}_{r,i} \cdot \mathbf{u}_i -
  \sigma_i\, d(\mathbf{x}_i + \mathbf{u}_i, t)`, the contact normal being also
  evaluated at this position, :math:`\mathbf{n}_{r,i} = \sigma_i\,
  \mathbf{n}(\mathbf{x}_i + \mathbf{u}_i, t)`, so that
  the nodes of the active set lie on the rigid body outer surface at the
  end of the time step. Under the small strain hypothesis
  (``SmallStrainHypothesis``), the gap is measured at the reference
  position and the contact normal is frozen at its initial evaluation;
- the constraint reads :math:`\mathbf{n}_{r,i} \cdot \mathbf{u}_i \le
  g_i(t, \mathbf{u}_i)`: the node may move away from the rigid body
  freely, but it cannot penetrate it.

In Code_Aster R5.03.52, the same objects are the gap :math:`d_n =
\left[\!\!\left[ \mathbf{x} \right]\!\!\right]_n` and the normal of the contact point
(the orientation convention is inverted: :math:`d_n > 0` at penetration and
:math:`\lambda_n \le 0` at compression).

The rigid body is provided with ``defineRigidBodyOuterSurface`` (implicit
surface :math:`f` and :math:`\nabla f`), or with an analytic body of the
``RigidBodyFactory`` (line, circle, ellipse in 2D; plane, sphere,
ellipsoid in 3D), or with a rigid body registered in the mesh
discretization. The rigid body may carry a prescribed rigid-body motion
(``RigidBodyMotion2D/3D``).

Unilateral contact: the active-set method
=========================================

The Signorini problem at node :math:`i` is the complementarity

.. math::

   \delta_i \ge 0, \quad P_i \ge 0, \quad \delta_i P_i = 0

where :math:`\delta_i = g_i - \mathbf{n}_{r,i} \cdot \mathbf{u}_i` is the
distance of the node to the rigid body and :math:`P_i \ge 0` the normal contact
force. It is resolved by an
active-set method, the same as for the fracture surface constraint: one
candidate row per contacted boundary node,

.. math::

   h_i\, \mathbf{n}_{r,i} \cdot \mathbf{u}_i = h_i\, g_i(t, \mathbf{u}_i)

the rows of the active set being exposed to the solver as equalities. The
active set is updated at the active-set iterations of the constrained
Newton solver:

- a row is released when the normal force it carries is tensile beyond the
  tolerance on the residual (:math:`P_i < -\mathrm{tol}`): the node leaves
  the contact;
- a candidate row joins the active set when the node penetrates the rigid
  body beyond the tolerance :math:`\max(10^{-10} u_{\max}, 100
  \epsilon\, |\mathbf{x}_i + \mathbf{u}_i|)`: the distance being computed
  at the deformed position, it can not be more accurate than the
  round-off errors on its coordinates;
- the gap and the contact normal are refreshed at the active-set
  iterations until the nodes of the active set lie on the rigid body outer
  surface (fixed point of the geometry iteration, monitored by the gap
  error and by the change of the normal, with stagnation fallbacks).

Under the finite strain hypothesis, the rows of the contacts enforced by
Lagrange multipliers are additionally refreshed at each Newton iteration
(``AbstractConstraint::refreshConstraintRows``):
the residual driven to zero by the Newton iteration is then the residual of
the continuous constraint, whose tangent contains the curvature term

.. math::

   \sum_i \lambda_i\, h_i\, \sigma_i\, \nabla^2 d(\mathbf{x}_i +
   \mathbf{u}_i, t)

accumulated into the :math:`(1,1)` block of the coupled system by
``AbstractConstraint::accumulateCurvatureHessian``. The Hessian of
the signed distance is provided by the analytic rigid bodies (circle and
sphere :math:`(\mathbf{I} - \mathbf{n} \otimes \mathbf{n})/\rho`; ellipse
and ellipsoid: the parallel-surface shape operator at the closest point) and
vanishes for the flat bodies. For the general bodies defined by an implicit
surface, it is computed by central finite differences of the normal, projected
onto the tangent plane. For the mesh-based rigid bodies, it is the derivative of
the normal at the closest point :math:`\mathbf{y}(\xi_1, \xi_2)`:

.. math::

   \mathbf{H} = \sum_{\alpha, \beta} \mathbf{n}_{,\alpha} \otimes
   \left(m^{-1}\right)_{\alpha \beta} \mathbf{y}_{,\beta},
   \quad
   m_{\alpha \beta} = \mathbf{y}_{,\alpha} \cdot \mathbf{y}_{,\beta}
   - (\mathbf{x} - \mathbf{y}) \cdot \mathbf{y}_{,\alpha \beta}

where the matrix :math:`m` is obtained by derivation of the orthogonality
conditions :math:`(\mathbf{x} - \mathbf{y}) \cdot \mathbf{y}_{,\alpha} = 0`. It
is the parallel-surface shape operator for a curved facet, i.e. an element of
second order, and it vanishes for a flat facet, unless the surface is smoothed
(``SmoothingAngle`` parameter). The derivative of the smoothed normal is not
symmetric: only its symmetric part is kept.

The Hessian is not available at the edges and at the corners of the mesh-based
bodies: the linearization is then a quasi-Newton one, the contact normal still
following the deformed position of the nodes. The solution, if it is found, is
the same, but the iterations converge linearly, with a ratio proportional to
the contact force and to the curvature. They diverge if this ratio is greater
than one, which is likely if the surface is concave.

The rows of the contacts enforced by elimination are frozen during a Newton
resolution: they are linearized at the solution :math:`\mathbf{u}^{(k)}` of
the previous active-set iteration. The same curvature term
:math:`\mathbf{H}`, evaluated with :math:`\mathbf{u}^{(k)}` and its
multipliers, is then added to the equilibrium of the next resolution as the
forces :math:`\mathbf{H} (\mathbf{u} - \mathbf{u}^{(k)})`. These forces
vanish at the fixed point, hence the solution is unaffected, and the
active-set iteration becomes a Newton iteration on the geometry of the
contact, instead of a fixed point iteration which converges linearly, and
diverges if the curvature term exceeds the tangential stiffness of the
structure.

In the reference algorithm, the contact status is the sign field
:math:`S_u = [\,g_n < 0\,]`, evaluated before the Newton iteration and
frozen during it. The weak form of the contact constraint is the c-row of
the stabilized Lagrangian:

.. math::

   -(1/\rho_n)(\lambda_n - S_u g_n) \cdot \delta\lambda_n

with the augmented multiplier :math:`g_n = \lambda_n - \rho_n d_n`. Its
roots are the exact Signorini conditions: in contact, :math:`d_n = 0`
(the Lagrange constraint); open, :math:`\lambda_n = 0` (the release). This
library resolves the same fixed point with exact rows: the active-set
equalities replace the stabilized residual, and the multiplier of the row
is the contact pressure, so the augmentation parameter :math:`\rho_n` does
not appear. The status :math:`S_u` is the active-set membership; the
orchestration of the reference algorithm corresponds to
``RigidBodyUnilateralContact::updateActiveSet`` and
``RigidBodyUnilateralContact::releaseTensileRows`` driven by the
constrained Newton solver.

The two enforcement routes
==========================

Lagrange multipliers (acceptance route)
---------------------------------------

The rows of the active set are the rows of the coupled KKT system

.. math::

   \begin{pmatrix} \mathbf{A} + \mathbf{B}^T \mathbf{W} \mathbf{B} +
   \mathbf{K}^f + \mathbf{K}^c & \mathbf{B}^T + \mathbf{J}_u^f \\ \mathbf{B} &
   \mathbf{0} \end{pmatrix} \begin{pmatrix} \mathbf{u} \\
   \boldsymbol{\lambda} \end{pmatrix} = \begin{pmatrix} \mathbf{f} \\
   \mathbf{0} \end{pmatrix}

with :math:`\mathbf{B} = \mathbf{M}\mathbf{P}` the constraint rows
expressed in the primary unknowns, :math:`\mathbf{W}` the row weights,
:math:`\mathbf{K}^f` the slip tangent, :math:`\mathbf{K}^c` the curvature term
and :math:`\mathbf{J}_u^f` the friction coupling (see below). The multipliers of the exposed rows are
the normal contact forces in physical units: the Coulomb bound
:math:`\mu P_i` is read from the exact KKT multiplier of the normal row of
node :math:`i`. The coupled system is indefinite: a direct solver is
required (UMFPack in sequential; MUMPS in parallel, unsymmetric when the
friction coupling is present — see below), as the generalized Newton of
Code_Aster is solved by MUMPS.

Elimination (symmetric, multiplier-free route)
----------------------------------------------

The rows of the active set are slaved: the reduced system has no multiplier
unknown. It is symmetric positive definite at a stable solution (the
elimination of an SPD system plus the positive semi-definite friction tangent
and the curvature term), hence solvable by CG preconditioned by BoomerAMG (test
utility linearsolver identifier 7). During the iterations, the friction tangent
is not symmetric if a part of a slip is discarded, see below.
This is the HPC-friendly route: no direct solver, one field instead of two.

The normal contact force which sets the Coulomb bound is then not an
unknown: it is recovered by back-computation from the residual
(:math:`\boldsymbol{\lambda} = -\mathbf{B}_s^{-T} \mathbf{r}_s` at the
slaved degrees of freedom), and the friction bound reads this estimate.
The estimate is refreshed at each Newton step from the residual of the
current iterate, hence it is self-consistent with the load it generates.
This refresh cadence is the only one: the lagged refresh, at the active-set
iterations only, was removed after having locked the marginal nodes of the
deep-shear front into a period-2 orbit — the held state of a marginal corner
node read a tensile normal force every iteration (an artifact of the lagged
estimate: the friction bound made the equilibrium of the held+slipping state
differ from the true constrained equilibrium), the release criterion
released it, the released node sank and was reactivated, forever.

The accuracy of the back-computed estimates is proportional to the Newton
tolerance: the Coulomb bound check at the slipping nodes fails by the
amount of the estimate error, so this route requires the tighter 1e-8
Newton relative tolerance (the Lagrange multipliers route accepts 1e-5,
and 1e-3 for benchmark-level checks). The reactions recovered by
``NonLinearEvolutionProblem::getConstraintMultipliers`` and
``RigidBodyUnilateralContact::computeContactReaction`` are
estimates under this route, not exact KKT unknowns: their tolerance must
be stated explicitly in the validation.

An iterative alternative exists for frictionless contact: the
displacement-force splitting with an accelerated dual update solves only
the standard stiffness system and reuses its factorization, the contact
forces being carried by the dual update rather than by exposed rows
(Koliesnikova & Ramière, *Parameter-unbounded convergence of Crossed-Secant
accelerated Uzawa and penalty-splitted algorithms for frictionless contact*,
Computers & Mathematics with Applications 223, 2026, 165-190). It is
not implemented here: the exact routes above are the acceptance routes, and
the direction is tracked as `issue #594 <https://github.com/thelfer/mfem-mgis/issues/594>`__.

Coulomb friction: the augmented Lagrangian law
==============================================

For each active node :math:`i`, with :math:`P_i \ge 0` the normal contact
force, :math:`\mu` the friction coefficient and
:math:`\rho_{\bar{t}}` the augmentation parameter, chosen by the resolution:

- the slip is the tangential component, with respect to the contact normal,
  of the displacement since the beginning of the time step, relative to the
  rigid body: :math:`\mathbf{s}_i = P^{\tau} (\mathbf{u}_i -
  \mathbf{u}_{\mathrm{ref},i} - \Delta \mathbf{b}_i)`,
  :math:`P^{\tau} = \mathbf{I} - \mathbf{n}_{r,i} \otimes
  \mathbf{n}_{r,i}`; :math:`\mathbf{u}_{\mathrm{ref},i}` is the
  displacement at the beginning of the time step
  (``initializeFrictionState``) and :math:`\Delta \mathbf{b}_i` the
  displacement, during the time step, of the material point of the rigid body
  located at the node. The velocity of the body is integrated backward from the
  end of the time step (fourth order Runge-Kutta scheme), so a node which sticks
  follows a body which turns. It vanishes if the body has no ``Motion``: the
  motion of a body described by an implicit surface which depends on the time is
  not known, and is ignored by the friction;
- the friction semi-multiplier :math:`\boldsymbol{\Lambda}_i` (tangential,
  lagged across the internal solves) is the direction of the friction force. The
  augmented tangential semi-multiplier is :math:`\mathbf{h}_i =
  \boldsymbol{\Lambda}_i + \rho_{\bar{t}} \mathbf{s}_i`. The part of
  :math:`\mathbf{s}_i` opposite to :math:`\boldsymbol{\Lambda}_i` is
  discarded in this sum, so that the direction does not jump during an internal
  solve. It vanishes at the solution;
- the status, stick or slip, is frozen during the internal solves. After each
  of them, a sticking node slips if its tangential force exceeds
  :math:`\mu P_i` by more than the tolerance on the residual. A slipping node
  sticks if it moves backward: :math:`\mathbf{s}_i \cdot
  \boldsymbol{\Lambda}_i < 0`, beyond the tolerance on the displacements. Each
  change drives another active-set iteration. A node which enters the contact
  sticks, unless it has already left the contact during the same resolution. A
  node whose slip is imposed by the Dirichlet boundary conditions slips. The
  statuses are kept from a time step to the next one;
- the direction of a slipping node is updated by
  :math:`\boldsymbol{\Lambda}_i \leftarrow \mathbf{h}_i /
  \|\mathbf{h}_i\|`. It converges to the direction of the slip with the ratio
  :math:`1 / (1 + \rho_{\bar{t}} \|\mathbf{s}_i\|)`. The augmentation
  parameter of the node is :math:`\rho_{\bar{t}} = k K_i / (2 \mu P_i)`, where
  :math:`K_i` is its stiffness, i.e. the largest diagonal term of the tangent
  matrix of the structure among its degrees of freedom, and :math:`P_i` the
  normal force given by the last internal solve. With :math:`k = 1`, the
  stiffness :math:`\mu P_i \rho_{\bar{t}} / \|\mathbf{h}_i\|` added by the
  friction is at most half of the one of the structure, so that the Newton
  iteration does not cycle, whatever the size of the slips. Neither the
  convergence nor the accuracy depends on the units. The factor :math:`k` is
  equal to one after each change of a status or of the active set, and to
  :math:`0.1 / e` once the largest difference :math:`e` between
  :math:`\boldsymbol{\Lambda}_i` and the direction of the slip is smaller
  than 0.1. An error :math:`e` on the direction changes the force by
  :math:`K_i \|\mathbf{s}_i\| e / 2` at the next iteration: a wrong direction
  is only accepted if the force :math:`K_i \|\mathbf{s}_i\|` is smaller than
  the tolerance on the residual. When a load is held, the slips which balance
  the error of the previous time step are thus not significant: the tolerance on
  the friction forces is not smaller than the one of the previous resolution,
  within the relative tolerance multiplied by the internal forces.
  The directions are frozen during the first internal solve, the
  slip being unknown. At the fixed point, the Coulomb law

  .. math::

     \|\mathbf{T}_i\| \le \mu P_i, \quad \|\mathbf{T}_i\| < \mu P_i
     \Rightarrow \mathbf{s}_i = 0, \quad \|\mathbf{T}_i\| = \mu P_i
     \Rightarrow \exists\, \gamma \ge 0, \;
     \mathbf{s}_i = -\gamma\, \mathbf{T}_i

  is exact. The force of a sticking node is read from the tangential
  multipliers of the coupled system, not lagged.

The friction force of a slipping node is the saturated load
:math:`\mu P_i\, \boldsymbol{\tau}_i` with :math:`\boldsymbol{\tau}_i =
\mathbf{h}_i / \|\mathbf{h}_i\|`, the direction evaluated LIVE at the
current estimate of the unknowns, as in the production mode of the
reference algorithm. The consistent tangent added to the :math:`(1,1)`
block by a slipping node (variant 5) is

.. math::

   \mu P_i\, \rho_{\bar{t}}\,
   \frac{P^{\tau} - \boldsymbol{\tau}_i \otimes
   \boldsymbol{\tau}_i}{\|\mathbf{h}_i\|}

which is positive semi-definite at the solution. It vanishes along the part of
the slip which is discarded in :math:`\mathbf{h}_i`, and is then not
symmetric. A sticking node adds nothing to this block:
its friction force is carried by its tangential rows, see below. The rotation of the tangent plane with the
displacement is neglected, as in the reference algorithm. In two space
dimensions the slip tangent vanishes identically:
the tangent plane is spanned by :math:`\boldsymbol{\tau}_i`.

The coupling :math:`J_u^f` (variant 5)
--------------------------------------

A slipping node carries the load :math:`\mu P_i \boldsymbol{\tau}_i`, where
:math:`P_i` is the normal multiplier of its exposed row: the u-rows of the
coupled system must see the dependence of the load on the multiplier, else
the inner Newton iteration converges only linearly at the friction front —
in 2D there is then no friction linearization left at all, the iteration
degenerates to the augmented Lagrangian fixed point. This dependence is
:math:`J_u^f` of the variant-5 linearization: for each slipping node, the
entries :math:`\mu
\boldsymbol{\tau}_i` in the row of its normal multiplier, lifted to the
primary space and scaled by the row scale. It is carried by the coupled
system of the ``LagrangeMultipliers`` route (sequential and parallel
assemblies); the ``Elimination`` route has no multiplier unknown, hence no such
block. Being
(1,2)-only — the law rows do not depend on the friction load — it makes
the coupled KKT system unsymmetric, exactly as in the reference
algorithm, whose element matrix is written unsymmetric when the friction
is resolved by the generalized Newton or when a penalty formulation is
used. With this coupling the internal solves converge quadratically, the
statuses being frozen, whereas they converge linearly with the
``Elimination`` route.

Monolithic friction: rows and loads
-----------------------------------

Under the Lagrange multipliers route, the friction of each active node is
resolved monolithically, per its status:

- a sticking node exposes its :math:`\mathrm{dim} - 1` tangential rows
  :math:`\mathbf{t}_k \cdot \mathbf{u} = \mathbf{t}_k \cdot
  (\mathbf{u}_{\mathrm{ref}} + \Delta \mathbf{b})`, i.e. the node follows
  the rigid body, for an orthonormal tangent basis
  :math:`\mathbf{t}_k` of the contact plane (deterministic Gram-Schmidt
  from the contact normal; the choice of the basis is ours, the physics
  does not depend on it, the reference algorithm deriving it from the
  master surface parametrization which the rigid body outer surface does
  not provide).
  The multipliers of these rows are the tangential constraint forces: the
  monolithic stick friction force of R5.03.52, the f-row in the sticking
  phase (:math:`J_{ff} = 0` in stick: the force is carried by the
  equilibrium). The status and :math:`\boldsymbol{\Lambda} = \mathbf{T}_i /
  (\mu P_i)` are then deduced from these multipliers;
- a slipping node exposes no tangential row: its friction force is the
  saturated load :math:`\mu P_i \boldsymbol{\tau}_i` added to the residual,
  with the live direction and the slip tangent above, and the coupling
  :math:`J_u^f`.

The exposed rows are laid out per node: the normal row of the node, then
its tangential rows, contiguous; the elimination pivoting handles the
2-row (2D) / 3-row (3D) blocks natively under the Elimination route.

The essential degrees of freedom touched by the contact are withheld: a
candidate row whose acting columns are all essential is not exposed (it is
wholly determined by the Dirichlet boundary conditions, which the
enforcement rejects for multiplier rows). The tangential rows of a node are
withheld one by one: a node of a symmetry plane still sticks in the other
tangential direction. The friction force along a withheld direction is a part
of the reaction of the boundary condition, stripped from the residual at the
essential degrees of freedom: it is not known, and the status only depends on
the other direction, unless the displacement imposed along the withheld
direction makes the node slip. A row
partially acting on the essential degrees of freedom hits the enforcement
guard: documented limitation.

The orchestration of the resolution mirrors the per-Newton-iteration
orchestration of the reference algorithm: the
active-set loop of the constrained Newton solver iterates

1. an internal Newton solve of the coupled (or reduced) system, the
   statuses and the friction state being frozen;
2. the friction state update ``RigidBodyUnilateralContact::updateFrictionState``:
   the statuses and the directions, from the forces of this solve. It comes
   first, as the next step changes the rows these forces belong to;
3. the contact membership updates ``releaseTensileRows`` /
   ``updateActiveSet``, which rebuild the exposed rows;
4. the stability test: the loop stops when the membership and the friction
   forces stop moving, within the tolerance on the residual.

All the penetrating nodes are added to the active set and all the tensile ones
are released at each iteration, which is fast but may come back to an active set
which has already been solved, with the same stick/slip statuses. From this
moment on, a single node, the one which
violates the laws of the contact the most, is added or released at each
iteration until the end of the resolution, as in the reference document R5.03.50
of Code_Aster (section 5.2.3).

The same rule applies to the stick/slip statuses. All the ones which violate the
Coulomb law are changed at each iteration, and this may also cycle while the
nodes in contact do not change: under a flat punch, the nodes around the point
where the slip reverses may stick and slip together. As soon as a set of
statuses comes back, a single status, the one which violates the Coulomb law the
most, is changed at each iteration until the end of the resolution.

The first iteration starts from the active set and the friction state of the
previous time step. If the active set is empty, for instance when a problem
starts from the solution of another one, it is initialized with the nodes which
touch the body, even at rest: a structure which lies on the body and is loaded
by forces is held by the contact only, and its stiffness matrix would be singular
without these nodes. The rows are evaluated at the position of the nodes at the
beginning of the time step, for the first internal solve and for the prediction.

The fixed-point acceleration of the outer iteration (UAnderson by default,
``Acceleration`` parameter of the Coulomb model) accelerates the sequence
of the directions of the slipping nodes, as long as no status changes. An
extrapolated direction is normalized. It is discarded if its angle with the
direction of the last internal solve exceeds 26 degrees: a direction far from
the slip would else be accepted, since the loop stops when the friction forces
stop moving. The acceleration then has no effect on the solution, within this
tolerance.

The friction force seen by the user is
``RigidBodyUnilateralContact::computeContactReaction``: the sum,
over the contacted nodes, of the normal row multipliers, the tangential
row multipliers of the sticking nodes and the saturated friction loads of
the slipping nodes at the live slip direction. The sign convention: the
terms accumulated from the rows and the friction loads are the forces
conjugate to the residual of the coupled system, and the physical reaction
of the rigid body on the structure is their opposite.

What is not reproduced from Code_Aster
--------------------------------------

For transparency, the parts of the R5.03.52 algorithm which are not
reproduced, and why:

- the stabilized residual forms: the contact c-row residual
  :math:`-(1/\rho_n)(\lambda_n - S_u g_n)` and the friction f-row residual
  are replaced by the exact active-set rows and the exact multipliers
  (Lagrange multipliers route). The friction row of the reference
  algorithm evaluates both branches as
  :math:`(\mu\hat\lambda/\rho_{\bar{t}})(\Lambda -
  \mathbf{h}_\tau)`, which does not vanish at the slip solution; the
  reference tolerates it with loose convergence criteria. The reproduction
  uses the mathematically consistent form, which vanishes exactly at the
  Coulomb solution in all three phases: reliability first;
- the chatter-treatment layer: the detections (grazing
  contact, stick/slip band, slip reversal) and the treatments (status
  freezing, matrix blending with an effective coefficient, the adaptation
  of :math:`\rho_{\bar{t}}` by factors of two within a band with zone
  propagation, the penalty fallback past the iteration limit). The
  acceptance cases of this reproduction pass without this layer;
- the alternative friction-resolution variants of the reference algorithm
  (the fixed-point and point-fixed variants): this reproduction is the
  Newton variant of the friction (variant-5 coupling) with the geometry
  refreshed per Newton iteration under the finite strain hypothesis; the
  threshold :math:`\lambda_s` loop of the Tresca fixed point is not
  reproduced;
- the penalty formulations (fallback and initialization): not reproduced,
  the exact rows replacing the penalty contact.

History of the pitfalls
=======================

The design above is the result of the failure modes documented during the
development (`issues #547 <https://github.com/thelfer/mfem-mgis/issues/547>`__, `#549 <https://github.com/thelfer/mfem-mgis/issues/549>`__, `#552 <https://github.com/thelfer/mfem-mgis/issues/552>`__,
`#556 <https://github.com/thelfer/mfem-mgis/issues/556>`__ and `#558 <https://github.com/thelfer/mfem-mgis/issues/558>`__):

- the lagged friction force of the ``FrictionForce`` mechanism settles into
  a period-2 oscillation on the 3D Cast3M benchmark, failing at the
  first-contact step where the normal force and the slip vanish together
  and the stick/slip bound test is numerically indeterminate. Cured by
  the exact bound from the multipliers and the live direction with the
  consistent slip tangent;
- the shear-phase stick/slip front of the nested augmented Lagrangian
  "locks into a period-2 which is robust to every penalty and tangent
  lever tested". Cured by the monolithic KKT system with the exact
  multipliers and the :math:`J_u^f` coupling;
- the semismooth Newton method of PR #550 (complementarity recast with the
  projection or Fischer-Burmeister, generalized Jacobian) branches and
  chatters: the statuses are not stable production material. Cured by
  freezing the statuses during the internal solve and deciding them at the
  active-set iterations, as in the reference algorithm;
- the parallel coupled system used to deadlock: the rank-local decision to
  reduce the friction tangent branched around the Hypre collectives. The
  decision is now OR-reduced over the processes, following the global
  branching pattern of PR #561 (``isTrueOnAnyProcess``);
- the tolerance sensitivity: the nested augmented Lagrangian of PR #558
  required the 1e-10 Newton tolerance. The monolithic fixed point is
  strongly attracting: 1e-5 for the Lagrange multipliers route (physical
  checks at 1e-6/1e-7), 1e-8 for the Elimination route (the
  back-computation error is proportional to the tolerance).

Verification anchors
====================

- ``RigidBodyCoulombFrictionTest``: the contact and the friction laws are
  checked at each node of the contact boundary, in 2D and 3D: deep shear
  load case sitting exactly at the Coulomb saturation bound, slip and
  restick, turning rigid plane (:math:`\mu = 0` and 0.3), 3D
  slip-direction change, Dirichlet boundary touching the contact. The
  reference forces are given by an independent non-linear Gauss-Seidel
  solver on the condensed problem (`issue #547 <https://github.com/thelfer/mfem-mgis/issues/547>`__);
- ``Cast3MCoulomb3DTest``: the Cast3M test case ``Coulomb3D`` (17x17x17
  grid, pressed then sheared): the reactions recorded from Cast3M with
  ``castem24`` (:math:`F_X = -10.5788`, :math:`F_Y = -2.2881\times10^{-4}`,
  :math:`F_Z = 53.0177`) are recovered within 0.4-0.6%, identically in the
  four configurations (Lagrange multipliers and Elimination routes,
  sequential and parallel). An independent resolution of the same discrete
  problem gives the same digits as this library, :math:`F_X = -10.5383` and
  :math:`F_Z = 52.6979`. The results change by less than 0.2% between 4 and
  128 time steps: the difference with Cast3M (0.4% and 0.6%) is not a time
  discretization error, and its cause is not known;
- the relational battery of PR #558 (``RigidBodyFrictionTest``: slip
  bounds, inversion ratios, saturation slopes) is the subject of `issue #586 <https://github.com/thelfer/mfem-mgis/issues/586>`__.

Domain of definition and robustness at deep indentation
=======================================================

The contact is validated for indentation depths small compared to the indenter
radius (the Hertz regime) and for the moderate-indentation friction cases. At
deeper indentation, the elastic boundary wraps around the indenter and the
rotation of the contact normals matters. The two routes then differ:

- with the ``LagrangeMultipliers`` strategy, the rows are linearized again at
  each Newton iteration and the curvature term given above is assembled in the
  coupled system: the resolution converges quadratically;
- with the ``Elimination`` strategy, the rows are frozen during an internal
  solve. The curvature term given above makes the active-set iterations
  converge quadratically once the active set is settled. The first estimate of
  each step is poorer: the displacement of the body is imposed at once to the
  nodes of the active set, without the rest of the structure. It is improved by
  a prediction of the unknowns, but the resolution may fail for larger steps
  than with Lagrange multipliers.

The ``LagrangeMultipliers`` strategy is thus advised for the deep indentations.
In addition, a node which meets an inner corner of a concave mesh-based body has
no equilibrium with the normal of one of its two facets: such a body must be
smoothed, with its ``SmoothingAngle`` parameter.

A Newton correction which increases the residual is accepted as computed. The
monotone line search which prevents this is tracked as `issue #596
<https://github.com/thelfer/mfem-mgis/issues/596>`__.

Interior point resolution of the Coulomb friction law
=====================================================

The augmented Lagrangian law above is the default and the acceptance route
of the reproduction. An alternative resolution of the same Coulomb law is
selected by the `Method` parameter of the `Coulomb` friction model,
`InteriorPoint` (issue #599): the friction forces are resolved by a
barrier method, the normal forces being frozen during each resolution.
The method of :cite:`acary_solving_contact_2026`, which resolves the
contact and the friction together and whose reference implementation is
the one of the Siconos friction-contact solvers
:cite:`siconos_anm_reference`, is selected by the `InteriorPointContact`
value described below. The formulation of this library, the algorithm and
the implementation invariants are fixed in ``ipm-soccp-spec.md`` (section
9) at the root of the repository; the method driver is validated standalone
by ``study-ipm-prototype.py`` (the full cone SOCCP, the Mehrotra
predictor-corrector of the paper: 13/13 tests) and
``study-ipm-scope1-prototype.py`` (the friction-only resolution: 10/10
tests), and the wiring invariants are recorded in the specification,
section 9.6.

With the contact statuses frozen (the normal rows exact, the normal forces
read from the multipliers), the resolution at the Newton level is the
complementarity problem in the rescaled variables of the paper (the
:math:`P_mu` change of variables, the self-dual Lorentz cones): the
reaction :math:`r_i = (P_i, T_i / mu)` of each active node in the Coulomb
cone :math:`|T_i| <= mu P_i`, the modified kinematic vector
:math:`w_i = (g_i + mu |sigma_i|, mu sigma_i)` in the dual cone, and the
Jordan complementarity :math:`w_i ∘ r_i = 0`, coupled to the equilibrium
:math:`A du + sum_i T_i = r_0` and to the kinematics
:math:`sigma_i = sigma_i^k + S_i du` (the slip since the beginning of the
time step, with its de Saxcé term). The three contact states emerge
continuously from the path (:math:`r_i = 0`: take-off;
:math:`w_i = 0`: sticking; :math:`r_i` on the cone boundary with
:math:`sigma_i` opposite: sliding): no stick/slip status is ever decided
combinatorially, and no augmentation parameter appears.

Because the normal rows are exact, the tangential object lives on the
ball section :math:`|T_i| <= c_i = mu P_i` of the cone, and the resolution
is the log-barrier homotopy of the specification, section 9.2: at each
step of the schedule :math:`mu_b <- kappa mu_b`, started at
:math:`mu_b^0` anchored on the scales of the problem and stopped at the
path limit, the coupled system

:math:`A du + sum_i T_i = r_0`, :math:`sigma_i + mu_b g(T_i) = 0`,
:math:`g(T) = 2 T / (c^2 - |T|^2)`

is solved by Newton on the extended system, in which the friction forces
are unknowns following the multiplier rows: the slip rows, the loads and
the barrier Hessian (symmetric positive definite at the interior of the
balls) extend the coupled KKT system of the Lagrange multipliers route.
The friction corrections are applied with the fraction-to-the-boundary
rule of the balls, and the cone radii are refreshed from the normal forces
at the active-set iterations, with the re-interiorization of the live
friction state. The barrier schedule drives the active-set iterations:
the first internal solve is frictionless and provides the normal forces,
then the path descends to the limit, the states emerging from it.

The resolution requires the ``LagrangeMultipliers`` strategy (the
elimination strategy is rejected with an explicit message: the extended
system is indefinite, the barrier Hessian block) and is available in the
sequential and in the parallel computations: the friction unknowns follow
the multiplier rows of each process in the interleaved ordering of the
parallel coupled system, and the barrier schedule is driven in lockstep.
In parallel computations the coupled system is factorized by MUMPS: the
iterative solver stagnates on the indefinite system
(`issue #610 <https://github.com/thelfer/mfem-mgis/issues/610>`__). The augmented Lagrangian
law remains the default: the two resolutions are complementary, the
interior point path being the alternative at the tight tolerances and at
the marginal stick/slip front states, where the fixed point of the
augmented Lagrangian iteration is tolerance-limited (the history of the
pitfalls above).

Validation: ``RigidBodyCoulombFrictionTest`` runs the deep shear case
(:math:`mu = 0.3`) and the slip-then-stick case (:math:`mu = 0.05`) in
this resolution, against the same non-linear Gauss-Seidel reference forces
as the augmented Lagrangian route; ``Cast3MCoulomb3DTestIPM`` reproduces
the Cast3M ``Coulomb3D`` benchmark (17x17x17 grid, pressed then sheared)
in this resolution, the reactions being checked against the Cast3M
reference values. The schedule parameters are tuned by the optional
`InteriorPointTolerance`, `InteriorPointTheta`, `InteriorPointKappa`,
`InteriorPointFloor`, `InteriorPointMargin` and
`InteriorPointBarrierStiffness` keys of the model dictionary.

Full contact-friction resolution (scope 2)
------------------------------------------

The `InteriorPointContact` value of the `Method` parameter resolves the full
contact-friction problem by the same interior point machinery, the contact
membership itself emerging from the path: the normal Signorini
complementarity is a variable of the system, and no row of the constraint is
exposed to the enforcement. At each Newton iterate of the constrained Newton
solver, the linearized contact-friction problem is the reduced second-order
cone complementarity problem of the specification (section 3.4):

:math:`W rt + q + E s = wt`, :math:`s = ell(wt)`, :math:`wt circ rt = tau e`,

with :math:`W = B_t A^{-1} B_t^T` the Schur complement of the contact rows
(the rescaled row matrix :math:`B_t`: the normal rows carry the unit contact
normal reversed, the tangent rows scaled by :math:`mu`) and the gap-driven
kinematic term :math:`w_t` the construction of RR-7727 (Acary & Cadoux, the
modified incremental gap): the normal block the gap at the current estimate,
the tangential block :math:`mu` times the slip at the current estimate, the
previous gap projected on the tangent plane being the stick reference of the
slip. The Mehrotra predictor-corrector of the paper runs to an inner
tolerance at the iterate, the Newton correction being the displacement
correction of the SOCCP and the contact action entering the residual as the
resolved loads; the outer Newton loop re-linearizes the materials and the
geometry and re-runs the path following. The contact states emerge
continuously from the path, as in the friction-only resolution above.

The resolution is available in the sequential and in the parallel
computations, on the ``LagrangeMultipliers`` route (the elimination
strategy is rejected). The default is the extended sparse coupled system
of the paper :cite:`acary_solving_contact_2026`: the structural tangent
and the contact rows keep their sparsity, and the coupled system is
factorized once per Mehrotra iteration, shared by the affine and the
corrector steps; in parallel computations the state and the contact rows
are processor-local, assembled in the interleaved ordering (the degrees
of freedom, the multiplier rows and the friction unknowns contiguous per
process, no tie matrix), and the coupled system is factorized by MUMPS
(the iterative solver stagnates on the indefinite system). The reduced
dense Schur route -- the structural degrees of freedom condensed out,
the structural tangent factorized once per resolution and reused for the
:math:`nd` right-hand sides of the condensation -- is the validation
route: reachable through the resolution API only
(:cxx:`InteriorPointContactResolution::solve` with ``Route::reduced``), in
sequential computations.

The contact constraint must be the only constraint enforced by Lagrange
multipliers, and the constraints enforced by elimination must not act on a
node which may come into contact: these cases are rejected with an
explicit message. The degrees of freedom whose displacement is imposed do
not appear in the contact rows, and a node whose normal displacement is
wholly imposed is withheld: its contact force is the boundary reaction.

The convergence criteria of the Newton iterations only check the balance
of the forces, which does not imply the laws of contact if the rigid body
moves or if its surface is curved. The Newton iterations are thus
resumed as long as a node penetrates the body, or as long as the gap and
the slip of a loaded node differ from the ones of the last linearized
problem. The tolerance is :math:`10^{-8}` times the largest contact force
divided by the stiffness of the contact nodes: the displacements may be much
larger than the deformations, if the body slides over a long distance. It is
not smaller than :math:`10^{-12}` times the largest displacement, which
bounds the precision if the deformations are smaller than :math:`10^{-4}`
times the displacements.

The prediction of the displacements is not available with this method, and is
skipped: the contact, which exposes no row, would be ignored.

The starting point of the paper and the tolerance are absolute, and the
stopping test compares forces, lengths and products of both. The
linearized problem is therefore solved in a dimensionless form
(:cxx:`InteriorPointContactScaling`):

- the characteristic stiffness :math:`k` is the largest diagonal term of the
  structural tangent on the degrees of freedom of the contact nodes. The
  equations of the degrees of freedom which are stiffer are divided by their
  own stiffness;
- the characteristic length is the largest of the penetrations, of the
  slips, of the tenth of the gaps and of the residual divided by the
  stiffness.

The products of the reactions and of the gaps or slips are compared to the
square of the displacements which balance the residual, and not to the square of
the characteristic length: the contact forces may be small with respect to the
product of the stiffness and of the gaps. If these displacements are smaller
than the characteristic length by a factor of more than :math:`10^4`, their
square would be below the round-off errors: it is replaced by their product with
:math:`10^{-4}` times the characteristic length.

This choice also matters for the robustness. The structural tangent is
computed without the contact: it may be singular, if the structure is only
held by the contact, or not positive definite, if the structure is
compressed. The iterations then reach the solution if the barrier is at
least as stiff as the structure at the starting point, which is the case of
the dimensionless one. No starting point suits every problem of this kind:
if the iterations fail, they start again from five other points, which are
multiples of the first one (from 0.1 to 100), with the same friction forces or
with the opposite ones.

After each step, the auxiliary variables :math:`s` are set to the norms of
the tangential parts of :math:`wt`, which their linearization
underestimates, and the normal parts of :math:`wt` are increased as much.
This leaves the kinematic equations satisfied, and avoids that a slip which
rotates or changes sign blocks the following steps at the boundary of the
cone.

Validation: ``RigidBodyUnilateralContactInteriorPointContactTest`` (a block
pressed and sheared on a rigid plane) against the augmented Lagrangian
reference of the same problem, and ``InteriorPointContactResolutionTest``
and ``InteriorPointContactTest`` (the mapping back and the driver, on the
manufactured states). At the finite-element scale:
``Cast3MCoulomb3DTestIPMContact`` and its two-process variant
``Cast3MCoulomb3DTestIPMContactP`` (the Cast3M ``Coulomb3D`` benchmark in
this resolution, the reactions checked against the Cast3M reference
values), and the SSNP157 roller-on-belt benchmark on two meshes
(``SSNP157RollerOnRubberTestIPMContact``, its two-process variant
``SSNP157RollerOnRubberTestIPMContactP`` and
``SSNP157RollerOnRubberTestFineIPMContact``). The rubber belt is compressed,
then only held by the contact and by the friction during the rolling stage.
``InteriorPointContactComparisonTest`` compares this resolution to the
augmented Lagrangian law for several units, bodies and boundary conditions.

Path following, restarts and the endgame
----------------------------------------

If the Mehrotra iteration fails from all its starting points, the
resolution hands the problem over to the continuation by the asymptotic
numerical method of :cite:`acary_solving_contact_2026`
(Algorithm 3), ported mechanism by mechanism from the Siconos reference
:cite:`siconos_anm_reference` (``gfc3d_ipm_anm.c``):

- *the series*: the central path is represented around the current
  expansion point by its Taylor series in the path parameter :math:`a`,
  at the order :math:`N = 25` of the paper (with smaller series the
  accuracy is insufficient). The first-order term comes from the scaling
  :math:`tau_1^2 + |x_1|^2 = kappa^2`, the higher orders from the shifted
  bilinear system (equations (48) and (51)-(55) of the paper), the
  coefficients being consistently rescaled when they leave the safe
  range;
- *the Pade step extension*: the :math:`[N-1/N-1]` rational approximant
  of the series extends the step beyond the polynomial radius -- the
  mechanism that keeps the continuation following the path where the
  series diverges at a small radius (the Siconos ``anm_pade_*`` stage).
  The safeguard accepts the extension only when the Pade point is
  feasible and its residual is not much larger than the polynomial
  point's, the step length being brought back towards one otherwise;
- *the first root of the barrier series*: when the barrier becomes
  negative or the state leaves the cones, the solution of the problem is
  the first root of :math:`tau(a)`: the step is sampled, the first sign
  change bisected then polished by a few Newton steps (the Siconos
  ``anm_find_root``);
- *the roll-back management*: a history ring of the visited points (the
  Siconos stack); the periodic roll-back (every ten steps while the
  residual is above the near threshold, then every fifty), the monotony
  roll-back (the first change of monotony of the barrier) and the
  infeasibility roll-back; a history point is accepted only when its
  fixed-tau refinement onto the central path succeeds, and the path
  direction in force at the point is restored. A confirmed turning point
  of the barrier reverses the direction instead of rolling back;
- *the progress management*: the replayed-cycle window, the stuck
  counter, the stopping criteria (the radius collapsed, the barrier
  turned back well above its smallest positive value, the maximum
  barrier exceeded) and the hard stop: a relative change of the state
  below the round-off level ends the continuation at once (the paper's
  Algorithm 3, the Siconos flag 7).

The continuation parameters are aligned with both references (the
expansion order, the series and refinement tolerances at :math:`10^{-16}`
split from the success tolerance, the refinement capped at ten Newton
iterations, the Pade tolerance at the Siconos default).

*The restarts*: the remedy the paper prescribes for a trajectory which
does not pass through zero barrier -- the degenerate configurations --
is to retry the continuation from another strictly feasible starting
point. The resolution loops over three starts: the standard dimensionless
point, the Siconos opposite-sign tangential point and a rescaled point at
the Siconos starting scale; the first attempt reaching the solution wins.
The starting displacement correction is guarded against the near-singular
structural tangent (the structure held by the contact alone): an
essentially singular solve falls back to the zero correction, a valid
interior point.

*The acceptance*: the state reached by the continuation or by the polish
is accepted if it satisfies the stopping test of the driver, and if the
reactions and the kinematic vectors are in their cones. The equations also
have roots outside of the cones, at which a node pulls the structure or
penetrates the body.

*The endgame*: the globalized Newton polish of the Siconos non-smooth
Newton stage refines the best point of the continuation at the exact
complementarity (:math:`tau = 0`), where the series diverged or the
barrier stalled. It is a damped Newton iteration: when the plain Newton
step yields no residual-decreasing step -- the Jacobian singular or
ill-conditioned at the degenerate contacts -- its diagonal is shifted by
a growing regularization and the step retried; the backtracking line
search only ever accepts residual-decreasing steps, the fraction-to-the
boundary rule keeping the state feasible.

*The best-point acceptance*: when no attempt converges, the fallback
retains the best state reached -- the lowest polish residual at the exact
complementarity -- and reports it with the failure, as the Siconos
reference does (``info = 1``), rather than discarding it.

The continuation and the polish run on the sequential resolution only:
the parallel model of the continuation does not exist yet, and a Mehrotra
stall in a parallel computation is a plain failure. The augmented
Lagrangian law remains the default for the production runs.

See also
========

:ref:`Constraint enforcement <mfem_mgis_theory_constraint_enforcement>`
(the enforcement strategies, the lifting map, the parallel coupled
assembly), the tests documentation
:ref:`Basic tests <mfem_mgis_basic_tests>`.