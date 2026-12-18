.. _mfem_mgis_theory_acceleration_algorithms:

=======================
Acceleration algorithms
=======================

.. contents::
    :depth: 3
    :local:
    :backlinks: none

Introduction
============

Many resolutions of the non linear problem rest on a fixed-point iteration:
the update is run on a lagged quantity, the lagged quantity is refreshed from
the update and the iteration converges when the two agree. The convergence of
such iterations is geometric and can be slow, typically at the marginal front
of a non-smooth problem. An acceleration algorithm extrapolates the sequence
of iterates toward its fixed point, cutting the number of updates.

The acceleration algorithms are implemented in
``MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms``. The interface is
generic: the accelerated quantity is any vector of the iteration state and
the algorithm can be attached to any fixed-point loop. The canonical user
is the outer Uzawa iteration resolving the lagged contact reaction of an
augmented Lagrangian friction resolution method, where the acceleration
halves the number of internal solves of the Coulomb3D benchmark: that
method does not meet the tolerance of the reference test
``RigidBodyCoulombFrictionTest`` and is not implemented yet, it will be
reimplemented on the friction machinery fixed by the issue #548, with the
acceleration attached to its outer iteration (issue #558).
The accelerated iterate is an iteration parameter: it may lie outside the
physical set the plain iterate belongs to (for instance outside the Coulomb
cone for a contact reaction); the projection of the next fixed-point update
brings it back.

The algorithms are ported from the acceleration algorithms of the TFEL
``mtest`` program, with the same names, default parameters and degeneracy
guards.

Notation
========

Let $G$ be the fixed-point map: given the lagged iterate $x_k$ (the value the
update was run with), the update provides the refreshed iterate
$x_k^+ = G(x_k)$. The fixed-point residual is

.. math::

   r_k = x_k^+ - x_k ,

and the differences of the refreshed iterates and of the residuals are

.. math::

   \Delta x_k = x_k^+ - x_{k-1}^+ , \qquad
   \Delta r_k = r_k - r_{k-1} ,

with second differences $\Delta^2 x_k = \Delta x_k - \Delta x_{k-1}$ and
$\Delta^2 r_k = \Delta r_k - \Delta r_{k-1}$. The iteration index $k$ is
one-based. The accelerated iterate $x^{\mathrm{acc}}_{k}$ produced at the
update $k$ is the lagged iterate of the update $k+1$.

Two scalar parameters control the degeneracy guards. The update index from
which the acceleration is active is the *trigger* $K$ (the parameter
``AccelerationTrigger``; the acceleration is run for $k \ge K$, and for the
periodic algorithms also on the updates $(k - K)$ modulo the *period*). The
*degeneracy scale* is $\varepsilon_g = 100\, \varepsilon\, \epsilon_{\mathrm{mach}}$,
where $\epsilon_{\mathrm{mach}}$ is the machine epsilon and $\varepsilon$ the
parameter ``AccelerationEpsilon`` (1 by default): a guard of the form
$|v|^2 > \varepsilon_g^2$ skips the acceleration when the quantity it divides
by is at the round-off level.

The algorithms
=============

CrossSecant
-----------

The crossed secant acceleration of Ramière, also known as the dynamic Aitken
relaxation: for $k \ge K$, letting the factor be the least-squares ratio
relating the update of the residuals to the update of the refreshed iterates,

.. math::

   a_k = \frac{\Delta x_k \cdot \Delta r_k}{\Delta r_k \cdot \Delta r_k} ,
   \qquad
   x^{\mathrm{acc}}_{k} = x_k^+ - a_k\, r_k ,

the acceleration being skipped when
$\Delta r_k \cdot \Delta r_k \le \varepsilon_g^2$. Applied to the unprojected
Uzawa scheme it reduces to the Barzilai-Borwein method.

UAnderson
---------

The Anderson acceleration of the Cast3M solver family, with the Gram-Schmidt
weights of the TFEL implementation. The algorithm stores a bounded history of
the refreshed iterates and of the updates of the fixed-point map. Once enough
iterates are stored, the next iterate is a linear combination of the stored
iterates, the weights being chosen so that the norm of the linear combination
of the updates is minimal: a Gram-Schmidt process on the packed covariance
matrix of the updates, with a degeneracy safeguard dropping the negligible
updates. The combination is run every ``AndersonAlternance`` updates
(2 by default) and the plain iterate is propagated in between (the
alternance), which keeps the acceleration robust during the transients. The
number of stored iterates combined is ``AndersonMethodOrder`` (4 by default).
The history is reset at the beginning of each time step.

Steffensen
----------

The Steffensen acceleration is the componentwise Aitken extrapolation: for
$k \ge K$ such that $k - K$ is even, each component of the iterate is replaced
by the Aitken estimate built from the two last differences of that component.
Letting $d_1 = x^+_{k-1,i} - x^+_{k-2,i}$ and
$d_2 = x^+_{k,i} - x^+_{k-1,i}$, the component is extrapolated when
$|d_1|, |d_2| > \varepsilon_g$ and $|1/d_2 - 1/d_1| > \varepsilon_g$:

.. math::

   x^{\mathrm{acc}}_{k,i} = x^+_{k-1,i} +
   \frac{1}{\dfrac{1}{d_2} - \dfrac{1}{d_1}} .

The components whose differences are degenerate keep the plain iterate.

Secant and AlternateSecant
--------------------------

The vector secant acceleration builds the least-squares factor relating the
update of the residuals to the update of the refreshed iterates and applies it
to the update of the iterates: for $k \ge K$,

.. math::

   a_k = \frac{r_k \cdot \Delta r_k}{\Delta r_k \cdot \Delta r_k} ,
   \qquad
   x^{\mathrm{acc}}_{k} = x_k^+ - a_k\, \Delta x_k ,

the acceleration being skipped when
$\Delta r_k \cdot \Delta r_k \le \varepsilon_g$ (the guard of the secant
acceleration is not squared, following the source implementation). The
alternate secant acceleration of the Cast3M solver family uses the same
factor and the same update, with the squared guard
$\Delta r_k \cdot \Delta r_k \le \varepsilon_g^2$.

.. note::

   In the ``mtest`` program the two algorithms differ: the secant acceleration
   builds its residual history from the true residual of the non linear solve
   whereas the alternate secant acceleration builds it from the fixed-point
   increment. Under the unified fixed-point residual of the generic interface
   the two formulas coincide and the two implementations are equivalent up to
   the guard.

Alternate2Delta
---------------

The two-difference alternate secant acceleration. At the update $k = 2$ the
acceleration is the alternate secant step (the factor
$a_k = (\Delta r_k \cdot r_k)/(\Delta r_k \cdot \Delta r_k)$ applied to
$\Delta x_k$). From the next update, the accelerated iterate is a linear
combination of the two last updates of the refreshed iterates,

.. math::

   x^{\mathrm{acc}}_{k} = x_k^+ - l_1\, \Delta x_k - l_2\, \Delta x_{k-1} ,

the coefficients cancelling the current residual on the two last residual
differences: $(l_1, l_2)$ solves the two-dimensional least-squares system

.. math::

   \begin{bmatrix}
   \Delta r_k \cdot \Delta r_k & \Delta r_k \cdot \Delta r_{k-1} \\
   \Delta r_{k-1} \cdot \Delta r_k & \Delta r_{k-1} \cdot \Delta r_{k-1}
   \end{bmatrix}
   \begin{bmatrix} l_1 \\ l_2 \end{bmatrix} =
   \begin{bmatrix} \Delta r_k \cdot r_k \\ \Delta r_{k-1} \cdot r_k \end{bmatrix} .

The fit is run when the two residual differences are not nearly collinear,
$(\Delta r_k \cdot \Delta r_{k-1})^2 < 0.99\, |\Delta r_k|^2\, |\Delta r_{k-1}|^2$;
otherwise the alternate secant step is run.

AlternateDelta2
---------------

The second-difference alternate acceleration. At the update $k = 2$ the
acceleration is the alternate secant step. From the next update, the
accelerated iterate is the current iterate minus a factor times the second
difference of the refreshed iterates, the factor projecting the current
residual on the second difference of the residuals:

.. math::

   a_k = \frac{\Delta^2 r_k \cdot r_k}{\Delta^2 r_k \cdot \Delta^2 r_k} ,
   \qquad
   x^{\mathrm{acc}}_{k} = x_k^+ - a_k\, \Delta^2 x_k ,

the acceleration being skipped when
$\Delta^2 r_k \cdot \Delta^2 r_k \le \varepsilon_g^2$. It cancels the leading
quadratic error mode of the iteration.

CrossedDelta2
-------------

The crossed second-difference acceleration. At the update $k = 2$ the
acceleration is the crossed secant step: the factor
$a_k = (\Delta x_k \cdot \Delta r_k)/(\Delta r_k \cdot \Delta r_k)$ is applied
to the current residual $r_k$. From the next update, the same crossed factor
is built on the second difference of the residuals and applied to the first
residual difference:

.. math::

   a_k = \frac{\Delta x_k \cdot \Delta^2 r_k}{\Delta^2 r_k \cdot \Delta^2 r_k} ,
   \qquad
   x^{\mathrm{acc}}_{k} = x_k^+ - a_k\, \Delta r_k ,

the acceleration being skipped when
$\Delta^2 r_k \cdot \Delta^2 r_k \le \varepsilon_g^2$.

Crossed2Delta
-------------

The crossed two-difference acceleration. At the update $k = 2$ the
acceleration is the crossed secant step. From the next update, the accelerated
iterate is the current iterate minus a linear combination of the two last
residuals,

.. math::

   x^{\mathrm{acc}}_{k} = x_k^+ - l_1\, r_k - l_2\, r_{k-1} ,

the coefficients matching the update of the refreshed iterates on the two last
residual differences: $(l_1, l_2)$ solves

.. math::

   \begin{bmatrix}
   \Delta r_k \cdot \Delta r_k & \Delta r_k \cdot \Delta r_{k-1} \\
   \Delta r_{k-1} \cdot \Delta r_k & \Delta r_{k-1} \cdot \Delta r_{k-1}
   \end{bmatrix}
   \begin{bmatrix} l_1 \\ l_2 \end{bmatrix} =
   \begin{bmatrix} \Delta r_k \cdot \Delta x_k \\
   \Delta r_{k-1} \cdot \Delta x_k \end{bmatrix} .

The fit is run when the two residual differences are not nearly collinear
(same Cauchy-Schwarz margin as the alternate two-difference acceleration);
otherwise the crossed secant step is run.

IronsTuck
---------

The Irons-Tuck acceleration, the classical extrapolation of the fixed-point
residuals: for $k \ge K$ such that $k - K$ is even,

.. math::

   a_k = \frac{r_k \cdot \Delta r_k}{\Delta r_k \cdot \Delta r_k} ,
   \qquad
   x^{\mathrm{acc}}_{k} = x_k^+ - a_k\, r_k ,

the acceleration being skipped when
$\Delta r_k \cdot \Delta r_k \le \varepsilon_g^2$. Only the residual history
is required, which makes it applicable when the iterates are not stored.

Castem
------

The extrapolation scheme of the Cast3M solver. For $k \ge K$ such that
$k - K$ is a multiple of the period $P$ (``AccelerationPeriod``, 2 by
default), the next iterate is a linear combination of the three last
refreshed iterates,

.. math::

   x^{\mathrm{acc}}_{k} = (1 - c_1 - c_2)\, x^+_{k-2}
   + c_1\, x^+_{k-1} + c_2\, x^+_k ,

the coefficients being such that the combination of the residuals cancels the
projection of the oldest residual on the two residual differences
$r_{k-1} - r_{k-2}$ and $r_k - r_{k-2}$, orthogonalized by a Gram-Schmidt
process. When the two residual differences are nearly collinear, the
combination degenerates to the two last refreshed iterates, with the single
coefficient cancelling the projection of $r_{k-2}$ on the first orthogonalized
difference.

Parameters
==========

The parameters are read from the dictionary of the model owning the
fixed-point iteration; the caller is responsible for validating them. The
per-algorithm minimum of the trigger is enforced by the algorithm.

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Parameter
     - Default
     - Used by
   * - ``AccelerationTrigger``
     - 2 (3 for Steffensen, Secant, AlternateDelta2, CrossedDelta2; 4 for
       Castem)
     - CrossSecant, Steffensen, Secant, AlternateSecant, Alternate2Delta,
       AlternateDelta2, CrossedDelta2, Crossed2Delta, IronsTuck, Castem
   * - ``AccelerationPeriod``
     - 2
     - Castem
   * - ``AccelerationEpsilon``
     - 1
     - all algorithms but UAnderson
   * - ``AndersonMethodOrder``
     - 4
     - UAnderson
   * - ``AndersonAlternance``
     - 2
     - UAnderson

The iteration history is left untouched across the resolution boundaries for
all algorithms but UAnderson, whose history is reset at the beginning of each
resolution: the reaction is warm started across the time steps of the
friction resolution and carries the friction history, so the last residuals of
a resolution are a valid starting point for the next one.