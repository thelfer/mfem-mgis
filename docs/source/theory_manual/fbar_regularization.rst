.. _mfem_mgis_theory_fbar_regularization:

====================
FBar regularization
====================

.. contents::
    :depth: 3
    :local:
    :backlinks: none

The *FBar method* (also written :math:`\bar{F}` method), introduced by
de Souza Neto et al. :cite:`de_souza_neto_design_1996`, cures volumetric
locking in low-order displacement finite elements for large-strain
analysis of nearly incompressible solids. It belongs to the family of
*assumed/mean gradient* methods: the constitutive law is no longer
integrated with the local deformation gradient :math:`\boldsymbol{F}`,
but with a modified gradient :math:`\bar{\boldsymbol{F}}` that preserves
the local distortional response of the element while forcing its
volumetric response to follow the element-averaged volume ratio. This
page describes the algorithm as implemented in MFEM-MGIS; the usage of
this regularization is described in the user guide, see
:ref:`mfem_mgis_fbar_formulations`.

Element-mean ("bar") gradient
=============================

For each element two deformation gradients are built from the same
nodal displacements :math:`\boldsymbol{u}_e` and a prescribed
macroscopic deformation gradient
:math:`\bar{\boldsymbol{F}}_{\mathrm{macro}}` (the identity by default;
it can be set to a non-trivial value for periodic homogenization):

- the **local** gradient at each integration point,

  .. math::

     \boldsymbol{F}(\boldsymbol{x}_{ip})
       = \bar{\boldsymbol{F}}_{\mathrm{macro}}
         + \sum_j \boldsymbol{u}_j \otimes \nabla N_j(\boldsymbol{x}_{ip})

- the **element-mean** gradient, i.e. the volume average over the
  element domain :math:`\Omega_e`,

  .. math::

     \boldsymbol{F}_0
       = \frac{1}{V_e}\int_{\Omega_e} \boldsymbol{F}\,\mathrm{d}V

(In the implementation the mean is evaluated at the element centroid.)
Denote :math:`J = \det\boldsymbol{F}` and
:math:`J_0 = \det\boldsymbol{F}_0`.

Regularized (bar) gradient
==========================

At each integration point the gradient fed to the constitutive law is

.. math::

   \bar{\boldsymbol{F}} = \alpha\,\boldsymbol{F},
   \qquad
   \alpha = \left(\frac{J_0}{J}\right)^{1/n}

where :math:`n` is the dimension of the space in which the volume ratio
is measured (:math:`n = 2` in plane strain, :math:`n = 3` in 3D and in
axisymmetry). Two key properties follow directly:

- :math:`\det\bar{\boldsymbol{F}} = \alpha^{\,n} J = J_0`: the
  **volume ratio is replaced, everywhere in the element, by the
  element-averaged one**;
- with the multiplicative volumetric–deviatoric split
  :math:`\boldsymbol{F} = J^{1/n}\hat{\boldsymbol{F}}`
  (:math:`\det\hat{\boldsymbol{F}} = 1`), one has
  :math:`\bar{\boldsymbol{F}} = J_0^{1/n}\hat{\boldsymbol{F}}`: the
  **deviatoric (distortional) part is preserved exactly**.

The element therefore keeps its local shear behaviour, while its
volumetric stiffening is governed by the mean gradient — which is what
removes pressure locking. The operation is strictly element-wise: the
average involves only the nodes of the element itself.

Constitutive integration and material frame
===========================================

The MFront behaviour is integrated with :math:`\bar{\boldsymbol{F}}` at
each integration point, yielding the thermodynamic forces, the internal
variables and the local tangent operator :math:`K_b`. For
**orthotropic** behaviours, :math:`\bar{\boldsymbol{F}}` and
:math:`K_b` are rotated into the material frame by the rotation matrix
:math:`\boldsymbol{R}` (built from constant material axes or from a
spatial field) before the integration, and the thermodynamic forces are
rotated back to the global frame for the residual assembly. For
**isotropic** behaviours the rotation is the identity.

Consistent linearization
========================

Since :math:`\bar{\boldsymbol{F}}` depends on the nodal displacements
both directly (through :math:`\boldsymbol{F}`) and indirectly (through
:math:`\boldsymbol{F}_0`), the exact tangent splits into two
contributions. Using :math:`\partial J/\partial \boldsymbol{F} =
\operatorname{cof}\boldsymbol{F}` (the cofactor matrix), the derivative
of :math:`\alpha` reads

.. math::

   \frac{\partial\alpha}{\partial \boldsymbol{F}}
     = -\frac{\alpha}{nJ}\,\operatorname{cof}\boldsymbol{F},
   \qquad
   \frac{\partial\alpha}{\partial \boldsymbol{F}_0}
     = \frac{\alpha}{nJ_0}\,\operatorname{cof}\boldsymbol{F}_0

and the derivatives of the bar gradient are

.. math::

   \frac{\partial\bar{\boldsymbol{F}}}{\partial \boldsymbol{F}}
     = \alpha\,\boldsymbol{I}
       + \boldsymbol{F}\otimes\frac{\partial\alpha}{\partial \boldsymbol{F}},
   \qquad
   \frac{\partial\bar{\boldsymbol{F}}}{\partial \boldsymbol{F}_0}
     = \boldsymbol{F}\otimes\frac{\partial\alpha}{\partial \boldsymbol{F}_0}

The element tangent matrix assembles, at each integration point of
weight :math:`w_{ip}`, the two contracted terms

.. math::

   \boldsymbol{K}_e
     = \sum_{ip} w_{ip}\left[
         \nabla N \otimes
         \left(K_b\,\frac{\partial\bar{\boldsymbol{F}}}{\partial \boldsymbol{F}_0}\right)\otimes \nabla N_0
         \;+\;
         \nabla N \otimes
         \left(K_b\,\frac{\partial\bar{\boldsymbol{F}}}{\partial \boldsymbol{F}}\right)\otimes \nabla N
       \right]

where :math:`\nabla N_0` are the shape-function gradients at the
centroid (the dependence of :math:`\boldsymbol{F}_0` on the
displacements) and :math:`K_b` is the local tangent in the frame in
which the behaviour was integrated. Contrary to the standard
integrators, the Jacobian therefore **depends on the current solution**
through the mean-gradient term.

Plane-strain variant
====================

In plane strain (:math:`n = 2`), the out-of-plane component is held
fixed at :math:`\bar{F}_{33} = 1` rather than being scaled by
:math:`\alpha`, and the corresponding rows and columns of the two
derivative blocks are patched accordingly (the off-diagonal out-of-plane
entries are zeroed and the diagonal entry is set to one). This
correction is empirical and is flagged as such in the source code
(``FBarBehaviourIntegratorCRTPBase.ixx``).

Activation and scope
====================

The FBar regularization is selected through the ``Regularization``
parameter of the :cxx:`Mechanics` behaviour integrator:

.. code-block:: c++

  const auto fbar_parameters = mfem_mgis::dict{
      {"Regularization", mfem_mgis::dict{{"FBar", mfem_mgis::Parameters{}}}}};

It is restricted to finite-strain behaviours, in plane strain, in 3D and
in axisymmetry (never in plane stress), for isotropic and orthotropic
symmetries, and requires MGIS to be built with TFEL support. In
axisymmetry, the volume ratio which is replaced by the element-averaged
one is the full three-dimensional volume ratio: it includes the
circumferential stretch :math:`1 + u_r/r` (:math:`u_r` the radial
displacement), hence the exponent :math:`1/n` is :math:`1/3`.