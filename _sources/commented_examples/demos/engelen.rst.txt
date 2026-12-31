Engelen Nonlocal Elastoplasticity Plate
=======================================

.. contents::

This demo reproduces a test case of Manta :cite:`jamond2022manta`, see this
page for details: https://manta-project.gitlab.io/manta/demos/frontend_examples/damage_and_fracture/engelen/engelen.html. It is installed in
``share/mfem-mgis/test-suite/demos/engelen`` when the library is built with the
python bindings (``-Denable-python-bindings=ON``).

This test is based on the paper of Feld-Payet et al.
:cite:`feld-payet_finite_2011`. The test case considered is a double notched
plate described by a nonlocal implicit gradient-enhanced plastic law inspired
by the work of Engelen et al. :cite:`engelen_nonlocal_2003`.

.. warning::

   In many situations involving large plastic strains, spurious numerical
   artifacts, such as volumetric locking, may degrade the quality of the
   solution when using standard finite elements. The nonlocal regularization
   used here mitigates the mesh dependence of the softening response, but the
   maximum force still depends on the mesh, see the results below.

Description
-----------

Geometry
~~~~~~~~

.. list-table:: Main parameters used in this demo
   :align: center

   * - Length of the square plate :math:`l`
     - :math:`10\,10^{-3}\, \mbox{m}`
   * - Radius of the notches :math:`r`
     - :math:`1.6164\,10^{-3}\, \mbox{m}`
   * - Centre of the first notch
     - :math:`\left(1.25\,10^{-3}, 10^{-3}\right)\, \mbox{m}`
   * - Centre of the second notch
     - :math:`\left(8.75\,10^{-3}, 9\,10^{-3}\right)\, \mbox{m}`
   * - Maximum imposed displacement
     - :math:`7.83\,10^{-5}\, \mbox{m}`

The plate is a :math:`10\,\mbox{mm} \times 10\,\mbox{mm}` square in which two
opposite corners are cut by circular notches of radius :math:`r`, as in the
original test case. The mesh is generated with Gmsh (``mesh.geo``): the element
size is :math:`3.5\,10^{-5}\, \mbox{m}` in the band which joins the two notches,
where the plastic strain localizes, i.e. about 8 elements per regularization
length, and :math:`2\,10^{-4}\, \mbox{m}` far from this band. The material is
named ``plate`` and the boundaries are named ``bottom``, ``top``, ``left`` and
``right``.

.. figure:: img/engelen_mesh.png
   :align: center
   :width: 70%

   Mesh of the double notched plate.

Boundary conditions
~~~~~~~~~~~~~~~~~~~

The plate is clamped on its bottom side and on its right side. On its left
side, only the horizontal displacements are blocked. A uniform vertical
displacement is imposed on its top boundary. This displacement is imposed
gradually up to a final value of :math:`7.83\,10^{-2}\, \mbox{mm}`, as in the original test case.

Mechanical behavior
~~~~~~~~~~~~~~~~~~~

To perform a finite strain analysis, the mechanical behavior is expressed in
the logarithmic strain framework (the MFront behaviour declares the Hencky
strain measure). See :cite:`miehe_anisotropic_2002` for details.

The plate is assumed isotropic and elasto-plastic. The yield surface :math:`f`
is given by:

.. math::

   f\left(\sigma_{\mathrm{eq}}, p, \kappa\right) = g\left(\kappa\right)\,\left(s_{0}+H\,p\right)

where:

- :math:`\sigma_{\mathrm{eq}}` is the von Mises norm of the dual stress of
  the logarithmic strain,
- :math:`p` is the equivalent plastic strain,
- :math:`\kappa` is the maximum value in time of the nonlocal equivalent
  plastic strain :math:`\bar{p}`, defined below:

  .. math::

    \kappa = \mathop{max}_{\tau < t}\, \bar{p}\left(\tau\right)

  where :math:`t` denotes the time,
- :math:`s_{0}` is the yield strength of the undamaged material,
- :math:`H` is the hardening slope of the undamaged material,
- :math:`g\left(\kappa\right)` is a degradation function defined by:

  .. math::

     g = \mathop{max}\left(1 - \frac{\kappa}{\kappa_{r}}, \epsilon_{g}\right)

  where :math:`\kappa_r` is a material threshold that, when reached, indicates
  that the material is broken, and :math:`\epsilon_{g}` is a small numerical
  value that avoids a complete degradation of the material: in this demo,
  :math:`\epsilon_{g}` is equal to :math:`10^{-8}`.

The nonlocal equivalent plastic strain is defined by the implicit gradient
approach, i.e. :math:`\bar{p}` satisfies a linear Helmholtz equation:

.. math::

  \bar{p} - l_{c}^{2} \Delta \bar{p} = p

.. list-table:: Material parameters used in this demo
   :align: center

   * - Young's modulus
     - :math:`183\,10^{9}\, \mbox{Pa}`
   * - Poisson's ratio
     - :math:`0.3`
   * - Yield strength :math:`s_{0}`
     - :math:`443\,10^{6}\, \mbox{Pa}`
   * - Hardening slope :math:`H`
     - :math:`300\,10^{6}\, \mbox{Pa}`
   * - :math:`\kappa_{r}`
     - :math:`0.1`
   * - Characteristic length :math:`l_{c}`
     - :math:`\sqrt{8\,10^{-8}}\, \mbox{m}`

Coupling scheme
~~~~~~~~~~~~~~~

The local equations are integrated by the behaviour, while the nonlocal
equivalent plastic strain is computed by an ``L2ProjectionModel`` coupling
item, referred to as the smoother: it projects the equivalent plastic strain
at the integration points onto the nodes of the mesh and solves the implicit
gradient regularization problem.

The two problems are coupled at each time step by an
``IterativeCouplingScheme``, which declares a fixed point algorithm calling
the mechanics problem and the smoother alternatively up to convergence: the
mechanics problem is called knowing the nonlocal equivalent plastic strain
value from the previous iteration of the fixed point algorithm, and the
smoother is called knowing the updated values of the local equivalent plastic
strain computed by the mechanics problem.

The iteration is stopped by a ``StationaryResultConvergenceCriterion``: it is
satisfied only if the absolute value of the correction to the nonlocal
equivalent plastic strain between two iterations of the fixed point algorithm
is on each node below a threshold equal to :math:`10^{-5}`. The fixed point
converges in three or four iterations for most of the time steps.

The time sequence is the one of the original test case: 6 coarse steps up to
:math:`t = 0.3`, then 300 fine steps up to :math:`t = 1`.

Prediction of the displacement
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default, the first estimate of the displacement at the end of the time step
is the displacement at the beginning of the time step, modified by the imposed
displacements. The whole displacement increment is then concentrated in the
elements next to the top boundary, which become plastic, and the Newton
algorithm diverges at the first time step.

The displacement increment is therefore predicted with the elastic operator.
This requires two things: the behaviour must define this operator, which is the
purpose of the ``@PredictionOperator`` block of
``EngelenNonLocalElastoPlasticity.mfront``, and the script must select it with
the ``setPredictionPolicy`` method, since no prediction is made by default.

Run the demo
------------

The behaviour is compiled with MFront and the simulation is run with python:

.. code-block:: bash

   mfront --obuild --interface=generic EngelenNonLocalElastoPlasticity.mfront
   python3 engelen.py

The simulation generates two files:

- ``force.res``, which contains the resultant force on the top boundary, as
  in the original test case;
- ``summary.res``, which contains the minimum, the mean and the maximum
  values of the equivalent plastic strain and of the maximum nonlocal
  equivalent plastic strain at the end of the simulation.

The demo is also run by `tfel-check` (see the ``engelen.check`` file):

.. code-block:: bash

   cd <prefix>/share/mfem-mgis/test-suite/demos
   tfel-check

Commented source code
---------------------

The script starts with the same ``sys.path`` fallback as the other demos (see
the `plate with a hole <plate_with_hole.html>`_ documentation):

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 50-66

The main parameters are the regularization length, the maximum imposed
displacement and the material properties, as in the original test case:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 70-79

The physical system is declared first, since the mesh discretization is
shared by the mechanics problem, the coupling scheme and the physical system
itself: mesh discretizations are compared by identity when coupling items are
added to a coupling scheme. The mechanics problem is an ``H1`` discretization
of order 1 with two unknowns per node under the plane strain hypothesis:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 81-93

The mechanical model is declared by a behaviour integrator. The library
``src/libBehaviour.so`` has been generated by MFront (see the module
documentation):

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 95-97

The material properties are set on the states of the material at the beginning
(``s0``) and at the end (``s1``) of the time step:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 99-103

The loading evolution is the displacement imposed on the top boundary, which
grows linearly with time. The bottom and right boundaries are blocked in both
components, the left boundary in the x component:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 105-122

The convergence tolerance is the one used in the original test case:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 124-127

The displacement increment is predicted with the elastic operator defined by the
behaviour, as explained above:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 129-134

The resultant force on the top boundary is written in ``force.res`` by the
``ComputeResultantForceOnBoundary`` post-processing:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 136-139

The smoother is an ``L2ProjectionModel``: it reads the equivalent plastic
strain at the integration points at the end of the time step, projects it onto
the nodes of the mesh, solves the implicit gradient regularization problem and
stores the result in the ``NonLocalEquivalentPlasticStrain`` external state
variable, which is read by the behaviour:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 141-155

The coupling scheme iterates the mechanics model and the smoother. The
``addModel`` method wraps the non linear evolution problem in a non linear
model automatically. The iteration stops when the field provided by the
coupling items is stationary:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 157-166

The simulation is driven by the physical system, which drives the coupling
scheme, over the time sequence of the original test case:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 168-175

Finally, the minimum, the mean and the maximum values of the equivalent
plastic strain and of the maximum nonlocal equivalent plastic strain are
written in ``summary.res``. The internal state variables are read with the
``getInternalStateVariable`` function:

.. literalinclude:: ../../../../test-suite/demos/engelen/engelen.py
   :language: python
   :lines: 182-191

Results
-------

.. figure:: img/engelen_force.png
   :align: center
   :width: 75%

   Resultant force on the top boundary, in newtons per meter of thickness.

The resultant force on the top boundary, written in ``force.res``, exhibits the
hardening of the plate up to a maximum force of about
:math:`3.67\,10^{6}\, \mbox{N}` per meter of thickness reached at
:math:`t \simeq 0.62`, then the softening driven by the degradation function
:math:`g(\kappa)`: the force drops down to about
:math:`3.15\,10^{6}\, \mbox{N}` at the end of the simulation. The maximum force
differs from the one computed by Manta by 0.1% and the final force by 1.2%.

The plastic strain localizes in a band which joins the two notches. The
material is the most degraded at the edge of the notches, where :math:`g` is
about 0.17 at the end of the simulation.

The softening depends on the size of the elements in the band, as shown by the
following differences with the force computed by Manta on the mesh of the
original test case, which has 100828 nodes:

.. list-table:: Influence of the mesh on the force
   :align: center
   :header-rows: 1

   * - Element size
     - Number of nodes
     - Maximum force
     - Final force
   * - uniform, :math:`1.5\,10^{-4}\, \mbox{m}`
     - 4737
     - +3.0%
     - +0.9%
   * - uniform, :math:`10^{-4}\, \mbox{m}`
     - 10418
     - +3.1%
     - +7.7%
   * - refined band, :math:`5\,10^{-5}\, \mbox{m}`
     - 11198
     - +1.0%
     - +5.4%
   * - refined band, :math:`3.5\,10^{-5}\, \mbox{m}` (this demo)
     - 18911
     - -0.1%
     - +1.2%

The curve obtained with the coarsest mesh crosses the one of Manta twice after
the maximum force: its final difference is not representative of its accuracy.

The ``summary.res`` file reports the state of the plate at the end of the
simulation: the minimum, the mean and the maximum values of the equivalent
plastic strain :math:`p` and of the maximum nonlocal equivalent plastic strain
:math:`\kappa`. The demo is checked by `tfel-check` against the reference
files, which were generated by the demo itself.
