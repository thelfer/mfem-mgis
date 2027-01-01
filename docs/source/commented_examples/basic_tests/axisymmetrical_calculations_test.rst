AxisymmetricalCalculationsTest
==============================

The sources of this example live in mfem-mgis, in
``tests/mechanics/AxisymmetricalCalculationsTest.cxx``.

Description:

This test checks the integrals performed under the axisymmetrical modelling
hypotheses (see Issue 220):

- the measure of an annulus and the resultants of a pressure and of a heat
  source, which are known exactly;
- the nodal forces of a uniform pressure applied on the whole boundary of a
  deformed solid of revolution: they are the product of the pressure and of the
  derivative of the volume of this solid. The load stiffness matrix is compared
  to finite differences, and the forms used by the prediction to the ones used
  by the resolution. Quadrangles and triangles of order 1 to 3 are used;
- the small strain formulation of the pressure, and one dimensional problems;
- the :math:`L^{2}` projection of :math:`r^{3}`, whose residual is orthogonal
  to the finite element space, and the one of a uniform function on elements
  next to the axis, which must be uniform;
- the implicit gradient regularisation of :math:`r^{2}`, compared to the exact
  solution, given by modified Bessel functions;
- the meshes and the combinations of hypotheses which must be refused.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./AxisymmetricalCalculationsTest \
       --mesh mesh/annulus2d.msh --library libBehaviourTest.so --parallel 0
