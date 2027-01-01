FractureSurfaceActiveSetTest
============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/FractureSurfaceActiveSetTest.cxx``.

Description:

This test closes and opens a fracture surface several times, with a
total or a partial contact: the fracture surface, which is the right
boundary of a unit square, is alternatively closed by a pressure on the
top boundary and opened by a pressure on the fracture surface itself.
It checks that the nodes in traction are released and that the results
do not depend on the previous time steps.

.. figure:: ../img/FractureSurfaceActiveSetScheme.png
    :align: center
    :alt: Scheme of the unit square: the fracture surface on the right is closed by a pressure on the top and opened by a pressure on the fracture surface.

.. figure:: ../img/FractureSurfaceActiveSetResult.png
    :align: center
    :alt: Schematic deformed states: the fracture surface closed and open.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./FractureSurfaceActiveSetTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the mesh is built by the test.
