FiniteElementSpaceOrderingTest
==============================

The sources of this example live in mfem-mgis, in
``tests/unit_tests/FiniteElementSpaceOrderingTest.cxx``.

Description:

This test checks that the results do not depend on the ordering of the
degrees of freedom (``FiniteElementSpaceOrdering`` parameter). A cube,
clamped on the face x = 0, is loaded by a pressure on the face x = 1;
the problem is solved with the degrees of freedom ordered by nodes and
by vector dimension, and the thermodynamic forces at the integration
points and the resultant force on the clamped face must be the same.
