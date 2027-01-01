RigidBodyFrictionModelTest
==========================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyFrictionModelTest.cxx``.

Description:

This test checks the grammar of the ``FrictionModel`` parameter of the
``RigidBodyUnilateralContact`` constraint, `issue #547 <https://github.com/thelfer/mfem-mgis/issues/547>`__: the value of the
parameter is a dictionary with a single key, the name of the friction
model, associated with a dictionary of the parameters of the model. The
only valid key is ``Coulomb`` and its dictionary accepts the required
``FrictionCoefficient`` key, associated with a non-negative value, zero
being the frictionless limit,
and the optional ``Method`` key, selecting the friction resolution method,
``AugmentedLagrangian`` by default. The augmentation parameter of the
friction law is deduced from the stiffness of the contacted nodes and of
their Coulomb bound: the ``AugmentationParameter`` key of the versions
where it was required is refused. The optional parameters of the
acceleration of the friction and of the Uzawa iterations are checked too.
The test checks that the invalid forms are refused, that a refused model
leaves the constraint unchanged, and that the contact is frictionless
when the parameter is absent. The parallel variant is registered as
``RigidBodyFrictionModelTestP``.

.. figure:: ../img/RigidBodyFrictionModelScheme.png
    :align: center
    :alt: Scheme of the block on the rigid foundation with the Coulomb friction model.
