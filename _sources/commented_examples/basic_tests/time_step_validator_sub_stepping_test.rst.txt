TimeStepValidatorSubSteppingTest
================================

The sources of this example live in mfem-mgis, in
``tests/unit_tests/TimeStepValidatorSubSteppingTest.cxx``.

Description:

This test checks that a time step rejected by an external validator
without a recommended increment is halved instead of aborting the
simulation: the test registers a validator which rejects the first
validation without a recommendation and accepts the following ones, and
the simulation must complete.
