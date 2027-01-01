SubSteppingMessageTest and UnreliableResultsTest
================================================

The sources of these examples live in mfem-mgis, in
``tests/unit_tests/SubSteppingMessageTest.cxx`` and
``tests/unit_tests/UnreliableResultsTest.cxx``.

Description:

The first test checks that, when a time step fails and is cut, the
message of the simulation describes the failed time step, not the
sub-step which replaces it. The second test checks that a simulation
whose time steps return unreliable results returns the
``unreliableResults`` status.
