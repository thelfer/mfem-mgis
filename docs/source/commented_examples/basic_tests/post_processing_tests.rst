PerTimeStepPostProcessingTest and NonLinearEvolutionProblemPostProcessingsTest
==============================================================================

The sources of these examples live in mfem-mgis, in
``tests/unit_tests/PerTimeStepPostProcessingTest.cxx`` and
``tests/unit_tests/NonLinearEvolutionProblemPostProcessingsTest.cxx``.

Description:

The first test checks that the per-time-step tasks of a
``PhysicalSystem`` post-processing are executed at every time step: the
guard used to be inverted, which silently disabled these tasks after
the initial call. The second test checks that the post-processings of a
non linear evolution problem are executed at the initial time and at
the end of the time steps.
