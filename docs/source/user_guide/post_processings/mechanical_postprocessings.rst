.. _mfem_mgis_mechanical_postprocessings:

===========================
Mechanical post-processings
===========================

The :cxx:`MechanicalPostProcessings.hxx` header declares various utility
functions:

- :cxx:`computeVonMisesEquivalentStress`: computes the von Mises
  equivalent stress. For finite strain behaviours, the von Mises
  equivalent stress of the Cauchy stress is returned.
- :cxx:`computeEigenStresses` computes the eigen values of the stress.
  For finite strain behaviours, the eigen values of the Cauchy stress is
  returned.
- :cxx:`computeFirstEigenStress` computes the first (maximum) eigen
  value of the stress. For finite strain behaviours, the first eigen
  value of the Cauchy stress is returned.
- :cxx:`computeStressInGlobalFrame`: compute the stress in the global
  frame. This function is only for orthotropic behaviours. For finite
  strain behaviours, the first Piola-Kirchhoff stress is returned.
- :cxx:`computeCauchyStressInGlobalFrame`: compute the Cauchy stress in
  the global frame. This function is only valid for orthotropic finite
  strain behaviours.
- :cxx:`computeCauchyStress`: compute the Cauchy stress. This function
  is only valid for finite strain behaviours.

The functions returning a partial quadrature function set its name after
the computed quantity and consider the end of the time step by default:
see :ref:`Names <mfem_mgis_pqf_names>` for details.

The returned function holds its own values: they are not updated if the state
of the material changes afterwards. On the contrary, the functions returned by
:cxx:`getGradient`, :cxx:`getThermodynamicForce` and
:cxx:`getInternalStateVariable` refer to the values stored in the state of the
material: they always give the current values.

Taking a behaviour integrator
=============================

Each of the functions listed above, as well as the :cxx:`getGradient`,
:cxx:`getThermodynamicForce` and :cxx:`getInternalStateVariable`
functions declared in :cxx:`Material.hxx`, has an overload taking an
:cxx:`AbstractBehaviourIntegrator`: the material is resolved from the
behaviour integrator and an error is reported if the behaviour integrator
is not associated with a material.

Example
-------

.. tab-set-code::

   .. code-block:: c++

     auto& behaviour_integrator =
         problem.getBehaviourIntegrator(ctx, identifier) | or_die;
     const auto stress =
         computeCauchyStress(ctx, behaviour_integrator,
                             Material::END_OF_TIME_STEP) |
         or_die;

   .. code-block:: python

     behaviour_integrator = problem.getBehaviourIntegrator(identifier)
     stress = computeCauchyStress(behaviour_integrator, mfem_mgis.ets)

Exporting the results
=====================

The partial quadrature functions returned by these functions can be
exported to VTK with the :cxx:`exportToVTK` function declared in
:cxx:`VTKExport.hxx`. The exported fields are named after the names held
by the partial quadrature functions. See
:ref:`mfem_mgis_partial_quadrature_functions` for details.