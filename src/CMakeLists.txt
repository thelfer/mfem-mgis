set(MFEMMGIS_SOURCES)
list(APPEND MFEMMGIS_SOURCES
  Config.cxx
  ExitStatus.cxx
  MPI.cxx
  Profiler.cxx
  Parameter.cxx
  Parameters.cxx
  ParametersValidator.cxx
  MeshDiscretization.cxx
  FiniteElementDiscretization.cxx
  FiniteElementSpacesManager.cxx
  DOFSpace.cxx
  DOFFunction.cxx
  DofCoordinates.cxx
  GridFunctionUtilities.cxx
  AxisymmetricalUtilities.cxx
  PartialQuadratureSpace.cxx
  PartialQuadratureFunction.cxx
  PartialQuadratureFunctionUtilities.cxx
  AbstractQPEvaluator.cxx
  AbstractQPEvaluatorGenerator.cxx
  QPEvaluatorBase.cxx
  QPEvaluators.cxx
  QPEvaluatorDescription.cxx
  QPEvaluatorsFactory.cxx
  Behaviour.cxx
  Material.cxx
  MaterialQuantityProviderSearch.cxx
  AbstractBehaviourIntegrator.cxx
  BehaviourIntegratorBase.cxx
  BehaviourIntegratorFactory.cxx
  MultiMaterialNonLinearIntegrator.cxx
  AbstractDirichletBoundaryCondition.cxx
  DirichletBoundaryConditionBase.cxx
  UniformDirichletBoundaryCondition.cxx
  AbstractConstraint.cxx
  ConstraintBase.cxx
  ContactConstraintBase.cxx
  InteriorPointFriction.cxx
  InteriorPointContact.cxx
  InteriorPointContactCondensedModel.cxx
  InteriorPointContactParallelModel.cxx
  InteriorPointContactResolution.cxx
  NormalConstraints.cxx
  ImposedNormalDisplacementConstraint.cxx
  UniformNormalDisplacementConstraint.cxx
  FractureSurfaceConstraint.cxx
  ConstraintFactory.cxx
  ConstraintEnforcement.cxx
  FrictionAccumulation.cxx
  AbstractBoundaryCondition.cxx
  BoundaryConditionBase.cxx
  BoundaryConditionFactory.cxx
  AbstractLoadingEvolution.cxx
  ConstantLoadingEvolution.cxx
  FunctionLoadingEvolution.cxx
  LoadingEvolutionFactory.cxx
  LoadingEvolutionHandle.cxx
  LoadingEvolutionManager.cxx
  UniformHeatSourceBoundaryCondition.cxx
  UniformImposedPressureBoundaryCondition.cxx
  ImposedDirichletBoundaryConditionAtClosestNode.cxx
  AbstractNonLinearEvolutionProblemPostProcessing.cxx
  NonLinearEvolutionProblemPostProcessingBase.cxx
  PostProcessingFactory.cxx
  ExportedFields.cxx
  ParaviewCollection.cxx
  ParaviewExportIntegrationPointResultsAtNodes.cxx
  ComputeResultantForceOnBoundary.cxx
  AbstractNonLinearEvolutionProblem.cxx
  NonLinearResolutionOutput.cxx
  NonLinearEvolutionProblemImplementationBase.cxx
  NonLinearEvolutionProblemImplementation.cxx
  NonLinearEvolutionProblem.cxx
  PeriodicNonLinearEvolutionProblem.cxx
  SolverUtilities.cxx
  LinearSolverHandler.cxx
  LinearSolverFactory.cxx
  AbstractNonLinearSolver.cxx
  AbstractNonLinearSolverConvergenceCriterion.cxx
  NonLinearSolverConvergenceCriterionBase.cxx
  ElementaryResidualConvergenceCriterion.cxx
  L2ConvergenceCriterion.cxx
  NonLinearSolverBase.cxx
  NonLinearSolverFactory.cxx
  NonLinearSolverConvergenceCriterionFactory.cxx
  NewtonSolverBase.cxx
  UnconstrainedNewtonSolver.cxx
  ConstrainedNewtonSolver.cxx
  AccelerationAlgorithm.cxx
  Alternate2DeltaAcceleration.cxx
  AlternateDelta2Acceleration.cxx
  AlternateSecantAcceleration.cxx
  CastemAcceleration.cxx
  CrossSecantAcceleration.cxx
  Crossed2DeltaAcceleration.cxx
  CrossedDelta2Acceleration.cxx
  IronsTuckAcceleration.cxx
  SecantAcceleration.cxx
  SteffensenAcceleration.cxx
  UAndersonAcceleration.cxx
  NewtonSolver.cxx
  AnalyticalTests.cxx
  IsotropicTridimensionalStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  IsotropicTridimensionalStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  IsotropicPlaneStrainStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  IsotropicPlaneStrainStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  IsotropicPlaneStressStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  IsotropicPlaneStressStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicTridimensionalStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicTridimensionalStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicPlaneStrainStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicPlaneStrainStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicPlaneStressStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicPlaneStressStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator.cxx
  OrthotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator.cxx
  IsotropicPlaneStressStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  OrthotropicPlaneStressStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  IsotropicPlaneStrainStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  OrthotropicPlaneStrainStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  IsotropicTridimensionalStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  OrthotropicTridimensionalStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  OrthotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator.cxx
  BidimensionalMicromorphicDamageBehaviourIntegrator.cxx
  OrthotropicBidimensionalMicromorphicDamageBehaviourIntegrator.cxx
  TridimensionalMicromorphicDamageBehaviourIntegrator.cxx
  TransientHeatTransferBehaviourIntegrator.cxx
  Faltus2026RegularizedBehaviourIntegrators.cxx
  L2Projection.cxx
  L2ProjectionModel.cxx
  VTKExport.cxx
  AbstractTimeStepValidator.cxx
  TimeStepValidatorBase.cxx
  DefaultTimeStepValidator.cxx
  AbstractConvergenceFailureHandler.cxx
  ConvergenceFailureHandlerBase.cxx
  DefaultConvergenceFailureHandler.cxx
  AbstractTimeIncrementComputer.cxx
  TimeIncrementComputerBase.cxx
  DefaultTimeIncrementComputer.cxx
  AbstractSimulationMonitor.cxx
  ComputeNextStateOutput.cxx
  Provider.cxx
  Dependency.cxx
  DependenciesManager.cxx
  StateManager.cxx
  AbstractCouplingItem.cxx
  AbstractCouplingScheme.cxx
  AbstractCouplingSchemeConvergenceCriterion.cxx
  FirstIterationConvergenceCriterion.cxx
  StationaryResultConvergenceCriterion.cxx
  CouplingSchemeBase.cxx
  CouplingSchemeConvergenceCriterionBase.cxx
  LoopCouplingScheme.cxx
  IterativeCouplingScheme.cxx
  CouplingSchemeConvergenceCriterionBase.cxx
  AbstractModel.cxx
  ModelBase.cxx
  NonLinearModel.cxx
  PointWiseModel.cxx
  PhysicalSystem.cxx
  Simulation.cxx
  DataFileUtilities.cxx
  AbstractPostProcessing.cxx
  PostProcessingBase.cxx
  AbstractCurve.cxx
  MultipleCurves.cxx
  GridFunctionValuesCurve.cxx
  CurvesWriter.cxx
  CurvesPostProcessing.cxx
  PointsSetCurves.cxx
  PointsSetCurvesWriter.cxx
  PointsSetCurvesPostProcessing.cxx
)

if(MGIS_HAVE_TFEL)
  list(APPEND MFEMMGIS_SOURCES
       Geometry.cxx
       FBarBehaviourIntegrators.cxx
       FBarIsotropicPlaneStrainBehaviourIntegrator.cxx
       FBarIsotropicTridimensionalBehaviourIntegrator.cxx
       FBarOrthotropicPlaneStrainBehaviourIntegrator.cxx
       FBarOrthotropicTridimensionalBehaviourIntegrator.cxx
       FBarIsotropicAxisymmetricalBehaviourIntegrator.cxx
       FBarOrthotropicAxisymmetricalBehaviourIntegrator.cxx
       Constraints/RigidBody/RigidBodyMotion2D.cxx
       Constraints/RigidBody/RigidBodyMotion3D.cxx
       Constraints/RigidBody/AbstractRigidBody2D.cxx
       Constraints/RigidBody/AbstractRigidBody3D.cxx
       Constraints/RigidBody/PlaneRigidBody3D.cxx
       Constraints/RigidBody/LineRigidBody2D.cxx
       Constraints/RigidBody/SphereRigidBody3D.cxx
       Constraints/RigidBody/CircleRigidBody2D.cxx
       Constraints/RigidBody/EllipsoidRigidBody3D.cxx
       Constraints/RigidBody/EllipseRigidBody2D.cxx
       Constraints/RigidBody/GeneralRigidBody3D.cxx
       Constraints/RigidBody/GeneralRigidBody2D.cxx
       Constraints/RigidBody/MeshFacets.cxx
       Constraints/RigidBody/MeshRigidBody2D.cxx
       Constraints/RigidBody/MeshRigidBody3D.cxx
       Constraints/RigidBody/RigidBodyHandle.cxx
       Constraints/RigidBody/RigidBodyFactory.cxx
       RigidBodyUnilateralContact.cxx
       RigidBodyUnilateralContactMortar.cxx
       DataLoadingEvolution.cxx
       FormulaLoadingEvolution.cxx)
endif(MGIS_HAVE_TFEL)

if(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)
list(APPEND MFEMMGIS_SOURCES
     GridFunctionInterpolator.cxx)
endif(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)

if(MGIS_FUNCTION_SUPPORT AND MGIS_HAVE_TFEL)
  list(APPEND MFEMMGIS_SOURCES
       QPEvaluator.cxx
       MechanicalPostProcessings.cxx
       PartialQuadratureFunctionsSet.cxx)
endif(MGIS_FUNCTION_SUPPORT AND MGIS_HAVE_TFEL)

mfem_mgis_library(MFEMMGIS ${MFEMMGIS_SOURCES})
if(MGIS_HAVE_TFEL)
  # tfel::math::Evaluator and tfel::math::CubicSpline are implemented in
  # separate libraries
  find_package(TFELMathParser REQUIRED
    HINTS "${TFELMath_DIR}" "${TFEL_DIR}" "$ENV{TFEL_DIR}")
  find_package(TFELMathCubicSpline REQUIRED
    HINTS "${TFELMath_DIR}" "${TFEL_DIR}" "$ENV{TFEL_DIR}")
  target_link_libraries(MFEMMGIS
    PUBLIC tfel::TFELMathParser tfel::TFELMathCubicSpline)
endif(MGIS_HAVE_TFEL)
if(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)
 target_compile_definitions(MFEMMGIS PUBLIC 
   MFEMMGIS_HAVE_GSLIBGRIDFUNCTIONINTERPOLATOR)
endif(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)

target_compile_definitions(MFEMMGIS PUBLIC 
  $<$<CONFIG:Debug>:MFEM_MGIS_DEBUG>)

if(OpenMP_FOUND)
  target_link_libraries(MFEMMGIS
    PUBLIC OpenMP::OpenMP_CXX)
endif(OpenMP_FOUND)

