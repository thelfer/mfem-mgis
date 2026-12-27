/*!
* \file   IsotropicLinearHardeningPlasticity-generic.cxx
* \brief  This file implements the umat interface for the IsotropicLinearHardeningPlasticity behaviour law
* \author Thomas Helfer
* \date 14 / 12 / 2020
*/

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif /* NOMINMAX */
#include <windows.h>
#ifdef small
#undef small
#endif /* small */
#endif /* _WIN32 */

#ifndef MFRONT_SHAREDOBJ
#define MFRONT_SHAREDOBJ TFEL_VISIBILITY_EXPORT
#endif /* MFRONT_SHAREDOBJ */

#ifndef MFRONT_EXPORT_SYMBOL
#define MFRONT_EXPORT_SYMBOL(TYPE, NAME, VALUE) \
  MFRONT_SHAREDOBJ extern TYPE NAME;            \
  MFRONT_SHAREDOBJ TYPE NAME = VALUE
#endif /* MFRONT_EXPORT_SYMBOL*/

#ifndef MFRONT_EXPORT_ARRAY_ARGUMENTS
#define MFRONT_EXPORT_ARRAY_ARGUMENTS(...) __VA_ARGS__
#endif /* MFRONT_EXPORT_ARRAY_ARGUMENTS */

#ifndef MFRONT_EXPORT_ARRAY_OF_SYMBOLS
#define MFRONT_EXPORT_ARRAY_OF_SYMBOLS(TYPE, NAME, SIZE, VALUE) \
  MFRONT_SHAREDOBJ extern TYPE NAME[SIZE];                      \
  MFRONT_SHAREDOBJ TYPE NAME[SIZE] = {VALUE}
#endif /* MFRONT_EXPORT_ARRAY_OF_SYMBOLS*/

#include<iostream>
#include<cstdlib>
#include"TFEL/Material/OutOfBoundsPolicy.hxx"
#include"TFEL/Math/t2tot2.hxx"
#include"TFEL/Math/t2tost2.hxx"
#include"TFEL/Material/IsotropicLinearHardeningPlasticity.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/IsotropicLinearHardeningPlasticity-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearHardeningPlasticity<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearHardeningPlasticity<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearHardeningPlasticity<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearHardeningPlasticity<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearHardeningPlasticity<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_author, "Thomas Helfer");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_date, "14 / 12 / 2020");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_description, "An implicit implementation of a simple\nisotropic plasticity behaviour with\nisotropic linear hardening .\n\nThe yield surface is defined by :\n\\[\n  f(\\sigmaeq,p) = \\sigmaeq-s_{0}-H\\,p\n\\]");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_mfront_ept, "IsotropicLinearHardeningPlasticity");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearHardeningPlasticity_src, "IsotropicLinearHardeningPlasticity.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearHardeningPlasticity_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearHardeningPlasticity_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearHardeningPlasticity_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearHardeningPlasticity_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearHardeningPlasticity_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearHardeningPlasticity_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_BehaviourType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_BehaviourKinematic, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_UsableInPurelyImplicitResolution, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nMaterialProperties, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearHardeningPlasticity_MaterialProperties, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nInternalStateVariables, 2u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearHardeningPlasticity_InternalStateVariables, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("ElasticStrain",
"EquivalentPlasticStrain"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearHardeningPlasticity_InternalStateVariablesTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(1,0));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearHardeningPlasticity_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, IsotropicLinearHardeningPlasticity_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nParameters, 6u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearHardeningPlasticity_Parameters, 6, MFRONT_EXPORT_ARRAY_ARGUMENTS("YoungModulus",
"PoissonRatio","HardeningSlope","YieldStrength","minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearHardeningPlasticity_ParametersTypes, 6, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0,0,0,0));

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearHardeningPlasticity_YoungModulus_ParameterDefaultValue, 70000000000);

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearHardeningPlasticity_PoissonRatio_ParameterDefaultValue, 0.34);

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearHardeningPlasticity_HardeningSlope_ParameterDefaultValue, 10000000000);

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearHardeningPlasticity_YieldStrength_ParameterDefaultValue, 300000000);

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearHardeningPlasticity_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearHardeningPlasticity_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearHardeningPlasticity_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearHardeningPlasticity_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearHardeningPlasticity_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
IsotropicLinearHardeningPlasticity_setOutOfBoundsPolicy(const int p){
if(p==0){
IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "IsotropicLinearHardeningPlasticity_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
IsotropicLinearHardeningPlasticity_setParameter(const char *const key,const double value){
using tfel::material::IsotropicLinearHardeningPlasticityParametersInitializer;
auto& i = IsotropicLinearHardeningPlasticityParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int IsotropicLinearHardeningPlasticity_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = IsotropicLinearHardeningPlasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearHardeningPlasticity_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int IsotropicLinearHardeningPlasticity_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = IsotropicLinearHardeningPlasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearHardeningPlasticity_Axisymmetrical

MFRONT_SHAREDOBJ int IsotropicLinearHardeningPlasticity_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = IsotropicLinearHardeningPlasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearHardeningPlasticity_PlaneStrain

MFRONT_SHAREDOBJ int IsotropicLinearHardeningPlasticity_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = IsotropicLinearHardeningPlasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearHardeningPlasticity_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int IsotropicLinearHardeningPlasticity_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = IsotropicLinearHardeningPlasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearHardeningPlasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearHardeningPlasticity_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

