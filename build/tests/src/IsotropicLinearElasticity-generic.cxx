/*!
* \file   IsotropicLinearElasticity-generic.cxx
* \brief  This file implements the umat interface for the IsotropicLinearElasticity behaviour law
* \author Helfer Thomas
* \date 11 / 12 / 06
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
#include"TFEL/Material/IsotropicLinearElasticity.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/IsotropicLinearElasticity-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
IsotropicLinearElasticity_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearElasticity<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearElasticity<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearElasticity<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearElasticity<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::IsotropicLinearElasticity<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_author, "Helfer Thomas");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_date, "11 / 12 / 06");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_description, "A very first test ( the most simple one in fact ) .");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_mfront_ept, "IsotropicLinearElasticity");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, IsotropicLinearElasticity_src, "IsotropicLinearElasticity.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearElasticity_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearElasticity_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearElasticity_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearElasticity_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearElasticity_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearElasticity_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_BehaviourType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_BehaviourKinematic, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_UsableInPurelyImplicitResolution, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nMaterialProperties, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearElasticity_MaterialProperties, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("FirstLameCoefficient",
"ShearModulus"));

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nInternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearElasticity_InternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, IsotropicLinearElasticity_InternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearElasticity_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, IsotropicLinearElasticity_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nParameters, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, IsotropicLinearElasticity_Parameters, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("minimal_time_step_scaling_factor",
"maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, IsotropicLinearElasticity_ParametersTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0));

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearElasticity_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, IsotropicLinearElasticity_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearElasticity_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, IsotropicLinearElasticity_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, IsotropicLinearElasticity_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
IsotropicLinearElasticity_setOutOfBoundsPolicy(const int p){
if(p==0){
IsotropicLinearElasticity_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
IsotropicLinearElasticity_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
IsotropicLinearElasticity_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "IsotropicLinearElasticity_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
IsotropicLinearElasticity_setParameter(const char *const key,const double value){
using tfel::material::IsotropicLinearElasticityParametersInitializer;
auto& i = IsotropicLinearElasticityParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int IsotropicLinearElasticity_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = IsotropicLinearElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearElasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearElasticity_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int IsotropicLinearElasticity_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = IsotropicLinearElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearElasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearElasticity_Axisymmetrical

MFRONT_SHAREDOBJ int IsotropicLinearElasticity_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = IsotropicLinearElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearElasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearElasticity_PlaneStrain

MFRONT_SHAREDOBJ int IsotropicLinearElasticity_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = IsotropicLinearElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearElasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearElasticity_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int IsotropicLinearElasticity_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = IsotropicLinearElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, IsotropicLinearElasticity_getOutOfBoundsPolicy());
return r;
} // end of IsotropicLinearElasticity_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

