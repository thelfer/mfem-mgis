/*!
* \file   MicromorphicDamageII-generic.cxx
* \brief  This file implements the umat interface for the MicromorphicDamageII behaviour law
* \author Thomas Helfer , Jérémy Bleyer
* \date 21 / 09 / 2021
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
#include"TFEL/Material/MicromorphicDamageII.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/MicromorphicDamageII-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
MicromorphicDamageII_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageII<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageII<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageII<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageII<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageII<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_author, "Thomas Helfer , Jérémy Bleyer");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_date, "21 / 09 / 2021");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_description, "");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_mfront_ept, "MicromorphicDamageII");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageII_src, "MicromorphicDamageII.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nMainVariables, 2u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nGradients, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageII_GradientsTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,
2));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_Gradients, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("MicromorphicDamage",
"MicromorphicDamageGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nThermodynamicForces, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageII_ThermodynamicForcesTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,
2));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_ThermodynamicForces, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("MicromorphicDamageDualForce",
"MicromorphicDamageGradientDualForce"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nTangentOperatorBlocks, 4u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_TangentOperatorBlocks, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS("MicromorphicDamageDualForce",
"MicromorphicDamage","MicromorphicDamageGradientDualForce","MicromorphicDamageGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_BehaviourType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_BehaviourKinematic, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_UsableInPurelyImplicitResolution, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nMaterialProperties, 3u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_MaterialProperties, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS("FractureEnergy",
"CharacteristicLength","PenalisationFactor"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nInternalStateVariables, 5u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_InternalStateVariables, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("Damage",
"DamageDissipatedEnergy","PenalisationEnergy","MicromorphicDamageGradientEnergy","EnergyReleaseRateValue"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageII_InternalStateVariablesTypes, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0,0,0));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nExternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_ExternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("EnergyReleaseRate"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageII_ExternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nParameters, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageII_Parameters, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("minimal_time_step_scaling_factor",
"maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageII_ParametersTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0));

MFRONT_EXPORT_SYMBOL(double, MicromorphicDamageII_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, MicromorphicDamageII_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, MicromorphicDamageII_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, MicromorphicDamageII_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageII_ComputesDissipatedEnergy, 1u);

MFRONT_SHAREDOBJ void
MicromorphicDamageII_setOutOfBoundsPolicy(const int p){
if(p==0){
MicromorphicDamageII_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
MicromorphicDamageII_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
MicromorphicDamageII_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "MicromorphicDamageII_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
MicromorphicDamageII_setParameter(const char *const key,const double value){
using tfel::material::MicromorphicDamageIIParametersInitializer;
auto& i = MicromorphicDamageIIParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int MicromorphicDamageII_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = MicromorphicDamageII<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageII_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageII_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int MicromorphicDamageII_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = MicromorphicDamageII<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageII_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageII_Axisymmetrical

MFRONT_SHAREDOBJ int MicromorphicDamageII_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = MicromorphicDamageII<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageII_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageII_PlaneStrain

MFRONT_SHAREDOBJ int MicromorphicDamageII_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = MicromorphicDamageII<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageII_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageII_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int MicromorphicDamageII_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = MicromorphicDamageII<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageII_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageII_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

