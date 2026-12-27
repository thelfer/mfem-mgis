/*!
* \file   MiehePhaseFieldDamage-generic.cxx
* \brief  This file implements the umat interface for the MiehePhaseFieldDamage behaviour law
* \author Jérémy Bleyer
* \date 07 / 04 / 2020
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
#include"TFEL/Material/MiehePhaseFieldDamage.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/MiehePhaseFieldDamage-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
MiehePhaseFieldDamage_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::MiehePhaseFieldDamage<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MiehePhaseFieldDamage<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MiehePhaseFieldDamage<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MiehePhaseFieldDamage<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MiehePhaseFieldDamage<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_author, "Jérémy Bleyer");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_date, "07 / 04 / 2020");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_description, "");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_mfront_ept, "MiehePhaseFieldDamage");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, MiehePhaseFieldDamage_src, "MiehePhaseFieldDamage.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nMainVariables, 2u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nGradients, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MiehePhaseFieldDamage_GradientsTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,
2));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_Gradients, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Damage",
"DamageGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nThermodynamicForces, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MiehePhaseFieldDamage_ThermodynamicForcesTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,
2));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_ThermodynamicForces, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("EnergyRelease",
"DualDamageGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nTangentOperatorBlocks, 4u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_TangentOperatorBlocks, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS("EnergyRelease",
"Damage","DualDamageGradient","DamageGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_BehaviourType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_BehaviourKinematic, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_UsableInPurelyImplicitResolution, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nMaterialProperties, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_MaterialProperties, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("RegularizationLength",
"FractureEnergy"));

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nInternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, MiehePhaseFieldDamage_InternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, MiehePhaseFieldDamage_InternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nExternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_ExternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("HistoryFunction"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MiehePhaseFieldDamage_ExternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nParameters, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MiehePhaseFieldDamage_Parameters, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("minimal_time_step_scaling_factor",
"maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MiehePhaseFieldDamage_ParametersTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0));

MFRONT_EXPORT_SYMBOL(double, MiehePhaseFieldDamage_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, MiehePhaseFieldDamage_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, MiehePhaseFieldDamage_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, MiehePhaseFieldDamage_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MiehePhaseFieldDamage_ComputesDissipatedEnergy, 1u);

MFRONT_SHAREDOBJ void
MiehePhaseFieldDamage_setOutOfBoundsPolicy(const int p){
if(p==0){
MiehePhaseFieldDamage_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
MiehePhaseFieldDamage_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
MiehePhaseFieldDamage_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "MiehePhaseFieldDamage_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
MiehePhaseFieldDamage_setParameter(const char *const key,const double value){
using tfel::material::MiehePhaseFieldDamageParametersInitializer;
auto& i = MiehePhaseFieldDamageParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int MiehePhaseFieldDamage_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = MiehePhaseFieldDamage<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MiehePhaseFieldDamage_getOutOfBoundsPolicy());
return r;
} // end of MiehePhaseFieldDamage_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int MiehePhaseFieldDamage_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = MiehePhaseFieldDamage<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MiehePhaseFieldDamage_getOutOfBoundsPolicy());
return r;
} // end of MiehePhaseFieldDamage_Axisymmetrical

MFRONT_SHAREDOBJ int MiehePhaseFieldDamage_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = MiehePhaseFieldDamage<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MiehePhaseFieldDamage_getOutOfBoundsPolicy());
return r;
} // end of MiehePhaseFieldDamage_PlaneStrain

MFRONT_SHAREDOBJ int MiehePhaseFieldDamage_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = MiehePhaseFieldDamage<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MiehePhaseFieldDamage_getOutOfBoundsPolicy());
return r;
} // end of MiehePhaseFieldDamage_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int MiehePhaseFieldDamage_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = MiehePhaseFieldDamage<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MiehePhaseFieldDamage_getOutOfBoundsPolicy());
return r;
} // end of MiehePhaseFieldDamage_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

