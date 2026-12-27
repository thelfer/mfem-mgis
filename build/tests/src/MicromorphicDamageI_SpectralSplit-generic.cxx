/*!
* \file   MicromorphicDamageI_SpectralSplit-generic.cxx
* \brief  This file implements the umat interface for the MicromorphicDamageI_SpectralSplit behaviour law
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
#include"TFEL/Material/MicromorphicDamageI_SpectralSplit.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/MicromorphicDamageI_SpectralSplit-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageI_SpectralSplit<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageI_SpectralSplit<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageI_SpectralSplit<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageI_SpectralSplit<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::MicromorphicDamageI_SpectralSplit<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_author, "Thomas Helfer , Jérémy Bleyer");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_date, "21 / 09 / 2021");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_description, "");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_mfront_ept, "MicromorphicDamageI_SpectralSplit");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, MicromorphicDamageI_SpectralSplit_src, "MicromorphicDamageI_SpectralSplit.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageI_SpectralSplit_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageI_SpectralSplit_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_BehaviourType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_BehaviourKinematic, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_UsableInPurelyImplicitResolution, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nMaterialProperties, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_MaterialProperties, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("YoungModulus",
"PoissonRatio"));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nInternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_InternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("EnergyReleaseRate"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageI_SpectralSplit_InternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nExternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_ExternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Damage"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageI_SpectralSplit_ExternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nParameters, 3u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, MicromorphicDamageI_SpectralSplit_Parameters, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS("kres",
"minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, MicromorphicDamageI_SpectralSplit_ParametersTypes, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0));

MFRONT_EXPORT_SYMBOL(double, MicromorphicDamageI_SpectralSplit_kres_ParameterDefaultValue, 1e-06);

MFRONT_EXPORT_SYMBOL(double, MicromorphicDamageI_SpectralSplit_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, MicromorphicDamageI_SpectralSplit_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, MicromorphicDamageI_SpectralSplit_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, MicromorphicDamageI_SpectralSplit_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_ComputesInternalEnergy, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, MicromorphicDamageI_SpectralSplit_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
MicromorphicDamageI_SpectralSplit_setOutOfBoundsPolicy(const int p){
if(p==0){
MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "MicromorphicDamageI_SpectralSplit_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
MicromorphicDamageI_SpectralSplit_setParameter(const char *const key,const double value){
using tfel::material::MicromorphicDamageI_SpectralSplitParametersInitializer;
auto& i = MicromorphicDamageI_SpectralSplitParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int MicromorphicDamageI_SpectralSplit_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = MicromorphicDamageI_SpectralSplit<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageI_SpectralSplit_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int MicromorphicDamageI_SpectralSplit_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = MicromorphicDamageI_SpectralSplit<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageI_SpectralSplit_Axisymmetrical

MFRONT_SHAREDOBJ int MicromorphicDamageI_SpectralSplit_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = MicromorphicDamageI_SpectralSplit<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageI_SpectralSplit_PlaneStrain

MFRONT_SHAREDOBJ int MicromorphicDamageI_SpectralSplit_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = MicromorphicDamageI_SpectralSplit<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageI_SpectralSplit_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int MicromorphicDamageI_SpectralSplit_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = MicromorphicDamageI_SpectralSplit<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, MicromorphicDamageI_SpectralSplit_getOutOfBoundsPolicy());
return r;
} // end of MicromorphicDamageI_SpectralSplit_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

