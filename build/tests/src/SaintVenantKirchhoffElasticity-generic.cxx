/*!
* \file   SaintVenantKirchhoffElasticity-generic.cxx
* \brief  This file implements the umat interface for the SaintVenantKirchhoffElasticity behaviour law
* \author T . Helfer
* \date 22 / 12 / 2020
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
#include"TFEL/Material/SaintVenantKirchhoffElasticity.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/StandardFiniteStrainBehaviourIntegrate.hxx"
#include"MFront/GenericBehaviour/SaintVenantKirchhoffElasticity-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticity<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticity<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticity<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticity<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticity<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_author, "T . Helfer");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_date, "22 / 12 / 2020");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_description, "");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_mfront_ept, "SaintVenantKirchhoffElasticity");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticity_src, "SaintVenantKirchhoffElasticity.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticity_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticity_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(3));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticity_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("DeformationGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticity_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticity_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticity_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"DeformationGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_BehaviourType, 2u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_BehaviourKinematic, 3u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_UsableInPurelyImplicitResolution, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nMaterialProperties, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticity_MaterialProperties, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nInternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticity_InternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("EquivalentStrain"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticity_InternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticity_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, SaintVenantKirchhoffElasticity_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nParameters, 4u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticity_Parameters, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS("YoungModulus",
"PoissonRatio","minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticity_ParametersTypes, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0,0));

MFRONT_EXPORT_SYMBOL(double, SaintVenantKirchhoffElasticity_YoungModulus_ParameterDefaultValue, 70000000000);

MFRONT_EXPORT_SYMBOL(double, SaintVenantKirchhoffElasticity_PoissonRatio_ParameterDefaultValue, 0.34);

MFRONT_EXPORT_SYMBOL(double, SaintVenantKirchhoffElasticity_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, SaintVenantKirchhoffElasticity_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticity_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticity_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticity_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
SaintVenantKirchhoffElasticity_setOutOfBoundsPolicy(const int p){
if(p==0){
SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "SaintVenantKirchhoffElasticity_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
SaintVenantKirchhoffElasticity_setParameter(const char *const key,const double value){
using tfel::material::SaintVenantKirchhoffElasticityParametersInitializer;
auto& i = SaintVenantKirchhoffElasticityParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticity_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = SaintVenantKirchhoffElasticity<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticity_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticity_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = SaintVenantKirchhoffElasticity<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticity_Axisymmetrical

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticity_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = SaintVenantKirchhoffElasticity<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticity_PlaneStrain

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticity_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = SaintVenantKirchhoffElasticity<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticity_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticity_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = SaintVenantKirchhoffElasticity<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticity_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticity_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

