/*!
* \file   SaintVenantKirchhoffElasticityV2-generic.cxx
* \brief  This file implements the umat interface for the SaintVenantKirchhoffElasticityV2 behaviour law
* \author Thomas Helfer
* \date 19 / 10 / 2013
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
#include"TFEL/Material/SaintVenantKirchhoffElasticityV2.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/StandardFiniteStrainBehaviourIntegrate.hxx"
#include"MFront/GenericBehaviour/SaintVenantKirchhoffElasticityV2-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticityV2<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticityV2<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticityV2<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticityV2<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::SaintVenantKirchhoffElasticityV2<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_author, "Thomas Helfer");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_date, "19 / 10 / 2013");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_description, "The Saint Venant - Kirchhoff hyper elastic behaviour");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_mfront_ept, "SaintVenantKirchhoffElasticityV2");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, SaintVenantKirchhoffElasticityV2_src, "SaintVenantKirchhoffElasticityV2.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticityV2_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticityV2_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(3));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticityV2_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("DeformationGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticityV2_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticityV2_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticityV2_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"DeformationGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_BehaviourType, 2u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_BehaviourKinematic, 3u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_UsableInPurelyImplicitResolution, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nMaterialProperties, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticityV2_MaterialProperties, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("YoungModulus",
"PoissonRatio"));

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nInternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticityV2_InternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, SaintVenantKirchhoffElasticityV2_InternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticityV2_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, SaintVenantKirchhoffElasticityV2_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nParameters, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, SaintVenantKirchhoffElasticityV2_Parameters, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("minimal_time_step_scaling_factor",
"maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, SaintVenantKirchhoffElasticityV2_ParametersTypes, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0));

MFRONT_EXPORT_SYMBOL(double, SaintVenantKirchhoffElasticityV2_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, SaintVenantKirchhoffElasticityV2_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticityV2_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, SaintVenantKirchhoffElasticityV2_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_ComputesInternalEnergy, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, SaintVenantKirchhoffElasticityV2_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
SaintVenantKirchhoffElasticityV2_setOutOfBoundsPolicy(const int p){
if(p==0){
SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "SaintVenantKirchhoffElasticityV2_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
SaintVenantKirchhoffElasticityV2_setParameter(const char *const key,const double value){
using tfel::material::SaintVenantKirchhoffElasticityV2ParametersInitializer;
auto& i = SaintVenantKirchhoffElasticityV2ParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticityV2_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = SaintVenantKirchhoffElasticityV2<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticityV2_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticityV2_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = SaintVenantKirchhoffElasticityV2<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticityV2_Axisymmetrical

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticityV2_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = SaintVenantKirchhoffElasticityV2<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticityV2_PlaneStrain

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticityV2_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = SaintVenantKirchhoffElasticityV2<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticityV2_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int SaintVenantKirchhoffElasticityV2_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = SaintVenantKirchhoffElasticityV2<h,real,false>;
const auto r = mfront::gb::finite_strain::integrate<Behaviour>(*d, SaintVenantKirchhoffElasticityV2_getOutOfBoundsPolicy());
return r;
} // end of SaintVenantKirchhoffElasticityV2_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

