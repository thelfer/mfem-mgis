/*!
* \file   StationaryNonLinearHeatTransfer-generic.cxx
* \brief  This file implements the umat interface for the StationaryNonLinearHeatTransfer behaviour law
* \author Thomas Helfer
* \date 15 / 02 / 2019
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
#include"TFEL/Material/StationaryNonLinearHeatTransfer.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/StationaryNonLinearHeatTransfer-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::StationaryNonLinearHeatTransfer<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::StationaryNonLinearHeatTransfer<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::StationaryNonLinearHeatTransfer<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::StationaryNonLinearHeatTransfer<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::StationaryNonLinearHeatTransfer<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_author, "Thomas Helfer");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_date, "15 / 02 / 2019");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_description, "");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_mfront_ept, "StationaryNonLinearHeatTransfer");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, StationaryNonLinearHeatTransfer_src, "StationaryNonLinearHeatTransfer.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, StationaryNonLinearHeatTransfer_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, StationaryNonLinearHeatTransfer_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(2));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, StationaryNonLinearHeatTransfer_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("TemperatureGradient"));

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, StationaryNonLinearHeatTransfer_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(2));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, StationaryNonLinearHeatTransfer_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("HeatFlux"));

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nTangentOperatorBlocks, 4u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, StationaryNonLinearHeatTransfer_TangentOperatorBlocks, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS("HeatFlux",
"TemperatureGradient","HeatFlux","Temperature"));

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_BehaviourType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_BehaviourKinematic, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_UsableInPurelyImplicitResolution, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nMaterialProperties, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, StationaryNonLinearHeatTransfer_MaterialProperties, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nInternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, StationaryNonLinearHeatTransfer_InternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, StationaryNonLinearHeatTransfer_InternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, StationaryNonLinearHeatTransfer_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, StationaryNonLinearHeatTransfer_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nParameters, 4u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, StationaryNonLinearHeatTransfer_Parameters, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS("A",
"B","minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, StationaryNonLinearHeatTransfer_ParametersTypes, 4, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0,0));

MFRONT_EXPORT_SYMBOL(double, StationaryNonLinearHeatTransfer_A_ParameterDefaultValue, 0.0375);

MFRONT_EXPORT_SYMBOL(double, StationaryNonLinearHeatTransfer_B_ParameterDefaultValue, 0.0002165);

MFRONT_EXPORT_SYMBOL(double, StationaryNonLinearHeatTransfer_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, StationaryNonLinearHeatTransfer_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, StationaryNonLinearHeatTransfer_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, StationaryNonLinearHeatTransfer_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, StationaryNonLinearHeatTransfer_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
StationaryNonLinearHeatTransfer_setOutOfBoundsPolicy(const int p){
if(p==0){
StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "StationaryNonLinearHeatTransfer_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
StationaryNonLinearHeatTransfer_setParameter(const char *const key,const double value){
using tfel::material::StationaryNonLinearHeatTransferParametersInitializer;
auto& i = StationaryNonLinearHeatTransferParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int StationaryNonLinearHeatTransfer_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = StationaryNonLinearHeatTransfer<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy());
return r;
} // end of StationaryNonLinearHeatTransfer_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int StationaryNonLinearHeatTransfer_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = StationaryNonLinearHeatTransfer<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy());
return r;
} // end of StationaryNonLinearHeatTransfer_Axisymmetrical

MFRONT_SHAREDOBJ int StationaryNonLinearHeatTransfer_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = StationaryNonLinearHeatTransfer<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy());
return r;
} // end of StationaryNonLinearHeatTransfer_PlaneStrain

MFRONT_SHAREDOBJ int StationaryNonLinearHeatTransfer_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = StationaryNonLinearHeatTransfer<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy());
return r;
} // end of StationaryNonLinearHeatTransfer_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int StationaryNonLinearHeatTransfer_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = StationaryNonLinearHeatTransfer<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, StationaryNonLinearHeatTransfer_getOutOfBoundsPolicy());
return r;
} // end of StationaryNonLinearHeatTransfer_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

