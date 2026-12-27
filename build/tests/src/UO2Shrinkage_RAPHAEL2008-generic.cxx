/*!
* \file   UO2Shrinkage_RAPHAEL2008-generic.cxx
* \brief  This file implements the umat interface for the UO2Shrinkage_RAPHAEL2008 behaviour law
* \author F . Michel
* \date 02 / 2010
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
#include"TFEL/Material/UO2Shrinkage_RAPHAEL2008.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/UO2Shrinkage_RAPHAEL2008-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::UO2Shrinkage_RAPHAEL2008<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::UO2Shrinkage_RAPHAEL2008<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::UO2Shrinkage_RAPHAEL2008<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::UO2Shrinkage_RAPHAEL2008<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::UO2Shrinkage_RAPHAEL2008<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_author, "F . Michel");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_date, "02 / 2010");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_description, "ÉTUDE ET MODELISATION DE LA DENSIFICATION EN PILE DES\nOXYDES NUCLEAIRES UO2 ET MOX\nBOULORÉ Antoine\nPhD Thesis\n15 Mars 2001");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_mfront_ept, "UO2Shrinkage_RAPHAEL2008");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_unit_system, "");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_mfront_material, "UO2");

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, UO2Shrinkage_RAPHAEL2008_src, "UO2Shrinkage_RAPHAEL2008.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, UO2Shrinkage_RAPHAEL2008_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nMainVariables, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nGradients, 0u);

MFRONT_EXPORT_SYMBOL(const int *, UO2Shrinkage_RAPHAEL2008_GradientsTypes, nullptr);

MFRONT_EXPORT_SYMBOL(const char * const *, UO2Shrinkage_RAPHAEL2008_Gradients, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nThermodynamicForces, 0u);

MFRONT_EXPORT_SYMBOL(const int *, UO2Shrinkage_RAPHAEL2008_ThermodynamicForcesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(const char * const *, UO2Shrinkage_RAPHAEL2008_ThermodynamicForces, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nTangentOperatorBlocks, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, UO2Shrinkage_RAPHAEL2008_TangentOperatorBlocks, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_BehaviourType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_BehaviourKinematic, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_UsableInPurelyImplicitResolution, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nMaterialProperties, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, UO2Shrinkage_RAPHAEL2008_MaterialProperties, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nInternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, UO2Shrinkage_RAPHAEL2008_InternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Shrinkage"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, UO2Shrinkage_RAPHAEL2008_InternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nExternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, UO2Shrinkage_RAPHAEL2008_ExternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("BurnUp_AtPercent"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, UO2Shrinkage_RAPHAEL2008_ExternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nParameters, 3u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, UO2Shrinkage_RAPHAEL2008_Parameters, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS("ActivationTemperature",
"minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, UO2Shrinkage_RAPHAEL2008_ParametersTypes, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0));

MFRONT_EXPORT_SYMBOL(double, UO2Shrinkage_RAPHAEL2008_ActivationTemperature_ParameterDefaultValue, 750);

MFRONT_EXPORT_SYMBOL(double, UO2Shrinkage_RAPHAEL2008_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, UO2Shrinkage_RAPHAEL2008_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, UO2Shrinkage_RAPHAEL2008_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, UO2Shrinkage_RAPHAEL2008_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, UO2Shrinkage_RAPHAEL2008_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
UO2Shrinkage_RAPHAEL2008_setOutOfBoundsPolicy(const int p){
if(p==0){
UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "UO2Shrinkage_RAPHAEL2008_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
UO2Shrinkage_RAPHAEL2008_setParameter(const char *const key,const double value){
using tfel::material::UO2Shrinkage_RAPHAEL2008ParametersInitializer;
auto& i = UO2Shrinkage_RAPHAEL2008ParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int UO2Shrinkage_RAPHAEL2008_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = UO2Shrinkage_RAPHAEL2008<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy());
return r;
} // end of UO2Shrinkage_RAPHAEL2008_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int UO2Shrinkage_RAPHAEL2008_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = UO2Shrinkage_RAPHAEL2008<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy());
return r;
} // end of UO2Shrinkage_RAPHAEL2008_Axisymmetrical

MFRONT_SHAREDOBJ int UO2Shrinkage_RAPHAEL2008_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = UO2Shrinkage_RAPHAEL2008<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy());
return r;
} // end of UO2Shrinkage_RAPHAEL2008_PlaneStrain

MFRONT_SHAREDOBJ int UO2Shrinkage_RAPHAEL2008_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = UO2Shrinkage_RAPHAEL2008<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy());
return r;
} // end of UO2Shrinkage_RAPHAEL2008_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int UO2Shrinkage_RAPHAEL2008_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = UO2Shrinkage_RAPHAEL2008<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, UO2Shrinkage_RAPHAEL2008_getOutOfBoundsPolicy());
return r;
} // end of UO2Shrinkage_RAPHAEL2008_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

