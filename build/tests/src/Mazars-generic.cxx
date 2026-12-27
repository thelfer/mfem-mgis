/*!
* \file   Mazars-generic.cxx
* \brief  This file implements the umat interface for the Mazars behaviour law
* \author F . Hamon / jmp / th
* \date 25 06 2013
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
#include"TFEL/Material/Mazars.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/Mazars-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
Mazars_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::Mazars<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::Mazars<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::Mazars<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::Mazars<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::Mazars<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, Mazars_author, "F . Hamon / jmp / th");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_date, "25 06 2013");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_description, "Modèle d'endommagement de Mazars");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_mfront_ept, "Mazars");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, Mazars_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, Mazars_src, "Mazars.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, Mazars_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, Mazars_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, Mazars_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, Mazars_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, Mazars_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, Mazars_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_BehaviourType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_BehaviourKinematic, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_SymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_ElasticSymmetryType, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_UsableInPurelyImplicitResolution, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nMaterialProperties, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, Mazars_MaterialProperties, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nInternalStateVariables, 3u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, Mazars_InternalStateVariables, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS("Damage",
"Y","eeqcor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, Mazars_InternalStateVariablesTypes, 3, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0));

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, Mazars_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, Mazars_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nParameters, 10u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, Mazars_Parameters, 10, MFRONT_EXPORT_ARRAY_ARGUMENTS("YoungModulus",
"PoissonRatio","Ac","At","Bc","Bt",
"k","ed0","minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, Mazars_ParametersTypes, 10, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0,0,0,0,0,0,0,0));

MFRONT_EXPORT_SYMBOL(double, Mazars_YoungModulus_ParameterDefaultValue, 32000000000);

MFRONT_EXPORT_SYMBOL(double, Mazars_PoissonRatio_ParameterDefaultValue, 0.2);

MFRONT_EXPORT_SYMBOL(double, Mazars_Ac_ParameterDefaultValue, 1.15);

MFRONT_EXPORT_SYMBOL(double, Mazars_At_ParameterDefaultValue, 0.8);

MFRONT_EXPORT_SYMBOL(double, Mazars_Bc_ParameterDefaultValue, 1391.3);

MFRONT_EXPORT_SYMBOL(double, Mazars_Bt_ParameterDefaultValue, 10000);

MFRONT_EXPORT_SYMBOL(double, Mazars_k_ParameterDefaultValue, 0.7);

MFRONT_EXPORT_SYMBOL(double, Mazars_ed0_ParameterDefaultValue, 9.375e-05);

MFRONT_EXPORT_SYMBOL(double, Mazars_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, Mazars_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, Mazars_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, Mazars_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, Mazars_ComputesDissipatedEnergy, 0u);

MFRONT_SHAREDOBJ void
Mazars_setOutOfBoundsPolicy(const int p){
if(p==0){
Mazars_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
Mazars_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
Mazars_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "Mazars_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
Mazars_setParameter(const char *const key,const double value){
using tfel::material::MazarsParametersInitializer;
auto& i = MazarsParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int Mazars_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = Mazars<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, Mazars_getOutOfBoundsPolicy());
return r;
} // end of Mazars_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int Mazars_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = Mazars<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, Mazars_getOutOfBoundsPolicy());
return r;
} // end of Mazars_Axisymmetrical

MFRONT_SHAREDOBJ int Mazars_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = Mazars<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, Mazars_getOutOfBoundsPolicy());
return r;
} // end of Mazars_PlaneStrain

MFRONT_SHAREDOBJ int Mazars_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = Mazars<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, Mazars_getOutOfBoundsPolicy());
return r;
} // end of Mazars_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int Mazars_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = Mazars<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, Mazars_getOutOfBoundsPolicy());
return r;
} // end of Mazars_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

