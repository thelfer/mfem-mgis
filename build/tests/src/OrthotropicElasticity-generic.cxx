/*!
* \file   OrthotropicElasticity-generic.cxx
* \brief  This file implements the umat interface for the OrthotropicElasticity behaviour law
* \author Thomas Helfer
* \date 10 / 03 / 11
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
#include"TFEL/Material/OrthotropicElasticity.hxx"
#include"MFront/GenericBehaviour/GenericBehaviourTraits.hxx"
#include"MFront/GenericBehaviour/RotateTangentOperatorBlock.hxx"
#include"MFront/GenericBehaviour/Integrate.hxx"
#include"MFront/GenericBehaviour/OrthotropicElasticity-generic.hxx"

static tfel::material::OutOfBoundsPolicy&
OrthotropicElasticity_getOutOfBoundsPolicy(){
static auto policy = tfel::material::None;
return policy;
}

namespace mfront::gb{

template<>
struct GenericBehaviourTraits<tfel::material::OrthotropicElasticity<tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::OrthotropicElasticity<tfel::material::ModellingHypothesis::AXISYMMETRICAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::AXISYMMETRICAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::OrthotropicElasticity<tfel::material::ModellingHypothesis::PLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::PLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::OrthotropicElasticity<tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::GENERALISEDPLANESTRAIN;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

template<>
struct GenericBehaviourTraits<tfel::material::OrthotropicElasticity<tfel::material::ModellingHypothesis::TRIDIMENSIONAL, real, false>>{
static constexpr auto hypothesis = tfel::material::ModellingHypothesis::TRIDIMENSIONAL;
static constexpr auto N = tfel::material::ModellingHypothesisToSpaceDimension<hypothesis>::value;
static constexpr auto StensorSize = tfel::material::ModellingHypothesisToStensorSize<hypothesis>::value;
static constexpr auto TensorSize = tfel::material::ModellingHypothesisToTensorSize<hypothesis>::value;
};

} // end of namespace mfront::gb

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_author, "Thomas Helfer");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_date, "10 / 03 / 11");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_description, "");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_validator, "");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_build_id, "");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_mfront_ept, "OrthotropicElasticity");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_tfel_version, "5.2.0-dev");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_unit_system, "");

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_mfront_mkt, 1u);

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_mfront_interface, "Generic");

MFRONT_EXPORT_SYMBOL(const char*, OrthotropicElasticity_src, "OrthotropicElasticity.mfront");

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nModellingHypotheses, 5u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, OrthotropicElasticity_ModellingHypotheses, 5, MFRONT_EXPORT_ARRAY_ARGUMENTS("AxisymmetricalGeneralisedPlaneStrain",
"Axisymmetrical","PlaneStrain","GeneralisedPlaneStrain","Tridimensional"));

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nMainVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nGradients, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, OrthotropicElasticity_GradientsTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, OrthotropicElasticity_Gradients, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nThermodynamicForces, 1u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, OrthotropicElasticity_ThermodynamicForcesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(1));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, OrthotropicElasticity_ThermodynamicForces, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress"));

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nTangentOperatorBlocks, 2u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, OrthotropicElasticity_TangentOperatorBlocks, 2, MFRONT_EXPORT_ARRAY_ARGUMENTS("Stress",
"Strain"));

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_BehaviourType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_BehaviourKinematic, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_SymmetryType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_ElasticSymmetryType, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_api_version, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_TemperatureRemovedFromExternalStateVariables, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_UsableInPurelyImplicitResolution, 1u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nMaterialProperties, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, OrthotropicElasticity_MaterialProperties, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nInternalStateVariables, 1u);
MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, OrthotropicElasticity_InternalStateVariables, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS("EquivalentStrain"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, OrthotropicElasticity_InternalStateVariablesTypes, 1, MFRONT_EXPORT_ARRAY_ARGUMENTS(0));

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nExternalStateVariables, 0u);
MFRONT_EXPORT_SYMBOL(const char * const *, OrthotropicElasticity_ExternalStateVariables, nullptr);

MFRONT_EXPORT_SYMBOL(const int *, OrthotropicElasticity_ExternalStateVariablesTypes, nullptr);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nParameters, 11u);

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(const char *, OrthotropicElasticity_Parameters, 11, MFRONT_EXPORT_ARRAY_ARGUMENTS("YoungModulus1",
"YoungModulus2","YoungModulus3","PoissonRatio12","PoissonRatio23","PoissonRatio13",
"ShearModulus12","ShearModulus23","ShearModulus13","minimal_time_step_scaling_factor","maximal_time_step_scaling_factor"));

MFRONT_EXPORT_ARRAY_OF_SYMBOLS(int, OrthotropicElasticity_ParametersTypes, 11, MFRONT_EXPORT_ARRAY_ARGUMENTS(0,0,0,0,0,0,0,0,0,0,0));

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_YoungModulus1_ParameterDefaultValue, 78000000000);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_YoungModulus2_ParameterDefaultValue, 264233000000);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_YoungModulus3_ParameterDefaultValue, 332000000000);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_PoissonRatio12_ParameterDefaultValue, 0.13);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_PoissonRatio23_ParameterDefaultValue, 0.24);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_PoissonRatio13_ParameterDefaultValue, 0.18);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_ShearModulus12_ParameterDefaultValue, 48000000000);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_ShearModulus23_ParameterDefaultValue, 116418000000);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_ShearModulus13_ParameterDefaultValue, 78000000000);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_minimal_time_step_scaling_factor_ParameterDefaultValue, 0.1);

MFRONT_EXPORT_SYMBOL(double, OrthotropicElasticity_maximal_time_step_scaling_factor_ParameterDefaultValue, 1.7976931348623e+308);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_requiresStiffnessTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_requiresThermalExpansionCoefficientTensor, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nInitializeFunctions, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, OrthotropicElasticity_InitializeFunctions, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_nPostProcessings, 0u);

MFRONT_EXPORT_SYMBOL(const char * const *, OrthotropicElasticity_PostProcessings, nullptr);


MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_ComputesInternalEnergy, 0u);

MFRONT_EXPORT_SYMBOL(unsigned short, OrthotropicElasticity_ComputesDissipatedEnergy, 0u);

void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
const auto eto = tfel::math::stensor<1,mfront::gb::real>{src};
auto eto_view = tfel::math::StensorView<1,mfront::gb::real>(dest);
eto_view = tfel::math::change_basis(eto, r);
}

void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateArrayOfGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto eto = tfel::math::stensor<1,mfront::gb::real>{src + idx * 3};
auto eto_view = tfel::math::StensorView<1,mfront::gb::real>(dest + idx * 3);
eto_view = tfel::math::change_basis(eto, r);
}
}

void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
const auto sig = tfel::math::stensor<1,mfront::gb::real>{src};
auto sig_view = tfel::math::StensorView<1,mfront::gb::real>(dest);
sig_view = tfel::math::change_basis(sig, r);
}

void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateArrayOfThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto sig = tfel::math::stensor<1,mfront::gb::real>{src + idx * 3};
auto sig_view = tfel::math::StensorView<1,mfront::gb::real>(dest + idx * 3);
sig_view = tfel::math::change_basis(sig, r);
}
}

void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateTangentOperatorBlocks(mfront_gb_real* const dest,const mfront_gb_real* const src,const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
auto dsig_deto = tfel::math::st2tost2<1,mfront::gb::real>{};
std::copy(src, src + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<1,mfront::gb::real>(dest);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}

void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
auto dsig_deto = tfel::math::st2tost2<1,mfront::gb::real>{};
std::copy(src + idx * 9, src + idx * 9 + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<1,mfront::gb::real>(dest  + idx * 9);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}
}

void OrthotropicElasticity_Axisymmetrical_rotateGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
const auto eto = tfel::math::stensor<2,mfront::gb::real>{src};
auto eto_view = tfel::math::StensorView<2,mfront::gb::real>(dest);
eto_view = tfel::math::change_basis(eto, r);
}

void OrthotropicElasticity_Axisymmetrical_rotateArrayOfGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto eto = tfel::math::stensor<2,mfront::gb::real>{src + idx * 4};
auto eto_view = tfel::math::StensorView<2,mfront::gb::real>(dest + idx * 4);
eto_view = tfel::math::change_basis(eto, r);
}
}

void OrthotropicElasticity_Axisymmetrical_rotateThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
const auto sig = tfel::math::stensor<2,mfront::gb::real>{src};
auto sig_view = tfel::math::StensorView<2,mfront::gb::real>(dest);
sig_view = tfel::math::change_basis(sig, r);
}

void OrthotropicElasticity_Axisymmetrical_rotateArrayOfThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto sig = tfel::math::stensor<2,mfront::gb::real>{src + idx * 4};
auto sig_view = tfel::math::StensorView<2,mfront::gb::real>(dest + idx * 4);
sig_view = tfel::math::change_basis(sig, r);
}
}

void OrthotropicElasticity_Axisymmetrical_rotateTangentOperatorBlocks(mfront_gb_real* const dest,const mfront_gb_real* const src,const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
auto dsig_deto = tfel::math::st2tost2<2,mfront::gb::real>{};
std::copy(src, src + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<2,mfront::gb::real>(dest);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}

void OrthotropicElasticity_Axisymmetrical_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
auto dsig_deto = tfel::math::st2tost2<2,mfront::gb::real>{};
std::copy(src + idx * 16, src + idx * 16 + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<2,mfront::gb::real>(dest  + idx * 16);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}
}

void OrthotropicElasticity_PlaneStrain_rotateGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
const auto eto = tfel::math::stensor<2,mfront::gb::real>{src};
auto eto_view = tfel::math::StensorView<2,mfront::gb::real>(dest);
eto_view = tfel::math::change_basis(eto, r);
}

void OrthotropicElasticity_PlaneStrain_rotateArrayOfGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto eto = tfel::math::stensor<2,mfront::gb::real>{src + idx * 4};
auto eto_view = tfel::math::StensorView<2,mfront::gb::real>(dest + idx * 4);
eto_view = tfel::math::change_basis(eto, r);
}
}

void OrthotropicElasticity_PlaneStrain_rotateThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
const auto sig = tfel::math::stensor<2,mfront::gb::real>{src};
auto sig_view = tfel::math::StensorView<2,mfront::gb::real>(dest);
sig_view = tfel::math::change_basis(sig, r);
}

void OrthotropicElasticity_PlaneStrain_rotateArrayOfThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto sig = tfel::math::stensor<2,mfront::gb::real>{src + idx * 4};
auto sig_view = tfel::math::StensorView<2,mfront::gb::real>(dest + idx * 4);
sig_view = tfel::math::change_basis(sig, r);
}
}

void OrthotropicElasticity_PlaneStrain_rotateTangentOperatorBlocks(mfront_gb_real* const dest,const mfront_gb_real* const src,const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
auto dsig_deto = tfel::math::st2tost2<2,mfront::gb::real>{};
std::copy(src, src + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<2,mfront::gb::real>(dest);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}

void OrthotropicElasticity_PlaneStrain_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
auto dsig_deto = tfel::math::st2tost2<2,mfront::gb::real>{};
std::copy(src + idx * 16, src + idx * 16 + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<2,mfront::gb::real>(dest  + idx * 16);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}
}

void OrthotropicElasticity_GeneralisedPlaneStrain_rotateGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
const auto eto = tfel::math::stensor<2,mfront::gb::real>{src};
auto eto_view = tfel::math::StensorView<2,mfront::gb::real>(dest);
eto_view = tfel::math::change_basis(eto, r);
}

void OrthotropicElasticity_GeneralisedPlaneStrain_rotateArrayOfGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto eto = tfel::math::stensor<2,mfront::gb::real>{src + idx * 4};
auto eto_view = tfel::math::StensorView<2,mfront::gb::real>(dest + idx * 4);
eto_view = tfel::math::change_basis(eto, r);
}
}

void OrthotropicElasticity_GeneralisedPlaneStrain_rotateThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
const auto sig = tfel::math::stensor<2,mfront::gb::real>{src};
auto sig_view = tfel::math::StensorView<2,mfront::gb::real>(dest);
sig_view = tfel::math::change_basis(sig, r);
}

void OrthotropicElasticity_GeneralisedPlaneStrain_rotateArrayOfThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto sig = tfel::math::stensor<2,mfront::gb::real>{src + idx * 4};
auto sig_view = tfel::math::StensorView<2,mfront::gb::real>(dest + idx * 4);
sig_view = tfel::math::change_basis(sig, r);
}
}

void OrthotropicElasticity_GeneralisedPlaneStrain_rotateTangentOperatorBlocks(mfront_gb_real* const dest,const mfront_gb_real* const src,const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
auto dsig_deto = tfel::math::st2tost2<2,mfront::gb::real>{};
std::copy(src, src + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<2,mfront::gb::real>(dest);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}

void OrthotropicElasticity_GeneralisedPlaneStrain_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
auto dsig_deto = tfel::math::st2tost2<2,mfront::gb::real>{};
std::copy(src + idx * 16, src + idx * 16 + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<2,mfront::gb::real>(dest  + idx * 16);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}
}

void OrthotropicElasticity_Tridimensional_rotateGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
const auto eto = tfel::math::stensor<3,mfront::gb::real>{src};
auto eto_view = tfel::math::StensorView<3,mfront::gb::real>(dest);
eto_view = tfel::math::change_basis(eto, r);
}

void OrthotropicElasticity_Tridimensional_rotateArrayOfGradients(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return m;
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto eto = tfel::math::stensor<3,mfront::gb::real>{src + idx * 6};
auto eto_view = tfel::math::StensorView<3,mfront::gb::real>(dest + idx * 6);
eto_view = tfel::math::change_basis(eto, r);
}
}

void OrthotropicElasticity_Tridimensional_rotateThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
const auto sig = tfel::math::stensor<3,mfront::gb::real>{src};
auto sig_view = tfel::math::StensorView<3,mfront::gb::real>(dest);
sig_view = tfel::math::change_basis(sig, r);
}

void OrthotropicElasticity_Tridimensional_rotateArrayOfThermodynamicForces(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
const auto sig = tfel::math::stensor<3,mfront::gb::real>{src + idx * 6};
auto sig_view = tfel::math::StensorView<3,mfront::gb::real>(dest + idx * 6);
sig_view = tfel::math::change_basis(sig, r);
}
}

void OrthotropicElasticity_Tridimensional_rotateTangentOperatorBlocks(mfront_gb_real* const dest,const mfront_gb_real* const src,const mfront_gb_real* const rv){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
auto dsig_deto = tfel::math::st2tost2<3,mfront::gb::real>{};
std::copy(src, src + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<3,mfront::gb::real>(dest);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}

void OrthotropicElasticity_Tridimensional_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const dest, const mfront_gb_real* const src, const mfront_gb_real* const rv, const mfront_gb_size_type s){
const auto r = [&rv]() -> tfel::math::tmatrix<3,3,mfront::gb::real> {
auto m = tfel::math::tmatrix<3,3,mfront::gb::real>{};
tfel::fsalgo::copy<9u>::exe(rv,m.begin());
return tfel::math::transpose(m);
}();
for(mfront_gb_size_type idx=0; idx != s; ++idx){
auto dsig_deto = tfel::math::st2tost2<3,mfront::gb::real>{};
std::copy(src + idx * 36, src + idx * 36 + dsig_deto.size(), dsig_deto.begin());
auto dsig_deto_view = tfel::math::ST2toST2View<3,mfront::gb::real>(dest  + idx * 36);
dsig_deto_view = tfel::math::change_basis(dsig_deto,r);
}
}

MFRONT_SHAREDOBJ void
OrthotropicElasticity_setOutOfBoundsPolicy(const int p){
if(p==0){
OrthotropicElasticity_getOutOfBoundsPolicy() = tfel::material::None;
} else if(p==1){
OrthotropicElasticity_getOutOfBoundsPolicy() = tfel::material::Warning;
} else if(p==2){
OrthotropicElasticity_getOutOfBoundsPolicy() = tfel::material::Strict;
} else {
std::cerr << "OrthotropicElasticity_setOutOfBoundsPolicy: invalid argument\n";
}
}

MFRONT_SHAREDOBJ int
OrthotropicElasticity_setParameter(const char *const key,const double value){
using tfel::material::OrthotropicElasticityParametersInitializer;
auto& i = OrthotropicElasticityParametersInitializer::get();
try{
i.set(key,value);
} catch(std::runtime_error& e){
std::cerr << e.what() << std::endl;
return 0;
}
return 1;
}

MFRONT_SHAREDOBJ int OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN;
using Behaviour = OrthotropicElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, OrthotropicElasticity_getOutOfBoundsPolicy());
return r;
} // end of OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain

MFRONT_SHAREDOBJ int OrthotropicElasticity_Axisymmetrical(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::AXISYMMETRICAL;
using Behaviour = OrthotropicElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, OrthotropicElasticity_getOutOfBoundsPolicy());
return r;
} // end of OrthotropicElasticity_Axisymmetrical

MFRONT_SHAREDOBJ int OrthotropicElasticity_PlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::PLANESTRAIN;
using Behaviour = OrthotropicElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, OrthotropicElasticity_getOutOfBoundsPolicy());
return r;
} // end of OrthotropicElasticity_PlaneStrain

MFRONT_SHAREDOBJ int OrthotropicElasticity_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::GENERALISEDPLANESTRAIN;
using Behaviour = OrthotropicElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, OrthotropicElasticity_getOutOfBoundsPolicy());
return r;
} // end of OrthotropicElasticity_GeneralisedPlaneStrain

MFRONT_SHAREDOBJ int OrthotropicElasticity_Tridimensional(mfront_gb_BehaviourData* const d){
using namespace tfel::material;
using real = mfront::gb::real;
constexpr auto h = ModellingHypothesis::TRIDIMENSIONAL;
using Behaviour = OrthotropicElasticity<h,real,false>;
const auto r = mfront::gb::integrate<Behaviour>(*d, Behaviour::STANDARDTANGENTOPERATOR, OrthotropicElasticity_getOutOfBoundsPolicy());
return r;
} // end of OrthotropicElasticity_Tridimensional

#ifdef __cplusplus
}
#endif /* __cplusplus */

