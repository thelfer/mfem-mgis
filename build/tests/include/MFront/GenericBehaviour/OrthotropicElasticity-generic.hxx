/*!
* \file   OrthotropicElasticity-generic.hxx
* \brief  This file declares the umat interface for the OrthotropicElasticity behaviour law
* \author Thomas Helfer
* \date 10 / 03 / 11
*/

#ifndef LIB_GENERIC_ORTHOTROPICELASTICITY_HXX
#define LIB_GENERIC_ORTHOTROPICELASTICITY_HXX

#include"TFEL/Config/TFELConfig.hxx"
#include"MFront/GenericBehaviour/BehaviourData.h"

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

#ifdef __cplusplus
extern "C"{
#endif /* __cplusplus */

/*!
 * \brief rotate the gradients from the global frame to the material frame
 * \param[out] dest: gradients in the material frame
 * \param[in] src: gradients in the global frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of gradients from the global frame to the material frame
 * \param[out] dest: pointer to the gradients array in the material frame
 * \param[in] src: pointer to the gradients array in the global frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateArrayOfGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: thermodynamic forces in the global frame
 * \param[in] src: thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: array of thermodynamic forces in the global frame
 * \param[in] src: array of thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateArrayOfThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the tangent operator blocks from the  material frame to the global frame
 * \param[out] dest: tangent operator blocks in the global frame
 * \param[in] dest: tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of tangent operators blocks from the  * material frame to the global frame
 * \param[out] dest: array of tangent operator blocks in the global frame
 * \param[in] dest: array of tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the gradients from the global frame to the material frame
 * \param[out] dest: gradients in the material frame
 * \param[in] src: gradients in the global frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Axisymmetrical_rotateGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of gradients from the global frame to the material frame
 * \param[out] dest: pointer to the gradients array in the material frame
 * \param[in] src: pointer to the gradients array in the global frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Axisymmetrical_rotateArrayOfGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: thermodynamic forces in the global frame
 * \param[in] src: thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Axisymmetrical_rotateThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: array of thermodynamic forces in the global frame
 * \param[in] src: array of thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Axisymmetrical_rotateArrayOfThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the tangent operator blocks from the  material frame to the global frame
 * \param[out] dest: tangent operator blocks in the global frame
 * \param[in] dest: tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Axisymmetrical_rotateTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of tangent operators blocks from the  * material frame to the global frame
 * \param[out] dest: array of tangent operator blocks in the global frame
 * \param[in] dest: array of tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Axisymmetrical_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the gradients from the global frame to the material frame
 * \param[out] dest: gradients in the material frame
 * \param[in] src: gradients in the global frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_PlaneStrain_rotateGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of gradients from the global frame to the material frame
 * \param[out] dest: pointer to the gradients array in the material frame
 * \param[in] src: pointer to the gradients array in the global frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_PlaneStrain_rotateArrayOfGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: thermodynamic forces in the global frame
 * \param[in] src: thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_PlaneStrain_rotateThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: array of thermodynamic forces in the global frame
 * \param[in] src: array of thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_PlaneStrain_rotateArrayOfThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the tangent operator blocks from the  material frame to the global frame
 * \param[out] dest: tangent operator blocks in the global frame
 * \param[in] dest: tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_PlaneStrain_rotateTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of tangent operators blocks from the  * material frame to the global frame
 * \param[out] dest: array of tangent operator blocks in the global frame
 * \param[in] dest: array of tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_PlaneStrain_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the gradients from the global frame to the material frame
 * \param[out] dest: gradients in the material frame
 * \param[in] src: gradients in the global frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_GeneralisedPlaneStrain_rotateGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of gradients from the global frame to the material frame
 * \param[out] dest: pointer to the gradients array in the material frame
 * \param[in] src: pointer to the gradients array in the global frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_GeneralisedPlaneStrain_rotateArrayOfGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: thermodynamic forces in the global frame
 * \param[in] src: thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_GeneralisedPlaneStrain_rotateThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: array of thermodynamic forces in the global frame
 * \param[in] src: array of thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_GeneralisedPlaneStrain_rotateArrayOfThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the tangent operator blocks from the  material frame to the global frame
 * \param[out] dest: tangent operator blocks in the global frame
 * \param[in] dest: tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_GeneralisedPlaneStrain_rotateTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of tangent operators blocks from the  * material frame to the global frame
 * \param[out] dest: array of tangent operator blocks in the global frame
 * \param[in] dest: array of tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_GeneralisedPlaneStrain_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the gradients from the global frame to the material frame
 * \param[out] dest: gradients in the material frame
 * \param[in] src: gradients in the global frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Tridimensional_rotateGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of gradients from the global frame to the material frame
 * \param[out] dest: pointer to the gradients array in the material frame
 * \param[in] src: pointer to the gradients array in the global frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Tridimensional_rotateArrayOfGradients(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: thermodynamic forces in the global frame
 * \param[in] src: thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Tridimensional_rotateThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate the thermodynamic forces from the material  * frame to the global frame
 * \param[out] dest: array of thermodynamic forces in the global frame
 * \param[in] src: array of thermodynamic forces in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Tridimensional_rotateArrayOfThermodynamicForces(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

/*!
 * \brief rotate the tangent operator blocks from the  material frame to the global frame
 * \param[out] dest: tangent operator blocks in the global frame
 * \param[in] dest: tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Tridimensional_rotateTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const);

/*!
 * \brief rotate an array of tangent operators blocks from the  * material frame to the global frame
 * \param[out] dest: array of tangent operator blocks in the global frame
 * \param[in] dest: array of tangent operator blocks in the material frame
 * \param[in] rv: rotation matrix
 * \param[in] s: number of entry of the array to be treated
 */
MFRONT_SHAREDOBJ void OrthotropicElasticity_Tridimensional_rotateArrayOfTangentOperatorBlocks(mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_real* const, const mfront_gb_size_type);

MFRONT_SHAREDOBJ void
OrthotropicElasticity_setOutOfBoundsPolicy(const int);

MFRONT_SHAREDOBJ int
OrthotropicElasticity_setParameter(const char *const,const double);

/*!
 * \param[in,out] d: material data
 */
MFRONT_SHAREDOBJ int OrthotropicElasticity_AxisymmetricalGeneralisedPlaneStrain(mfront_gb_BehaviourData* const);

/*!
 * \param[in,out] d: material data
 */
MFRONT_SHAREDOBJ int OrthotropicElasticity_Axisymmetrical(mfront_gb_BehaviourData* const);

/*!
 * \param[in,out] d: material data
 */
MFRONT_SHAREDOBJ int OrthotropicElasticity_PlaneStrain(mfront_gb_BehaviourData* const);

/*!
 * \param[in,out] d: material data
 */
MFRONT_SHAREDOBJ int OrthotropicElasticity_GeneralisedPlaneStrain(mfront_gb_BehaviourData* const);

/*!
 * \param[in,out] d: material data
 */
MFRONT_SHAREDOBJ int OrthotropicElasticity_Tridimensional(mfront_gb_BehaviourData* const);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif /* LIB_GENERIC_ORTHOTROPICELASTICITY_HXX */
