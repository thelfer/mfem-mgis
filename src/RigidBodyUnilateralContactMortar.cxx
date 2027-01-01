/*!
 * \file   src/RigidBodyUnilateralContactMortar.cxx
 * \brief  This file implements the mortar discretization of the
 * `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   01/01/2027
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 *
 * The mortar discretization enforces the no-penetration condition weakly:
 * the gap is integrated over the boundary elements of the contacted
 * boundary, the slave surface, against piecewise smooth dual Lagrange
 * multiplier shape functions, instead of being collocated at the boundary
 * nodes. The dual shape functions are built element-wise from the
 * biorthogonality condition
 *
 * ```
 * int Phi_i N_j dA = delta_ij int N_j dA
 * ```
 *
 * which gives the element-local transformation `A_e = D_e M_e^{-1}`, where
 * `M_e` is the primal mass matrix and `D_e` the diagonal matrix of the
 * integrals of the primal shape functions, as described in Popp, Wohlmuth,
 * Gee and Wall, "Dual quadratic mortar finite element methods for 3D finite
 * deformation contact", SIAM J. Sci. Comput., 2012, and in the dual mortar
 * report of the bibliography. Each node of the contact boundary carries one
 * multiplier, as in the node-to-segment discretization: the candidate rows,
 * the active set and the enforcement machinery are the ones of
 * `RigidBodyUnilateralContact`, only the geometry of the rows and of their
 * right-hand side changes. See issue #553.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/fe.hpp>
#include <mfem/fem/eltrans.hpp>
#include <mfem/fem/intrules.hpp>
#include <mfem/linalg/densemat.hpp>
#include <TFEL/Math/General/IEEE754.hxx>
#include <TFEL/Math/tvector.hxx>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief absolute threshold under which a vector component is discarded
     * when the direction of a mortar row is built: it mirrors the constant
     * of the same name in RigidBodyUnilateralContact.cxx, which is used to
     * build the node-to-segment rows
     */
    constexpr const auto discarded_component_tolerance = real{1e-10};
    /*!
     * \brief tolerance under which the integrals of the dual shape functions
     * and the nodal weights of the dual basis are considered non positive:
     * they are checked against a small multiple of the element measure, so
     * that the check is relative to the size of the contact elements
     */
    constexpr const auto positivity_tolerance = real{1e-12};

    /*!
     * \brief invert a small dense matrix by Gauss-Jordan elimination with
     * partial pivoting
     * \param[in] a: the matrix to invert, square
     * \param[out] inva: its inverse
     * \throws std::runtime_error if the matrix is singular
     * \note mfem::CalcInverse handles matrices of size at most 3 x 3: the
     * element-local primal mass matrix is n_e x n_e, n_e being the number
     * of nodes of the boundary element, which is 4 for a first-order
     * quadrilateral face of a three dimensional mesh and larger for
     * higher-order boundary elements, see buildMortarContactElementData
     */
    void invertSmallDenseMatrix(const mfem::DenseMatrix& a,
                                mfem::DenseMatrix& inva) {
      const auto n = a.Height();
      if (n != a.Width()) {
        raise(
            "RigidBodyUnilateralContact: the matrix to invert shall be square");
      }
      // the augmented matrix [a | I]
      mfem::DenseMatrix aug(n, 2 * n);
      for (int i = 0; i != n; ++i) {
        for (int j = 0; j != n; ++j) {
          aug(i, j) = a(i, j);
          aug(i, n + j) = (i == j) ? real{1} : real{};
        }
      }
      for (int c = 0; c != n; ++c) {
        // partial pivoting: the row with the largest entry in the column is
        // swapped to the pivot row
        int p = c;
        for (int i = c + 1; i != n; ++i) {
          if (std::abs(aug(i, c)) > std::abs(aug(p, c))) {
            p = i;
          }
        }
        if (p != c) {
          for (int j = 0; j != 2 * n; ++j) {
            std::swap(aug(c, j), aug(p, j));
          }
        }
        const auto pivot = aug(c, c);
        if (pivot == real{}) {
          raise(
              "RigidBodyUnilateralContact: the mass matrix of a contact "
              "element is singular: the boundary element is degenerate");
        }
        for (int j = 0; j != 2 * n; ++j) {
          aug(c, j) /= pivot;
        }
        for (int i = 0; i != n; ++i) {
          if (i == c) {
            continue;
          }
          const auto f = aug(i, c);
          if (f == real{}) {
            continue;
          }
          for (int j = 0; j != 2 * n; ++j) {
            aug(i, j) -= f * aug(c, j);
          }
        }
      }
      for (int i = 0; i != n; ++i) {
        for (int j = 0; j != n; ++j) {
          inva(i, j) = aug(i, n + j);
        }
      }
    }

    /*!
     * \brief check that a boundary element geometry supports the mortar
     * quadrature
     * \param[in] gt: geometry type of the boundary element
     * \throws std::runtime_error if the geometry is not supported
     */
    void checkMortarGeometry(mfem::Geometry::Type gt) {
      switch (gt) {
        case mfem::Geometry::SEGMENT:
        case mfem::Geometry::TRIANGLE:
        case mfem::Geometry::SQUARE:
          return;
        default:
          raise(
              "RigidBodyUnilateralContact: the mortar discretization does "
              "not support " +
              std::string{mfem::Geometry::Name[gt]} + " boundary elements");
      }
    }  // end of checkMortarGeometry

    /*!
     * \brief orthonormal tangent basis of the contact plane: this mirrors the
     * helper of the same name in RigidBodyUnilateralContact.cxx, which is not
     * shared across translation units: t1 (and t2 in three dimensions) span
     * the plane orthogonal to the unit contact normal n_r, the basis being
     * deterministic and smooth in n_r, so that the tangent field built at the
     * quadrature points is consistent across the contact elements
     * \param[in] n_r: unit contact normal
     * \param[in] dim: spatial dimension
     * \param[out] t1: first tangent direction
     * \param[out] t2: second tangent direction, three dimensions only
     */
    void computeTangentBasis(const mfem::Vector& n_r,
                             const int dim,
                             mfem::Vector& t1,
                             mfem::Vector& t2) {
      t1.SetSize(dim);
      t2.SetSize(dim);
      if (dim == 2) {
        t1[0] = -n_r[1];
        t1[1] = n_r[0];
        return;
      }
      auto m = 0;
      auto smallest = std::abs(n_r[0]);
      for (int k = 1; k != 3; ++k) {
        if (std::abs(n_r[k]) < smallest) {
          smallest = std::abs(n_r[k]);
          m = k;
        }
      }
      // t1 = normalize(e_m x n_r)
      mfem::Vector e(dim);
      e = 0.0;
      e[m] = 1.0;
      t1[0] = e[1] * n_r[2] - e[2] * n_r[1];
      t1[1] = e[2] * n_r[0] - e[0] * n_r[2];
      t1[2] = e[0] * n_r[1] - e[1] * n_r[0];
      const auto n1 = t1.Norml2();
      if (n1 > real{}) {
        t1 *= 1.0 / n1;
      }
      // t2 = n_r x t1
      t2[0] = n_r[1] * t1[2] - n_r[2] * t1[1];
      t2[1] = n_r[2] * t1[0] - n_r[0] * t1[2];
      t2[2] = n_r[0] * t1[1] - n_r[1] * t1[0];
    }  // end of computeTangentBasis

  }  // end of anonymous namespace

  void RigidBodyUnilateralContact::buildMortarContactElements(
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& boundary_attributes) {
    // the contact elements are built from the boundary elements of the mesh:
    // in parallel computations they are the boundary elements owned by the
    // process, and the degrees of freedom of the element nodes are numbered in
    // the global true degree of freedom numbering, the prefix sum of the local
    // true sizes in process order: a node owned by another process is not a
    // candidate row here, but the contribution of the element to its row is
    // sent to the owning process, see exchangeMortarRemoteContributions. The
    // node-to-segment discretization does not use the contact elements
#ifdef MFEM_USE_MPI
    if (fed.describesAParallelComputation()) {
      this->buildMortarContactElementsParallel(fed, boundary_attributes);
      return;
    }
#endif /* MFEM_USE_MPI */
    this->buildMortarContactElementsSequential(fed, boundary_attributes);
  }  // end of RigidBodyUnilateralContact::buildMortarContactElements

  RigidBodyUnilateralContact::MortarContactElement
  RigidBodyUnilateralContact::buildMortarContactElementData(
      const mfem::Mesh& mesh,
      const int i,
      mfem::ElementTransformation& tr,
      const mfem::FiniteElement& be,
      const std::vector<std::vector<int>>& dofs,
      const std::vector<int>& rows) {
    // builds one contact element of the mortar discretization: the quadrature,
    // the element-local primal mass matrix and the dual basis transformation
    // A_e = D_e M_e^{-1}, see the documentation of the nested structure. The
    // degrees of freedom and the candidate rows of the element nodes are
    // resolved by the caller, in the numbering of the caller: local and global
    // numberings are merged in sequential computations
    checkMortarGeometry(mesh.GetBdrElementGeometry(i));
    const auto dim = mesh.SpaceDimension();
    const auto n_e = static_cast<int>(dofs.size());
    if (n_e != be.GetNodes().Size()) {
      raise(
          "RigidBodyUnilateralContact: the mortar discretization found "
          "a boundary element whose degrees of freedom do not match its "
          "finite element nodes");
    }
    const auto order = be.GetOrder();
    // the quadrature integrates the polynomials of the element-local mass
    // matrices exactly and the non polynomial gap integrands to the order
    // of the dual basis, see the dual mortar report of the bibliography
    const auto& rule =
        mfem::IntRules.Get(mesh.GetBdrElementGeometry(i), 2 * order + 2);
    auto element = MortarContactElement{};
    element.bdr_index = i;
    element.sigma = real{};
    element.dofs = dofs;
    element.rows = rows;
    element.quadrature_points.reserve(rule.Size());
    element.quadrature_weights.reserve(rule.Size());
    element.shape.reserve(rule.Size() * n_e);
    element.shape_integrals.assign(n_e, real{});
    // the reference positions of the quadrature points, their reference
    // surface measures and the values of the primal shape functions
    auto x = mfem::Vector(dim);
    auto shape = mfem::Vector(n_e);
    auto zero = mfem::Vector(dim);
    zero = 0.;
    for (int q = 0; q != rule.Size(); ++q) {
      const auto& ip = rule[q];
      tr.SetIntPoint(&ip);
      tr.Transform(ip, x);
      element.quadrature_points.push_back(x);
      // the quadrature weight is the rule weight times the absolute value
      // of the Jacobian determinant: the reference surface measure
      element.quadrature_weights.push_back(ip.weight * tr.Weight());
      be.CalcShape(ip, shape);
      for (int j = 0; j != n_e; ++j) {
        element.shape.push_back(shape[j]);
        element.shape_integrals[j] += ip.weight * tr.Weight() * shape[j];
      }
    }
    // the element-local primal mass matrix and the dual basis
    // transformation A_e = D_e M_e^{-1}: the biorthogonality condition
    // int Phi_i N_j = delta_ij int N_j gives A_e M_e = D_e, D_e being the
    // diagonal matrix of the integrals of the primal shape functions
    auto mass = mfem::DenseMatrix(n_e, n_e);
    for (int k = 0; k != n_e; ++k) {
      for (int j = 0; j != n_e; ++j) {
        auto v = real{};
        for (int q = 0; q != rule.Size(); ++q) {
          v += element.quadrature_weights[q] * element.shape[q * n_e + k] *
               element.shape[q * n_e + j];
        }
        mass(k, j) = v;
      }
    }
    auto mass_inv = mfem::DenseMatrix(n_e, n_e);
    // mfem::CalcInverse handles matrices of size at most 3 x 3: the mass
    // matrix is n_e x n_e, n_e being the number of nodes of the boundary
    // element, which is 4 for a first-order quadrilateral face of a three
    // dimensional mesh and larger for higher-order boundary elements: the
    // inverse is computed by Gauss-Jordan elimination with partial pivoting,
    // see invertSmallDenseMatrix
    invertSmallDenseMatrix(mass, mass_inv);
    element.transformation.assign(n_e * n_e, real{});
    for (int k = 0; k != n_e; ++k) {
      for (int j = 0; j != n_e; ++j) {
        // A_ik = D_kk M^{-1}_kj: the diagonal of D_e scales the rows
        element.transformation[k * n_e + j] =
            element.shape_integrals[k] * mass_inv(k, j);
      }
    }
    // the values of the dual shape functions at the quadrature points:
    // Phi_i(xi_q) = sum_k A_ik N_k(xi_q). They drive the assembly of the
    // rows and of the weighted gaps: the row of the multiplier node `i`
    // reads int Phi_i n_r dA and its columns are int Phi_i N_k n_r dA
    element.dual_shape.assign(rule.Size() * n_e, real{});
    for (int i = 0; i != n_e; ++i) {
      for (int q = 0; q != rule.Size(); ++q) {
        auto v = real{};
        for (int k = 0; k != n_e; ++k) {
          v += element.transformation[i * n_e + k] *
               element.shape[q * n_e + k];
        }
        element.dual_shape[i * rule.Size() + q] = v;
      }
    }
    element.quadrature_normals.assign(rule.Size(), zero);
    return element;
  }  // end of RigidBodyUnilateralContact::buildMortarContactElementData

  void RigidBodyUnilateralContact::buildMortarContactElementsSequential(
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& boundary_attributes) {
    // this method is called in sequential computations only: the parallel
    // counterpart is buildMortarContactElementsParallel, and the contact
    // elements are built from the sequential mesh and the sequential finite
    // element space
    auto& mesh = fed.getMesh<false>();
    auto& fes = fed.getFiniteElementSpace<false>();
    // map from the first true degree of freedom of a candidate node to its
    // row: the candidate rows are the contacted nodes, ordered as the blocks
    // of the normal constraints, see the constructor
    auto first_dof_to_row = std::map<int, int>{};
    for (std::size_t r = 0; r != this->row_dofs.size(); ++r) {
      first_dof_to_row[this->row_dofs[r][0]] = static_cast<int>(r);
    }
    this->mortar_contact_elements.clear();
    this->row_mortar_elements.clear();
    this->row_mortar_elements.resize(this->row_dofs.size());
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      const auto att = static_cast<size_type>(mesh.GetBdrAttribute(i));
      if (std::find(boundary_attributes.begin(), boundary_attributes.end(),
                    att) == boundary_attributes.end()) {
        continue;
      }
      auto* const tr = fes.GetBdrElementTransformation(i);
      const auto* const be = fes.GetBE(i);
      if (be->GetRangeType() != mfem::FiniteElement::SCALAR) {
        raise(
            "RigidBodyUnilateralContact: the mortar discretization requires "
            "a scalar trace finite element on the contacted boundary");
      }
      auto dofs = mfem::Array<int>{};
      fes.GetBdrElementDofs(i, dofs);
      const auto dim = mesh.SpaceDimension();
      const auto n_e = dofs.Size();
      auto node_dofs = std::vector<std::vector<int>>(n_e);
      auto rows = std::vector<int>(n_e);
      // in sequential computations the global and the local numberings are
      // merged: every node of a contact element is a candidate row
      for (int j = 0; j != n_e; ++j) {
        for (int d = 0; d != dim; ++d) {
          node_dofs[j].push_back(fes.DofToVDof(dofs[j], d));
        }
        const auto it = first_dof_to_row.find(node_dofs[j][0]);
        if (it == first_dof_to_row.end()) {
          raise(
              "RigidBodyUnilateralContact: the mortar discretization found "
              "a node of a contact element which is not a candidate row");
        }
        rows[j] = it->second;
      }
      this->mortar_contact_elements.push_back(
          this->buildMortarContactElementData(mesh, i, *tr, *be, node_dofs,
                                              rows));
      const auto e = static_cast<int>(this->mortar_contact_elements.size()) - 1;
      for (std::size_t j = 0; j != this->mortar_contact_elements[e].rows.size();
           ++j) {
        this->row_mortar_elements[this->mortar_contact_elements[e].rows[j]]
            .emplace_back(e, static_cast<int>(j));
      }
    }
    if (this->mortar_contact_elements.empty()) {
      raise(
          "RigidBodyUnilateralContact: the mortar discretization found no "
          "boundary element on the contacted boundaries");
    }
  }  // end of RigidBodyUnilateralContact::buildMortarContactElementsSequential

#ifdef MFEM_USE_MPI
  void RigidBodyUnilateralContact::buildMortarContactElementsParallel(
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& boundary_attributes) {
    // the contact elements are the boundary elements owned by the process:
    // their degrees of freedom are numbered in the global true degree of
    // freedom numbering, the prefix sum of the local true sizes in process
    // order. A node owned by another process is not a candidate row here: its
    // row is owned by the process owning it, which receives the reference data
    // of the element, see exchangeMortarContactElements. The contact elements
    // owned by this process are the first n_local_contact_elements ones: the
    // received elements are appended to mortar_contact_elements by
    // exchangeMortarContactElements
    auto& mesh = fed.getMesh<true>();
    auto& fes = fed.getFiniteElementSpace<true>();
    const auto comm = fes.GetComm();
    auto rank = 0;
    auto size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    // the global true degree of freedom numbering: the prefix sum of the
    // local true sizes in process order, the one assumed by the enforcement,
    // see issue #572
    const auto ltdof = static_cast<int>(fes.GetTrueVSize());
    auto local_sizes = std::vector<int>(static_cast<std::size_t>(size), 0);
    MPI_Allgather(&ltdof, 1, MPI_INT, local_sizes.data(), 1, MPI_INT, comm);
    this->true_dof_offsets_local.assign(static_cast<std::size_t>(size), 0LL);
    for (auto p = 1; p != size; ++p) {
      this->true_dof_offsets_local[static_cast<std::size_t>(p)] =
          this->true_dof_offsets_local[static_cast<std::size_t>(p - 1)] +
          local_sizes[static_cast<std::size_t>(p - 1)];
    }
    this->true_dof_end_local =
        this->true_dof_offsets_local[static_cast<std::size_t>(size - 1)] +
        local_sizes[static_cast<std::size_t>(size - 1)];
    const auto offset =
        this->true_dof_offsets_local[static_cast<std::size_t>(rank)];
    this->true_dof_offset_local = offset;
    // map from the first local true degree of freedom of a candidate node to
    // its row: the candidate rows are the contacted nodes owned by the
    // process, ordered as the blocks of the normal constraints, see the
    // constructor
    auto first_dof_to_row = std::map<int, int>{};
    for (std::size_t r = 0; r != this->row_dofs.size(); ++r) {
      first_dof_to_row[this->row_dofs[r][0]] = static_cast<int>(r);
    }
    // map from the global true degree of freedom of the first component of a
    // candidate node to its row: it locates the row receiving a received
    // contact element, see exchangeMortarContactElements
    this->mortar_row_of_global_dof.clear();
    for (std::size_t r = 0; r != this->row_dofs.size(); ++r) {
      this->mortar_row_of_global_dof[static_cast<int>(offset) +
                                     this->row_dofs[r][0]] =
          static_cast<int>(r);
    }
    this->mortar_contact_elements.clear();
    this->row_mortar_elements.clear();
    this->row_mortar_elements.resize(this->row_dofs.size());
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      const auto att = static_cast<size_type>(mesh.GetBdrAttribute(i));
      if (std::find(boundary_attributes.begin(), boundary_attributes.end(),
                    att) == boundary_attributes.end()) {
        continue;
      }
      auto* const tr = fes.GetBdrElementTransformation(i);
      const auto* const be = fes.GetBE(i);
      if (be->GetRangeType() != mfem::FiniteElement::SCALAR) {
        raise(
            "RigidBodyUnilateralContact: the mortar discretization requires "
            "a scalar trace finite element on the contacted boundary");
      }
      auto dofs = mfem::Array<int>{};
      fes.GetBdrElementDofs(i, dofs);
      const auto dim = mesh.SpaceDimension();
      const auto n_e = dofs.Size();
      auto node_dofs = std::vector<std::vector<int>>(n_e);
      auto rows = std::vector<int>(n_e, -1);
      for (int j = 0; j != n_e; ++j) {
        for (int d = 0; d != dim; ++d) {
          // the global true degree of freedom: GetGlobalTDofNumber returns
          // the prefix sum of the local true sizes plus the local true degree
          // of freedom, as assumed by the enforcement, see issue #572
          node_dofs[j].push_back(static_cast<int>(
              fes.GetGlobalTDofNumber(fes.DofToVDof(dofs[j], d))));
        }
        // the first true degree of freedom of the node: negative if the
        // process does not own the node, as in buildNormalConstraints. An
        // owned node is a candidate row; a node owned by another process has
        // no row here: its row is owned by the process owning it, which
        // receives this element, see exchangeMortarContactElements
        const auto local_first =
            fes.GetLocalTDofNumber(fes.DofToVDof(dofs[j], 0));
        if (local_first >= 0) {
          const auto it = first_dof_to_row.find(local_first);
          if (it == first_dof_to_row.end()) {
            raise(
                "RigidBodyUnilateralContact: the mortar discretization found "
                "a node of a contact element which is not a candidate row");
          }
          rows[j] = it->second;
        }
      }
      this->mortar_contact_elements.push_back(
          this->buildMortarContactElementData(mesh, i, *tr, *be, node_dofs,
                                              rows));
      const auto e = static_cast<int>(this->mortar_contact_elements.size()) - 1;
      for (std::size_t j = 0; j != this->mortar_contact_elements[e].rows.size();
           ++j) {
        const auto r = this->mortar_contact_elements[e].rows[j];
        if (r >= 0) {
          this->row_mortar_elements[r].emplace_back(e, static_cast<int>(j));
        }
      }
    }
    // NOTE: in parallel computations, a process may own no contact boundary
    // element: the check of the sequential builder does not apply, the process
    // still owns the candidate rows it receives contributions for
    this->n_local_contact_elements = this->mortar_contact_elements.size();
  }  // end of RigidBodyUnilateralContact::buildMortarContactElementsParallel
#endif /* MFEM_USE_MPI */

  bool RigidBodyUnilateralContact::orientMortarElements(Context& ctx,
                                                        const bool orient,
                                                        const real t) noexcept {
    // the orientation factor of each contact element is fixed by the normal
    // of the rigid body outer surface at its center, as for the
    // node-to-segment rows: the sign of the implicit surface is free when
    // the normal of the rigid body is not known to be outward
    try {
      for (auto& element : this->mortar_contact_elements) {
        // the center of the element is the average of its quadrature points,
        // which is its centroid for the affine maps
        auto x_c = mfem::Vector(this->mesh_dimension);
        x_c = 0.0;
        for (const auto& x : element.quadrature_points) {
          for (int d = 0; d != this->mesh_dimension; ++d) {
            x_c[d] += x[d];
          }
        }
        const auto n_q = static_cast<real>(element.quadrature_points.size());
        for (int d = 0; d != this->mesh_dimension; ++d) {
          x_c[d] /= n_q;
        }
        auto n = mfem::Vector(this->mesh_dimension);
        if (this->mesh_dimension == 2) {
          const Point<2> n2 = this->rigid_body->normal(
              tfel::math::makeTVector2D(x_c[0], x_c[1]), t);
          for (int d = 0; d != 2; ++d) {
            n[d] = n2[d];
          }
        } else {
          const Point<3> n3 = this->rigid_body->normal(
              tfel::math::makeTVector3D(x_c[0], x_c[1], x_c[2]), t);
          for (int d = 0; d != 3; ++d) {
            n[d] = n3[d];
          }
        }
        const auto n_norm = static_cast<real>(n * n);
        if (!std::isfinite(n_norm) ||
            (tfel::math::ieee754::fpclassify(n_norm) == FP_ZERO)) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::orientMortarElements: the normal "
              "of the rigid body outer surface vanishes at one of the contact "
              "elements");
          return false;
        }
        if (!orient) {
          // the normal of the rigid body is outward and the distance is
          // positive outside the body: the orientation factor is the one of
          // the node-to-segment rows for a known outward normal
          element.sigma = -1.0;
          continue;
        }
        // the normal of the elastic boundary at the element is the average of
        // the boundary normals of its nodes: the normal of the rigid body
        // outer surface is oriented with it, which makes the initial gap
        // positive. In parallel computations, the nodes owned by the other
        // processes have no local boundary normal: they are skipped, and the
        // orientation is decided with the local nodes, the normal of a
        // consistently oriented boundary pointing the same way at all its
        // nodes
        auto n_b = mfem::Vector(this->mesh_dimension);
        n_b = 0.0;
        for (const auto r : element.rows) {
          if (r < 0) {
            continue;
          }
          for (int d = 0; d != this->mesh_dimension; ++d) {
            n_b[d] += this->row_boundary_normals[r][d];
          }
        }
        auto dot = real{};
        for (int d = 0; d != this->mesh_dimension; ++d) {
          dot += n[d] * n_b[d];
        }
        if (tfel::math::ieee754::fpclassify(dot) == FP_ZERO) {
          // the boundary normals of the local nodes vanish: the element has
          // no node owned by this process, or its normal is orthogonal to the
          // rigid body normal. The orientation factor is then the one of a
          // known outward normal, the distance being positive outside the
          // body
          if (tfel::math::ieee754::fpclassify(static_cast<real>(n_b * n_b)) !=
              FP_ZERO) {
            std::ignore = ctx.registerErrorMessage(
                "RigidBodyUnilateralContact::orientMortarElements: the normal "
                "of the rigid body outer surface is orthogonal to the normal of "
                "the elastic boundary at one of the contact elements");
            return false;
          }
          element.sigma = -1.0;
          continue;
        }
        element.sigma = dot > 0.0 ? 1.0 : -1.0;
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::orientMortarElements

  bool RigidBodyUnilateralContact::computeMortarQuadrature(
      Context& ctx,
      const real t,
      const mfem::Vector* u,
      const bool rebuild_rows,
      std::unique_ptr<mfem::SparseMatrix>& new_matrix,
      std::vector<mfem::Vector>& new_normals,
      std::vector<real>& new_gaps,
      real& normal_change,
      real& gap_change) noexcept {
    // the quadrature pass evaluates the rigid body outer surface at the
    // quadrature points of the contact elements, at the reference position
    // of the points if `u` is null, else at their deformed position, and
    // assembles the weighted rows and the weighted gaps of the mortar
    // discretization: the row of the candidate node `i` reads
    // `sum_e int_e Phi_i n_r dA` and its right-hand side the weighted gap
    // `sum_e int_e Phi_i g_n dA`, the dual shape functions being
    // `Phi_i = sum_k A_ik N_k`, see the class documentation and issue #553.
    // The updated quadrature normals are kept aside and committed on success
    // only, so that a failure leaves the elements unchanged, as in the A33
    // audit finding. In parallel computations, the contact elements are owned
    // by the process and the degrees of freedom of their nodes are numbered
    // in the global true degree of freedom numbering: the contributions of
    // the elements to the rows of the nodes owned by the other processes are
    // sent to the owning processes, see exchangeMortarRemoteContributions,
    // and the full rows are accumulated in row_full_entries, the candidate
    // matrix holding the local columns only
    const auto n_rows = static_cast<int>(this->row_scales.size());
#ifdef MFEM_USE_MPI
    const auto parallel = (this->comm != MPI_COMM_NULL);
#else
    const auto parallel = false;
#endif /* MFEM_USE_MPI */
    try {
      // the accumulated row directions and row gaps of the candidate rows
      auto row_normals_acc =
          std::vector<mfem::Vector>(n_rows, mfem::Vector(this->mesh_dimension));
      for (auto& v : row_normals_acc) {
        v = 0.0;
      }
      auto row_gaps_acc = std::vector<real>(n_rows, real{});
      auto new_quadrature_normals = std::vector<std::vector<mfem::Vector>>{};
      new_quadrature_normals.reserve(this->mortar_contact_elements.size());
      auto matrix = rebuild_rows ? std::make_unique<mfem::SparseMatrix>(
                                       n_rows, this->true_vsize)
                                 : std::unique_ptr<mfem::SparseMatrix>{};
      normal_change = real{};
      gap_change = real{};
      if (parallel) {
        // the full rows are refilled at each pass: the row of a node is
        // computed by the process owning the node, from all the contact
        // elements containing it, which are in mortar_contact_elements (the
        // owned ones followed by the received ones, see
        // exchangeMortarContactElements)
        this->row_full_entries.assign(static_cast<std::size_t>(n_rows), {});
      }
      // a failure during the evaluation of the elements is recorded and
      // detected on all the processes before the exchange, else the processes
      // which fail would skip the collective exchange of the others
      auto local_ok = true;
      for (auto& element : this->mortar_contact_elements) {
        const auto n_e = static_cast<int>(element.rows.size());
        const auto n_q = static_cast<int>(element.quadrature_points.size());
        new_quadrature_normals.push_back(element.quadrature_normals);
        auto& q_normals = new_quadrature_normals.back();
        // the quadrature data of the element: the gap at the quadrature
        // points, and the oriented normal if the rows are rebuilt
        auto gaps_q = std::vector<real>(n_q);
        auto zero = mfem::Vector(this->mesh_dimension);
        zero = 0.0;
        auto normals_q = std::vector<mfem::Vector>(n_q, zero);
        auto x = mfem::Vector(this->mesh_dimension);
        for (int q = 0; q != n_q; ++q) {
          // the position of the quadrature point: reference position, or
          // deformed position at the current estimate of the unknowns. In
          // parallel computations the degrees of freedom owned by the other
          // processes are read from the gathered estimate, see
          // syncMortarRemoteData
          for (int d = 0; d != this->mesh_dimension; ++d) {
            x[d] = element.quadrature_points[q][d];
            if (u != nullptr) {
              for (int j = 0; j != n_e; ++j) {
                const auto value =
                    parallel ? this->mortarDofValue(element.dofs[j][d], *u)
                             : (*u)[element.dofs[j][d]];
                x[d] += element.shape[q * n_e + j] * value;
              }
            }
          }
          auto dist = real{};
          if (this->mesh_dimension == 2) {
            dist = this->rigid_body->distance(
                tfel::math::makeTVector2D(x[0], x[1]), t);
          } else {
            dist = this->rigid_body->distance(
                tfel::math::makeTVector3D(x[0], x[1], x[2]), t);
          }
          if (!std::isfinite(dist)) {
            std::ignore = ctx.registerErrorMessage(
                "RigidBodyUnilateralContact::computeMortarQuadrature: the "
                "signed distance to the rigid body outer surface is not "
                "finite at one of the quadrature points of the contact "
                "elements");
            local_ok = false;
            break;
          }
          // the physical gap at the quadrature point: positive as long as
          // the contact does not penetrate
          gaps_q[q] = -element.sigma * dist;
          if (rebuild_rows) {
            // the normal of the rigid body outer surface at the quadrature
            // point, oriented as `sigma n / |n|`. The previous value is kept
            // where the normal is undefined, as for the node-to-segment
            // normals: the indenter centre crossing a quadrature point at
            // deep indentation
            mfem::Vector n(this->mesh_dimension);
            if (this->mesh_dimension == 2) {
              const Point<2> n2 = this->rigid_body->normal(
                  tfel::math::makeTVector2D(x[0], x[1]), t);
              for (int d = 0; d != 2; ++d) {
                n[d] = n2[d];
              }
            } else {
              const Point<3> n3 = this->rigid_body->normal(
                  tfel::math::makeTVector3D(x[0], x[1], x[2]), t);
              for (int d = 0; d != 3; ++d) {
                n[d] = n3[d];
              }
            }
            const auto n_norm = static_cast<real>(n * n);
            if (std::isfinite(n_norm) &&
                (tfel::math::ieee754::fpclassify(n_norm) != FP_ZERO)) {
              const auto inv = static_cast<real>(1.0 / std::sqrt(n_norm));
              for (int d = 0; d != this->mesh_dimension; ++d) {
                n[d] = element.sigma * n[d] * inv;
              }
              q_normals[q] = n;
            } else {
              n = q_normals[q];
            }
            normals_q[q] = n;
          }
        }
        if (!local_ok) {
          break;
        }
        // the contributions of the element to the rows of its nodes: the row
        // of the local multiplier node `i` is int Phi_i n_r dA, its columns
        // are int Phi_i N_k n_r dA and its right-hand side int Phi_i g_n dA,
        // Phi_i = sum_k A_ik N_k being the dual shape function. For a
        // constant normal, the biorthogonality condition collapses the row
        // to the nodal row int Phi_i dA n at the degrees of freedom of the
        // node, as in the node-to-segment discretization
        for (int i = 0; i != n_e; ++i) {
          const auto r = element.rows[i];
          auto v = zero;
          auto g_i = real{};
          // int Phi_i N_k n_r dA, ordered by node then component
          auto e_i = std::vector<real>(n_e * this->mesh_dimension, real{});
          for (int q = 0; q != n_q; ++q) {
            const auto c =
                element.quadrature_weights[q] * element.dual_shape[i * n_q + q];
            if (c == real{}) {
              continue;
            }
            g_i += c * gaps_q[q];
            if (!rebuild_rows) {
              continue;
            }
            for (int d = 0; d != this->mesh_dimension; ++d) {
              const auto n_d = c * normals_q[q][d];
              v[d] += n_d;
              for (int k = 0; k != n_e; ++k) {
                e_i[k * this->mesh_dimension + d] +=
                    n_d * element.shape[q * n_e + k];
              }
            }
          }
          if (r < 0) {
            // the node is owned by another process in parallel computations:
            // its row is owned by that process, which received this contact
            // element and computes the contribution, see
            // exchangeMortarContactElements. There is nothing to accumulate
            // here
            continue;
          }
          row_gaps_acc[r] += g_i;
          if (!rebuild_rows) {
            continue;
          }
          for (int d = 0; d != this->mesh_dimension; ++d) {
            row_normals_acc[r][d] += v[d];
          }
          if (parallel) {
            // the full row is accumulated in the global true degree of
            // freedom numbering: the entries which are only round-off errors
            // are dropped, relatively to the magnitude of the dual shape
            // function, as in the sequential branch. For a contact normal
            // constant over the contact elements the biorthogonality condition
            // then collapses the row to the degrees of freedom of its own
            // node, so the rows of a flat contact patch remain processor-local
            // even when the contact elements containing the node are owned by
            // the other processes. The rows which genuinely act on degrees of
            // freedom owned by the other processes, e.g. on a curved patch,
            // keep these entries and are emitted as global rows by the
            // enforcement, see rebuildExposedData
            auto s_i = real{};
            for (int q = 0; q != n_q; ++q) {
              s_i += element.quadrature_weights[q] *
                     std::abs(element.dual_shape[i * n_q + q]);
            }
            const auto discard = real{1e-10} * s_i;
            for (int k = 0; k != n_e; ++k) {
              for (int d = 0; d != this->mesh_dimension; ++d) {
                const auto v = e_i[k * this->mesh_dimension + d];
                if (std::abs(v) > discard) {
                  this->row_full_entries[static_cast<std::size_t>(r)]
                      .emplace_back(element.dofs[k][d], v);
                  if (this->isLocalMortarDof(element.dofs[k][d])) {
                    matrix->Add(
                        r,
                        static_cast<int>(element.dofs[k][d] -
                                         this->true_dof_offset_local),
                        v);
                  }
                }
              }
            }
            continue;
          }
          // the entries of the row at the degrees of freedom of the element
          // nodes: the entries which are only round-off errors are dropped,
          // relatively to the magnitude of the dual shape function, as in
          // buildNormalConstraints: for a constant normal the biorthogonality
          // condition collapses the row to the diagonal, and the elimination
          // strategy requires the blocks of the exposed rows to have
          // disjoint degrees of freedom
          auto s_i = real{};
          for (int q = 0; q != n_q; ++q) {
            s_i += element.quadrature_weights[q] *
                   std::abs(element.dual_shape[i * n_q + q]);
          }
          const auto discard = real{1e-10} * s_i;
          for (int k = 0; k != n_e; ++k) {
            for (int d = 0; d != this->mesh_dimension; ++d) {
              const auto v = e_i[k * this->mesh_dimension + d];
              if (std::abs(v) > discard) {
                matrix->Add(r, element.dofs[k][d], v);
              }
            }
          }
        }
      }
#ifdef MFEM_USE_MPI
      if (parallel) {
        // the failures are detected on all the processes: a process which
        // fails must not leave the others behind with committed data
        local_ok = isTrueOnAllProcesses(this->comm, local_ok);
        if (!local_ok) {
          return false;
        }
      }
#endif /* MFEM_USE_MPI */
      if (rebuild_rows) {
        // the directions of the rows: the normalized weighted normals, with
        // the components which are only round-off errors dropped, as for the
        // node-to-segment normals
        matrix->Finalize();
        new_normals.assign(n_rows, mfem::Vector(this->mesh_dimension));
        for (int r = 0; r != n_rows; ++r) {
          auto v = row_normals_acc[r];
          const auto nrm = static_cast<real>(v * v);
          if ((tfel::math::ieee754::fpclassify(nrm) == FP_ZERO) ||
              !std::isfinite(nrm)) {
            std::ignore = ctx.registerErrorMessage(
                "RigidBodyUnilateralContact::computeMortarQuadrature: the "
                "weighted normal of one of the candidate rows vanishes");
            return false;
          }
          const auto scale = static_cast<real>(1.0 / std::sqrt(nrm));
          for (int d = 0; d != this->mesh_dimension; ++d) {
            v[d] *= scale;
            if (std::abs(v[d]) <= discarded_component_tolerance) {
              v[d] = 0.0;
            }
            if (this->row_normals.size() == static_cast<std::size_t>(n_rows)) {
              normal_change = std::max(
                  normal_change, std::abs(v[d] - this->row_normals[r][d]));
            }
          }
          new_normals[r] = v;
        }
      }
      for (int r = 0; r != n_rows; ++r) {
        if (this->row_gaps.size() == static_cast<std::size_t>(n_rows)) {
          gap_change = std::max(gap_change,
                                std::abs(row_gaps_acc[r] - this->row_gaps[r]));
        }
        new_gaps[r] = row_gaps_acc[r];
      }
      // the quadrature normals are committed on success only
      for (std::size_t e = 0; e != this->mortar_contact_elements.size(); ++e) {
        this->mortar_contact_elements[e].quadrature_normals =
            std::move(new_quadrature_normals[e]);
      }
      if (matrix) {
        new_matrix = std::move(matrix);
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::computeMortarQuadrature

  // pure helpers, free of MPI primitives: they are used by the parallel-only
  // code paths and by code compiled whatever the type of the computation, so
  // that a sequential build links
  bool RigidBodyUnilateralContact::isLocalMortarDof(const int g) const noexcept {
    return (g >= this->true_dof_offset_local) &&
           (g < this->true_dof_offset_local +
                   static_cast<long long>(this->true_vsize));
  }  // end of RigidBodyUnilateralContact::isLocalMortarDof

  real RigidBodyUnilateralContact::mortarDofValue(const int g,
                                                  const mfem::Vector& u)
      const noexcept {
    // the local degrees of freedom are read from the local estimate, the
    // remote ones from the gathered estimate, see syncMortarRemoteData
    if (this->isLocalMortarDof(g)) {
      return u[g - static_cast<int>(this->true_dof_offset_local)];
    }
    return this->mortar_u_full[g];
  }  // end of RigidBodyUnilateralContact::mortarDofValue

#ifdef MFEM_USE_MPI
  int RigidBodyUnilateralContact::mortarDofOwner(const int g) const noexcept {
    const auto n = static_cast<long long>(this->true_dof_offsets_local.size());
    for (auto p = 1; p != n; ++p) {
      if (static_cast<long long>(g) < this->true_dof_offsets_local[static_cast<std::size_t>(p)]) {
        return static_cast<int>(p) - 1;
      }
    }
    return static_cast<int>(n) - 1;
  }  // end of RigidBodyUnilateralContact::mortarDofOwner

  void RigidBodyUnilateralContact::computeMortarRowActions(
      const mfem::Vector& u, mfem::Vector& out) const {
    // the counterpart of the product of the candidate matrix by u, which
    // holds the local columns only in parallel computations: the action of
    // the full rows is read from row_full_entries, the columns acting on the
    // degrees of freedom owned by the other processes being evaluated with
    // the gathered estimate, see syncMortarRemoteData
    out.SetSize(static_cast<int>(this->row_full_entries.size()));
    out = 0.0;
    for (std::size_t r = 0; r != this->row_full_entries.size(); ++r) {
      auto v = real{};
      for (const auto& [g, entry] : this->row_full_entries[r]) {
        v += entry * this->mortarDofValue(g, u);
      }
      out[r] = v;
    }
  }  // end of RigidBodyUnilateralContact::computeMortarRowActions

  bool RigidBodyUnilateralContact::syncMortarRemoteData(
      Context& ctx, const mfem::Vector& u) noexcept {
    // the gather of the estimate of the unknowns in the global true degree of
    // freedom numbering: the global numbering is the prefix sum of the local
    // true sizes in process order, the one assumed by the enforcement, see
    // issue #572. The offsets are gathered once, the estimate at each call:
    // the quadrature points of the contact elements and the folding of the
    // rows acting on remote essential degrees of freedom require the values
    // of the degrees of freedom owned by the other processes
    try {
      if (this->true_dof_offsets_local.empty()) {
        // the offsets are gathered when the contact elements are built, see
        // buildMortarContactElementsParallel: they are gathered again as a
        // fallback, the local true sizes being constant during a resolution
        const auto ltdof = static_cast<int>(this->true_vsize);
        auto rank = 0;
        auto size = 1;
        MPI_Comm_rank(this->comm, &rank);
        MPI_Comm_size(this->comm, &size);
        auto local_sizes = std::vector<int>(static_cast<std::size_t>(size), 0);
        MPI_Allgather(&ltdof, 1, MPI_INT, local_sizes.data(), 1, MPI_INT,
                      this->comm);
        this->true_dof_offsets_local.assign(
            static_cast<std::size_t>(size), 0LL);
        for (auto p = 1; p != size; ++p) {
          this->true_dof_offsets_local[static_cast<std::size_t>(p)] =
              this->true_dof_offsets_local[static_cast<std::size_t>(p - 1)] +
              local_sizes[static_cast<std::size_t>(p - 1)];
        }
        this->true_dof_end_local =
            this->true_dof_offsets_local[static_cast<std::size_t>(size - 1)] +
            local_sizes[static_cast<std::size_t>(size - 1)];
        this->true_dof_offset_local =
            this->true_dof_offsets_local[static_cast<std::size_t>(rank)];
      }
      const auto ltdof = u.Size();
      auto counts = std::vector<int>(
          this->true_dof_offsets_local.size(), 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, counts.data(), 1, MPI_INT, this->comm);
      auto displs = std::vector<int>(counts.size(), 0);
      auto total = 0;
      for (std::size_t p = 0; p != counts.size(); ++p) {
        displs[p] = total;
        total += counts[p];
      }
      this->mortar_u_full.SetSize(total);
      MPI_Allgatherv(u.GetData(), ltdof,
                     mfem::MPITypeMap<real>::mpi_type,
                     this->mortar_u_full.GetData(), counts.data(),
                     displs.data(), mfem::MPITypeMap<real>::mpi_type,
                     this->comm);
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::syncMortarRemoteData

  bool RigidBodyUnilateralContact::syncMortarReferenceState(
      Context& ctx) noexcept {
    // the reference state of the contact nodes is gathered: for each local
    // candidate row, the sum of the reference displacement and of the body
    // displacement, keyed by the global true degree of freedom of the first
    // component of the node. The allgather makes it available to all the
    // processes, so that the integrated tangential rows interpolate the
    // reference state over the nodes of the contact elements owned by the
    // other processes. The body displacement depends on the current estimate
    // of the unknowns under the finite strain hypothesis, hence this is
    // refreshed at each refresh of the row geometry
    try {
      const auto n_rows = static_cast<int>(this->row_dofs.size());
      const auto dim = static_cast<int>(this->mesh_dimension);
      // the local contribution: one (key, values) record per local candidate
      // row. When the reference state is not initialized yet, the friction
      // state not having been initialized, the local contribution is empty,
      // but the process still takes part in the collective
      auto local = std::vector<real>{};
      const auto initialized =
          (this->row_reference_displacements.size() ==
           static_cast<std::size_t>(n_rows)) &&
          (this->row_body_displacements.size() ==
           static_cast<std::size_t>(n_rows));
      if (initialized) {
        local.reserve(static_cast<std::size_t>(n_rows) * (dim + 1));
        for (int r = 0; r != n_rows; ++r) {
          local.push_back(static_cast<real>(
              this->true_dof_offset_local + this->row_dofs[r][0]));
          for (int d = 0; d != dim; ++d) {
            local.push_back(this->row_reference_displacements
                                        [static_cast<std::size_t>(r)][d] +
                            this->row_body_displacements
                                [static_cast<std::size_t>(r)][d]);
          }
        }
      }
      auto rank = 0;
      auto size = 1;
      MPI_Comm_rank(this->comm, &rank);
      MPI_Comm_size(this->comm, &size);
      const auto n_local = static_cast<int>(local.size());
      auto counts = std::vector<int>(static_cast<std::size_t>(size), 0);
      MPI_Allgather(&n_local, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    this->comm);
      auto displs = std::vector<int>(static_cast<std::size_t>(size), 0);
      auto total = 0;
      for (auto p = 0; p != size; ++p) {
        displs[static_cast<std::size_t>(p)] = total;
        total += counts[static_cast<std::size_t>(p)];
      }
      auto all = std::vector<real>(static_cast<std::size_t>(total));
      MPI_Allgatherv(local.data(), n_local,
                     mfem::MPITypeMap<real>::mpi_type, all.data(),
                     counts.data(), displs.data(),
                     mfem::MPITypeMap<real>::mpi_type, this->comm);
      // the map: global true degree of freedom of the first component of a
      // contact node -> reference state of the node
      this->mortar_reference_state.clear();
      auto off = 0;
      while (off != total) {
        const auto key =
            static_cast<int>(all[static_cast<std::size_t>(off)]);
        std::vector<real> v(static_cast<std::size_t>(dim));
        for (int d = 0; d != dim; ++d) {
          v[static_cast<std::size_t>(d)] =
              all[static_cast<std::size_t>(off) + 1 + d];
        }
        this->mortar_reference_state[key] = std::move(v);
        off += dim + 1;
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::syncMortarReferenceState

  bool RigidBodyUnilateralContact::exchangeMortarContactElements(
      Context& ctx) noexcept {
    // the row of a node integrates the contact elements containing it, and
    // those elements are owned by the processes carrying them: a process
    // sends the reference data of the contact elements it owns to the
    // processes owning their nodes, which append them to their contact
    // elements, so that every process computes the complete rows of its own
    // nodes. The reference data of an element are fixed by the reference
    // geometry, hence this is a one-shot exchange, performed after the
    // orientation of the local contact elements: the received elements carry
    // the orientation factor computed by the owning process
    try {
      const auto dim = static_cast<int>(this->mesh_dimension);
      auto rank = 0;
      auto size = 1;
      MPI_Comm_rank(this->comm, &rank);
      MPI_Comm_size(this->comm, &size);
      // the exchange is idempotent: the previously received contact elements
      // are dropped and the row-element map is rebuilt from the local contact
      // elements, so that a second exchange, e.g. after a redefinition of the
      // rigid body, does not duplicate them
      this->mortar_contact_elements.resize(this->n_local_contact_elements);
      this->row_mortar_elements.clear();
      this->row_mortar_elements.resize(this->row_dofs.size());
      for (std::size_t e = 0; e != this->n_local_contact_elements; ++e) {
        const auto& element = this->mortar_contact_elements[e];
        for (std::size_t j = 0; j != element.rows.size(); ++j) {
          if (element.rows[j] >= 0) {
            this->row_mortar_elements[static_cast<std::size_t>(element.rows[j])]
                .emplace_back(static_cast<int>(e), static_cast<int>(j));
          }
        }
      }
      // serialize one contact element into a flat buffer: the degrees of
      // freedom and the integers are cast to real, which is exact for the
      // degrees of freedom numberings used here. The rows are not sent: the
      // receiving process remaps them to its own rows, see below
      const auto serialize = [dim](
                                 const MortarContactElement& element,
                                 std::vector<real>& buf) {
        const auto n_e = static_cast<int>(element.rows.size());
        const auto n_q = static_cast<int>(element.quadrature_points.size());
        buf.push_back(element.sigma);
        buf.push_back(static_cast<real>(n_e));
        buf.push_back(static_cast<real>(dim));
        buf.push_back(static_cast<real>(n_q));
        for (const auto& x : element.quadrature_points) {
          for (int d = 0; d != dim; ++d) {
            buf.push_back(x[d]);
          }
        }
        for (const auto w : element.quadrature_weights) {
          buf.push_back(w);
        }
        for (const auto s : element.shape) {
          buf.push_back(s);
        }
        for (const auto t : element.transformation) {
          buf.push_back(t);
        }
        for (const auto s : element.dual_shape) {
          buf.push_back(s);
        }
        for (const auto s : element.shape_integrals) {
          buf.push_back(s);
        }
        for (int k = 0; k != n_e; ++k) {
          for (int d = 0; d != dim; ++d) {
            buf.push_back(static_cast<real>(element.dofs[k][d]));
          }
        }
      };
      // the processes owning the nodes of each local contact element: an
      // element is sent to each of them, the owning process already having it
      auto send_buffers =
          std::vector<std::vector<real>>(static_cast<std::size_t>(size));
      for (std::size_t e = 0; e != this->n_local_contact_elements; ++e) {
        const auto& element = this->mortar_contact_elements[e];
        auto targets = std::set<int>{};
        for (const auto& dofs : element.dofs) {
          targets.insert(this->mortarDofOwner(dofs[0]));
        }
        targets.erase(rank);
        for (const auto q : targets) {
          serialize(element, send_buffers[static_cast<std::size_t>(q)]);
        }
      }
      // the sizes of the messages each process sends to each process: they
      // are gathered so that the receive buffers are sized without a
      // collective handshake
      auto send_counts = std::vector<int>(static_cast<std::size_t>(size), 0);
      for (auto q = 0; q != size; ++q) {
        send_counts[static_cast<std::size_t>(q)] =
            static_cast<int>(send_buffers[static_cast<std::size_t>(q)].size());
      }
      auto all_counts = std::vector<int>(
          static_cast<std::size_t>(size) * static_cast<std::size_t>(size), 0);
      MPI_Allgather(send_counts.data(), size, MPI_INT, all_counts.data(), size,
                    MPI_INT, this->comm);
      // the number of reals received from each process
      auto recv_counts = std::vector<int>(static_cast<std::size_t>(size), 0);
      for (auto p = 0; p != size; ++p) {
        recv_counts[static_cast<std::size_t>(p)] =
            all_counts[static_cast<std::size_t>(p) *
                           static_cast<std::size_t>(size) +
                       static_cast<std::size_t>(rank)];
      }
      // the non-blocking exchanges avoid the deadlocks between the processes
      // sending and receiving at the same time. A single tag: MPI matches a
      // message on its tag, its source and its destination
      constexpr const auto tag = 5531;
      auto recv_buffers =
          std::vector<std::vector<real>>(static_cast<std::size_t>(size));
      for (auto p = 0; p != size; ++p) {
        recv_buffers[static_cast<std::size_t>(p)].resize(
            static_cast<std::size_t>(recv_counts[static_cast<std::size_t>(p)]));
      }
      std::vector<MPI_Request> requests;
      requests.reserve(static_cast<std::size_t>(2) *
                       static_cast<std::size_t>(size));
      for (auto q = 0; q != size; ++q) {
        const auto& buf = send_buffers[static_cast<std::size_t>(q)];
        if (buf.empty()) {
          continue;
        }
        requests.emplace_back(MPI_REQUEST_NULL);
        MPI_Isend(buf.data(), static_cast<int>(buf.size()),
                  mfem::MPITypeMap<real>::mpi_type, q, tag, this->comm,
                  &requests.back());
      }
      for (auto p = 0; p != size; ++p) {
        auto& buf = recv_buffers[static_cast<std::size_t>(p)];
        if (buf.empty()) {
          continue;
        }
        requests.emplace_back(MPI_REQUEST_NULL);
        MPI_Irecv(buf.data(), static_cast<int>(buf.size()),
                  mfem::MPITypeMap<real>::mpi_type, p, tag, this->comm,
                  &requests.back());
      }
      if (MPI_Waitall(static_cast<int>(requests.size()), requests.data(),
                      MPI_STATUSES_IGNORE) != MPI_SUCCESS) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::exchangeMortarContactElements: the "
            "exchange of the contact elements failed");
        return false;
      }
      // the received elements are appended to the contact elements: their
      // rows are remapped to the rows of this process, -1 for a node owned by
      // another process, and they are registered in row_mortar_elements
      auto off = std::vector<int>(static_cast<std::size_t>(size), 0);
      for (auto p = 0; p != size; ++p) {
        const auto& buf = recv_buffers[static_cast<std::size_t>(p)];
        while (off[static_cast<std::size_t>(p)] !=
               static_cast<int>(buf.size())) {
          auto& o = off[static_cast<std::size_t>(p)];
          const auto read_int = [&]() -> int {
            return static_cast<int>(buf[static_cast<std::size_t>(o++)]);
          };
          const auto read_real = [&]() -> real {
            return buf[static_cast<std::size_t>(o++)];
          };
          auto element = MortarContactElement{};
          element.bdr_index = -1;
          element.sigma = read_real();
          const auto n_e = read_int();
          const auto dim_p = read_int();
          const auto n_q = read_int();
          if ((dim_p != dim) || (n_e <= 0) || (n_q <= 0)) {
            std::ignore = ctx.registerErrorMessage(
                "RigidBodyUnilateralContact::"
                "exchangeMortarContactElements: a received contact element "
                "has an inconsistent spatial dimension or size");
            return false;
          }
          element.dofs.assign(static_cast<std::size_t>(n_e),
                              std::vector<int>(static_cast<std::size_t>(dim)));
          element.rows.assign(static_cast<std::size_t>(n_e), -1);
          element.quadrature_points.resize(static_cast<std::size_t>(n_q));
          element.quadrature_weights.resize(static_cast<std::size_t>(n_q));
          element.shape.resize(static_cast<std::size_t>(n_q) *
                               static_cast<std::size_t>(n_e));
          element.transformation.resize(
              static_cast<std::size_t>(n_e) * static_cast<std::size_t>(n_e));
          element.dual_shape.resize(static_cast<std::size_t>(n_q) *
                                    static_cast<std::size_t>(n_e));
          element.shape_integrals.resize(static_cast<std::size_t>(n_e));
          for (auto& x : element.quadrature_points) {
            x.SetSize(dim);
            for (int d = 0; d != dim; ++d) {
              x[d] = read_real();
            }
          }
          for (auto& w : element.quadrature_weights) {
            w = read_real();
          }
          for (auto& s : element.shape) {
            s = read_real();
          }
          for (auto& t : element.transformation) {
            t = read_real();
          }
          for (auto& s : element.dual_shape) {
            s = read_real();
          }
          for (auto& s : element.shape_integrals) {
            s = read_real();
          }
          for (int k = 0; k != n_e; ++k) {
            for (int d = 0; d != dim; ++d) {
              element.dofs[static_cast<std::size_t>(k)]
                          [static_cast<std::size_t>(d)] = read_int();
            }
          }
          // the quadrature normals are refreshed by the constraint at the
          // deformed position of the quadrature points: they start as null
          // vectors of the spatial dimension, as for the owned contact
          // elements, see buildMortarContactElementData
          element.quadrature_normals.resize(static_cast<std::size_t>(n_q));
          for (auto& n : element.quadrature_normals) {
            n.SetSize(dim);
            n = 0.0;
          }
          // the rows are remapped to the rows of this process: a node owned
          // by this process has a candidate row, the others are left to the
          // processes owning them
          for (int k = 0; k != n_e; ++k) {
            const auto it = this->mortar_row_of_global_dof.find(
                element.dofs[static_cast<std::size_t>(k)][0]);
            if (it != this->mortar_row_of_global_dof.end()) {
              element.rows[static_cast<std::size_t>(k)] = it->second;
            }
          }
          const auto e = static_cast<int>(this->mortar_contact_elements.size());
          this->mortar_contact_elements.push_back(std::move(element));
          for (int k = 0; k != n_e; ++k) {
            const auto r = this->mortar_contact_elements[static_cast<std::size_t>(e)]
                                 .rows[static_cast<std::size_t>(k)];
            if (r >= 0) {
              this->row_mortar_elements[static_cast<std::size_t>(r)]
                  .emplace_back(e, k);
            }
          }
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::exchangeMortarContactElements
#endif /* MFEM_USE_MPI */

  OptionalReference<const mfem::SparseMatrix>
  RigidBodyUnilateralContact::getGlobalRows() const noexcept {
    // the rows whose columns span several processes, parallel computations of
    // the mortar discretization only: they are emitted on the process owning
    // their node and their columns are numbered in the global true degree of
    // freedom numbering. In sequential computations global_rows is null: the
    // rows of the mortar discretization are processor-local, see
    // AbstractConstraint::getGlobalRows and issue #572
    return this->global_rows.get();
  }  // end of RigidBodyUnilateralContact::getGlobalRows

  const mfem::Vector& RigidBodyUnilateralContact::getGlobalRowsRHS()
      const noexcept {
    return this->global_rhs;
  }  // end of RigidBodyUnilateralContact::getGlobalRowsRHS

  bool RigidBodyUnilateralContact::refreshMortarRowGeometry(
      Context& ctx,
      const mfem::Vector& u,
      std::vector<real>& gaps,
      real& normal_change,
      real& gap_change) noexcept {
    // the distances and the normals at the deformed position of the
    // quadrature points are computed first, so that the candidate rows and
    // the row gaps are left unchanged on failure, see the A33 audit finding
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      // the quadrature points of the contact elements depend on the degrees
      // of freedom owned by the other processes: the estimate of the unknowns
      // is gathered in the global true degree of freedom numbering, see
      // syncMortarRemoteData
      if (!this->syncMortarRemoteData(ctx, u)) {
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    auto new_matrix = std::unique_ptr<mfem::SparseMatrix>{};
    auto new_normals = std::vector<mfem::Vector>{};
    auto new_gaps = this->row_gaps;
    if (!this->computeMortarQuadrature(ctx, this->current_time, &u, true,
                                       new_matrix, new_normals, new_gaps,
                                       normal_change, gap_change)) {
      return false;
    }
    this->candidate_matrix = std::move(new_matrix);
    this->row_normals = std::move(new_normals);
    // the stored row gaps follow the same invariant as the node-to-segment
    // rows, see refreshRowGeometry: the residual of a refreshed row reads
    // row . u - (row . u_r + G(u_r)), G being the weighted gap of the row,
    // so that the residual driven to zero by the Newton iteration is the
    // weighted gap residual of the continuous constraint at the current
    // estimate of the unknowns. In parallel computations the candidate matrix
    // holds the local columns only: the action of the full rows is read from
    // row_full_entries and the gathered estimate, see computeMortarRowActions
    this->gap_work.SetSize(this->candidate_matrix->Height());
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      this->computeMortarRowActions(u, this->gap_work);
    } else {
      this->candidate_matrix->Mult(u, this->gap_work);
    }
#else
    this->candidate_matrix->Mult(u, this->gap_work);
#endif /* MFEM_USE_MPI */
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      this->row_gaps[r] = this->gap_work[r] + new_gaps[r];
    }
    // the output is the pure weighted gap at the deformed position of the
    // quadrature points, as the distances output by refreshRowGeometry: the
    // active-set method decides the membership with it, the stored row gaps
    // following the invariant above
    gaps = new_gaps;
    this->updateRowBodyDisplacements(u);
#ifdef MFEM_USE_MPI
    if ((this->comm != MPI_COMM_NULL) && this->hasFriction()) {
      // the integrated tangential rows interpolate the reference state over
      // the nodes of the contact elements: the reference state of the nodes
      // owned by the other processes is gathered, the body displacement having
      // just been refreshed, see syncMortarReferenceState
      if (!this->syncMortarReferenceState(ctx)) {
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    return true;
  }  // end of RigidBodyUnilateralContact::refreshMortarRowGeometry

  bool RigidBodyUnilateralContact::buildCandidateRowsMortar(Context& ctx,
                                                            const bool orient) {
    // the mortar contact elements are built by the constructors, from the
    // reference geometry: they must exist here. In parallel computations, a
    // process may own no contact boundary element: the check applies to the
    // sequential computations only, where the contact boundary is required
    if (this->mortar_contact_elements.empty() &&
        !this->row_dofs.empty()) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::buildCandidateRowsMortar: the mortar "
          "contact elements are not available, although the process owns "
          "contacted nodes, see issue #553");
      return false;
    }
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      // the rows whose columns span several processes are emitted as global
      // rows, which the enforcement supports only with the Lagrange
      // multiplier strategy, see AbstractConstraint::getGlobalRows, issue
      // #572 and ConstraintEnforcement::build: rows with remote columns are
      // rejected under the elimination strategy. For a contact patch whose
      // normal is locally constant, which is the case both strategies are
      // validated on, the biorthogonality condition collapses the normal
      // and the tangential rows to the degrees of freedom of their own
      // node, so that they remain processor-local, see rebuildExposedData
      // and issues #640 and #641
      if (this->small_strain) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::buildCandidateRowsMortar: the mortar "
            "discretization does not support the small strain hypothesis in "
            "parallel computations: the gap is measured at the reference "
            "position of the quadrature points of the contact elements, whose "
            "degrees of freedom may be owned by the other processes");
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    // the orientation factors of the elements are fixed by the normal of
    // the rigid body outer surface at the initial time, as for the
    // node-to-segment rows
    if (!this->orientMortarElements(ctx, orient, 0.0)) {
      return false;
    }
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      // the row of a node integrates the contact elements containing it, and
      // those elements are owned by the processes carrying them: the reference
      // data of the owned contact elements are sent to the processes owning
      // their nodes, which append them to their contact elements, so that the
      // complete rows of the owned nodes are computed here, see
      // exchangeMortarContactElements
      if (!this->exchangeMortarContactElements(ctx)) {
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    // the nodal weights of the dual basis and the integral positivity checks
    // are geometry-only: they are checked here, which is the only place
    // where the mortar formulation is used, so that a node-to-segment
    // contact on a higher-order boundary is not rejected
    auto new_row_scales = std::vector<real>(this->row_dofs.size(), real{});
    for (std::size_t r = 0; r != new_row_scales.size(); ++r) {
      // the nodal weight w_r = sum_e int_e N_r dA: the normal force carried
      // by the node is lambda_r w_r
      auto w = real{};
      // the integral of the dual shape function int Phi_r dA = sum_e sum_k
      // A_rk int_e N_k dA: it must be positive for the active-set strategy
      // to be meaningful, a uniformly positive gap then giving positive
      // weighted gaps, see the integral positivity condition of Popp et
      // al., SIAM J. Sci. Comput., 2012, and issue #553
      auto dual_integral = real{};
      for (const auto& [e, j] : this->row_mortar_elements[r]) {
        const auto& element = this->mortar_contact_elements[e];
        const auto n_e = static_cast<int>(element.rows.size());
        w += element.shape_integrals[j];
        for (int k = 0; k != n_e; ++k) {
          dual_integral +=
              element.transformation[j * n_e + k] * element.shape_integrals[k];
        }
      }
      const auto measure = std::abs(w) + std::abs(dual_integral);
      if ((measure > real{}) &&
          (std::min(w, dual_integral) <= positivity_tolerance * measure)) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::buildCandidateRowsMortar: the dual "
            "mortar basis has a non positive nodal weight or a non positive "
            "dual shape function integral at one of the contacted nodes: "
            "the mortar formulation requires positive dual shape function "
            "integrals, which first-order elements always provide, whereas "
            "higher-order elements may require a modified basis, see issue "
            "#553 and Popp et al., SIAM J. Sci. Comput., 2012");
        return false;
      }
      new_row_scales[r] = w;
    }
    // the rows and the gaps at the reference position of the quadrature
    // points, at the initial time
    auto new_matrix = std::unique_ptr<mfem::SparseMatrix>{};
    auto new_normals = std::vector<mfem::Vector>{};
    auto new_gaps = std::vector<real>(this->row_dofs.size());
    auto normal_change = real{};
    auto gap_change = real{};
    if (!this->computeMortarQuadrature(ctx, 0.0, nullptr, true, new_matrix,
                                       new_normals, new_gaps, normal_change,
                                       gap_change)) {
      return false;
    }
    // the build succeeded: commit the locals to the members, so that the
    // candidate matrix, the row scales, the normals, the gaps and the active
    // set are always consistent, as in buildCandidateRows
    this->candidate_matrix = std::move(new_matrix);
    this->row_scales = std::move(new_row_scales);
    this->row_normals = std::move(new_normals);
    this->row_gaps = std::move(new_gaps);
    // the orientation factors of the node-to-segment rows are not used by
    // the mortar discretization, where the orientation factors belong to the
    // contact elements
    this->row_sigmas.assign(this->row_dofs.size(), real{});
    // the active set is initially empty: the constraint is activated by the
    // active-set method implemented in `ConstrainedNewtonSolver`, starting
    // from an unconstrained trial solve
    this->active_rows.assign(this->row_dofs.size(), 0);
    this->saved_active_rows = this->active_rows;
    this->motion_version = this->rigid_body->motionVersion();
    this->rebuildExposedData();
    return true;
  }  // end of RigidBodyUnilateralContact::buildCandidateRowsMortar

  void RigidBodyUnilateralContact::accumulateMortarCurvatureHessian(
      mfem::SparseMatrix& hessian,
      const mfem::Vector& row_multipliers,
      const mfem::Vector& u) const noexcept {
    // the residual of the active row `r` reads c_r(u) = row_r . u - rhs_r,
    // which is the weighted gap residual -int Phi_r g_n dA at the current
    // estimate of the unknowns: its Hessian with respect to the unknowns is
    // sum_e sum_q sum_k sum_l Phi_r(xi_q) w_q N_k N_l sigma_e Hess d(x_q),
    // the curvature of the outer surface at the deformed position of the
    // quadrature points, weighted by the dual basis, the quadrature and the
    // orientation factor of the element, see the class documentation and
    // issue #553. The term vanishes under the small strain hypothesis and
    // for the flat bodies. The rows are frozen during the Newton step, as
    // for the node-to-segment curvature: the linearization is incomplete
    // (quasi-Newton) if the curvature is not available, see
    // AbstractRigidBody2D::distanceHessian
    const auto n_rows = this->constraint_matrix->Height();
    if ((n_rows == 0) || (row_multipliers.Size() != n_rows)) {
      return;
    }
#ifdef MFEM_USE_MPI
    const auto parallel = (this->comm != MPI_COMM_NULL);
#else
    const auto parallel = false;
#endif /* MFEM_USE_MPI */
    // the Hessian is processor-local: in parallel computations the entries
    // acting on the degrees of freedom owned by the other processes are left
    // out, the linearization of the coupled rows being then quasi-Newton for
    // these degrees of freedom
    const auto add_hess = [&hessian, this,
                           parallel](const int gk, const int gl,
                                     const real v) noexcept {
      if (v == real{}) {
        return;
      }
      if (parallel) {
        if ((!this->isLocalMortarDof(gk)) || (!this->isLocalMortarDof(gl))) {
          return;
        }
        hessian.Add(gk - static_cast<int>(this->true_dof_offset_local),
                    gl - static_cast<int>(this->true_dof_offset_local), v);
        return;
      }
      hessian.Add(gk, gl, v);
    };
    for (const auto& element : this->mortar_contact_elements) {
      const auto n_e = static_cast<int>(element.rows.size());
      const auto n_q = static_cast<int>(element.quadrature_points.size());
      auto x = mfem::Vector(this->mesh_dimension);
      for (int i = 0; i != n_e; ++i) {
        const auto r = element.rows[i];
        if ((r < 0) || (!this->active_rows[r])) {
          // the node is owned by another process in parallel computations:
          // its curvature is assembled by the process owning it
          continue;
        }
        const auto exposed = this->exposed_normal_rows[r];
        if ((exposed < 0) || (exposed >= row_multipliers.Size())) {
          // the row is a global row in parallel computations: its multiplier
          // is not exposed to the constraint matrix, and the curvature term
          // of the row is left to a quasi-Newton fallback
          continue;
        }
        const auto lambda = row_multipliers[exposed];
        if (lambda == real{}) {
          continue;
        }
        for (int q = 0; q != n_q; ++q) {
          // the deformed position of the quadrature point: the degrees of
          // freedom owned by the other processes are read from the gathered
          // estimate, see syncMortarRemoteData
          for (int d = 0; d != this->mesh_dimension; ++d) {
            x[d] = element.quadrature_points[q][d];
            for (int j = 0; j != n_e; ++j) {
              const auto value =
                  parallel ? this->mortarDofValue(element.dofs[j][d], u)
                           : u[element.dofs[j][d]];
              x[d] += element.shape[q * n_e + j] * value;
            }
          }
          if (this->mesh_dimension == 2) {
            const auto hess = this->rigid_body->distanceHessian(
                tfel::math::makeTVector2D(x[0], x[1]), this->current_time);
            if (!hess) {
              continue;
            }
            // the weight of the quadrature point: lambda_i Phi_i(xi_q) w_q
            // sigma_e, Phi_i being the dual shape function of the row
            const auto a_q = lambda * element.dual_shape[i * n_q + q] *
                             element.quadrature_weights[q] * element.sigma;
            if (a_q == real{}) {
              continue;
            }
            for (int k = 0; k != n_e; ++k) {
              const auto w_k = a_q * element.shape[q * n_e + k];
              if (w_k == real{}) {
                continue;
              }
              for (int l = 0; l != n_e; ++l) {
                const auto w = w_k * element.shape[q * n_e + l];
                if (w == real{}) {
                  continue;
                }
                for (int a = 0; a != 2; ++a) {
                  for (int b = 0; b != 2; ++b) {
                    const auto v = w * (*hess)(a, b);
                    if (v != real{}) {
                      add_hess(element.dofs[k][a], element.dofs[l][b], v);
                    }
                  }
                }
              }
            }
          } else {
            const auto hess = this->rigid_body->distanceHessian(
                tfel::math::makeTVector3D(x[0], x[1], x[2]),
                this->current_time);
            if (!hess) {
              continue;
            }
            // the weight of the quadrature point: lambda_i Phi_i(xi_q) w_q
            // sigma_e, Phi_i being the dual shape function of the row
            const auto a_q = lambda * element.dual_shape[i * n_q + q] *
                             element.quadrature_weights[q] * element.sigma;
            if (a_q == real{}) {
              continue;
            }
            for (int k = 0; k != n_e; ++k) {
              const auto w_k = a_q * element.shape[q * n_e + k];
              if (w_k == real{}) {
                continue;
              }
              for (int l = 0; l != n_e; ++l) {
                const auto w = w_k * element.shape[q * n_e + l];
                if (w == real{}) {
                  continue;
                }
                for (int a = 0; a != 3; ++a) {
                  for (int b = 0; b != 3; ++b) {
                    const auto v = w * (*hess)(a, b);
                    if (v != real{}) {
                      add_hess(element.dofs[k][a], element.dofs[l][b], v);
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }  // end of RigidBodyUnilateralContact::accumulateMortarCurvatureHessian

  bool RigidBodyUnilateralContact::computeMortarTangentRows(
      std::vector<std::vector<MortarTangentRow>>& rows_out,
      const bool all_candidate_rows) const {
    // the tangential rows of the mortar discretization are integrated over
    // the contact elements containing the node, like the normal rows: the row
    // of the tangent direction `kappa` of the node `i` reads
    // int Gamma Phi_i t_kappa . u_h dA, t_kappa being the tangent basis of
    // the contact plane at the quadrature points, built from the oriented
    // normal of the rigid body outer surface there. The row enforces the
    // vanishing of the weighted slip since the beginning of the time step for
    // the node which sticks. The columns acting on the essential degrees of
    // freedom are folded into the right-hand side: their displacement is
    // imposed by the Dirichlet boundary conditions and the row acts on the
    // free degrees of freedom only, see rebuildExposedData
    const auto n_rows = static_cast<int>(this->row_dofs.size());
    const auto n_tan = static_cast<int>(this->mesh_dimension) - 1;
#ifdef MFEM_USE_MPI
    const auto parallel = (this->comm != MPI_COMM_NULL);
#else
    const auto parallel = false;
#endif /* MFEM_USE_MPI */
    rows_out.assign(n_rows, {});
    // the last estimate of the unknowns drives the folding: when it has not
    // been seen yet, the folding is disabled and the rows keep their essential
    // columns, which the enforcement rejects, see rebuildExposedData
    const auto has_u =
        (this->last_contact_u.Size() == static_cast<int>(this->true_vsize));
    auto ess_sorted = this->contact_essential_dofs;
    std::sort(ess_sorted.begin(), ess_sorted.end());
    const auto is_essential = [&ess_sorted](const int col) noexcept {
      return std::binary_search(ess_sorted.begin(), ess_sorted.end(), col);
    };
    for (int r = 0; r != n_rows; ++r) {
      if (!all_candidate_rows) {
        // the candidate state may be incomplete: on the failure path of
        // setRigidBody, the candidate matrix and the active set are restored
        // empty while the node degrees of freedom are kept, see
        // setRigidBody: a row whose active or friction status is missing
        // carries no tangential row. Under the interior point contact
        // resolution the active set and the stick states are inert and the
        // states are not read, see the all_candidate_rows parameter
        if ((static_cast<std::size_t>(r) >= this->active_rows.size()) ||
            (static_cast<std::size_t>(r) >= this->sticking_rows.size()) ||
            (!this->active_rows[r]) || (this->sticking_rows[r] == 0)) {
          continue;
        }
      }
      rows_out[r].resize(n_tan);
      for (int k = 0; k != n_tan; ++k) {
        auto& row = rows_out[r][k];
        // the entries of the row on the degrees of freedom of the nodes of
        // the contact elements containing r, accumulated over the quadrature
        // points: the columns are sorted
        auto entries = std::map<int, real>{};
        row.rhs = 0.0;
        for (const auto& [e, j] : this->row_mortar_elements[r]) {
          const auto& element = this->mortar_contact_elements[e];
          const auto n_e = static_cast<int>(element.rows.size());
          const auto n_q =
              static_cast<int>(element.quadrature_points.size());
          for (int q = 0; q != n_q; ++q) {
            const auto phi = element.dual_shape[j * n_q + q];
            if (phi == real{}) {
              continue;
            }
            mfem::Vector t1(this->mesh_dimension),
                t2(this->mesh_dimension);
            computeTangentBasis(element.quadrature_normals[q],
                                this->mesh_dimension, t1, t2);
            const auto& t = (k == 0) ? t1 : t2;
            for (int k2 = 0; k2 != n_e; ++k2) {
              const auto w = element.quadrature_weights[q] * phi *
                             element.shape[q * n_e + k2];
              if (w == real{}) {
                continue;
              }
              // the weighted tangential displacement at the beginning of the
              // time step, relative to the rigid body. In parallel computations
              // the reference state of the nodes of the contact elements is
              // read from the gathered state, indexed by the global true degree
              // of freedom of the first component of the node, see
              // syncMortarReferenceState: the nodes of a contact element owned
              // by another process are not local candidate rows here. In
              // sequential computations it is read from the local candidate
              // rows
              auto ref = real{};
              if (parallel) {
                const auto& rs =
                    this->mortar_reference_state.at(element.dofs[k2][0]);
                for (int d = 0; d != this->mesh_dimension; ++d) {
                  ref += t[d] * rs[d];
                }
              } else {
                const auto r2 = element.rows[k2];
                for (int d = 0; d != this->mesh_dimension; ++d) {
                  ref += t[d] *
                         (this->row_reference_displacements[r2][d] +
                          this->row_body_displacements[r2][d]);
                }
              }
              row.rhs += w * ref;
              for (int d = 0; d != this->mesh_dimension; ++d) {
                const auto v = w * t[d];
                if (v == real{}) {
                  continue;
                }
                // magnitude of the row before the folding of the essential
                // columns, see MortarTangentRow::scale
                row.scale = std::max(row.scale, std::abs(v));
                const auto col = element.dofs[k2][d];
                if ((!parallel) && has_u && is_essential(col)) {
                  // sequential computations: the columns acting on the
                  // essential degrees of freedom are folded into the
                  // right-hand side. In parallel computations the folding is
                  // achieved by rebuildExposedData, which owns the gathered
                  // essential degrees of freedom: the row is emitted raw, with
                  // its columns numbered in the global true degree of freedom
                  // numbering
                  row.rhs -= v * this->last_contact_u[col];
                  continue;
                }
                entries[col] += v;
              }
            }
          }
        }
        if (parallel) {
          // the entries which are only round-off errors are dropped,
          // relatively to the largest entry of the row: for a contact normal
          // constant over the contact elements the biorthogonality condition
          // collapses the row to the degrees of freedom of its own node, and
          // the other entries are round-off. Keeping them would make the row
          // act, at the round-off level, on degrees of freedom owned by the
          // other processes, and force it to be a global row even though the
          // contact patch is flat
          auto scale = real{};
          for (const auto& [col, v] : entries) {
            scale = std::max(scale, std::abs(v));
          }
          if (scale > real{}) {
            const auto discard = real{1e-10} * scale;
            auto filtered = std::map<int,real>{};
            for (const auto& [col, v] : entries) {
              if (std::abs(v) > discard) {
                filtered[col] = v;
              }
            }
            entries = std::move(filtered);
          }
        }
        row.entries.reserve(entries.size());
        for (const auto& [col, v] : entries) {
          row.entries.emplace_back(col, v);
        }
      }
    }
    return true;
  }  // end of RigidBodyUnilateralContact::computeMortarTangentRows

}  // end of namespace mfem_mgis