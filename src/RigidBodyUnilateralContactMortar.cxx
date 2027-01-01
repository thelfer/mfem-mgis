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
    // this method is called in sequential computations only: the mortar
    // discretization does not support parallel computations yet, see issue
    // #553, and the contact elements are built from the sequential mesh and
    // the sequential finite element space
    auto& mesh = fed.getMesh<false>();
    auto& fes = fed.getFiniteElementSpace<false>();
    const auto dim = mesh.SpaceDimension();
    // builds one contact element of the mortar discretization: the
    // quadrature, the element-local primal mass matrix and the dual basis
    // transformation A_e = D_e M_e^{-1}, see the documentation of the nested
    // structure
    const auto build_element = [&fes, dim, &mesh](
                                   const int i,
                                   const std::map<int, int>& first_dof_to_row)
        -> MortarContactElement {
      checkMortarGeometry(mesh.GetBdrElementGeometry(i));
      auto* const tr = fes.GetBdrElementTransformation(i);
      const auto* const be = fes.GetBE(i);
      if (be->GetRangeType() != mfem::FiniteElement::SCALAR) {
        raise(
            "RigidBodyUnilateralContact: the mortar discretization requires "
            "a scalar trace finite element on the contacted boundary");
      }
      auto dofs = mfem::Array<int>{};
      fes.GetBdrElementDofs(i, dofs);
      const auto n_e = dofs.Size();
      if (n_e != be->GetNodes().Size()) {
        raise(
            "RigidBodyUnilateralContact: the mortar discretization found "
            "a boundary element whose degrees of freedom do not match its "
            "finite element nodes");
      }
      const auto order = be->GetOrder();
      // the quadrature integrates the polynomials of the element-local mass
      // matrices exactly and the non polynomial gap integrands to the order
      // of the dual basis, see the dual mortar report of the bibliography
      const auto& rule =
          mfem::IntRules.Get(mesh.GetBdrElementGeometry(i), 2 * order + 2);
      auto element = MortarContactElement{};
      element.bdr_index = i;
      element.sigma = real{};
      element.dofs.reserve(n_e);
      element.rows.reserve(n_e);
      element.quadrature_points.reserve(rule.Size());
      element.quadrature_weights.reserve(rule.Size());
      element.shape.reserve(rule.Size() * n_e);
      element.shape_integrals.assign(n_e, real{});
      // the true degrees of freedom and the candidate rows of the element
      // nodes
      for (int j = 0; j != n_e; ++j) {
        auto node_dofs = std::vector<int>(dim);
        for (int d = 0; d != dim; ++d) {
          node_dofs[d] = fes.DofToVDof(dofs[j], d);
        }
        const auto it = first_dof_to_row.find(node_dofs[0]);
        if (it == first_dof_to_row.end()) {
          raise(
              "RigidBodyUnilateralContact: the mortar discretization found "
              "a node of a contact element which is not a candidate row");
        }
        element.dofs.push_back(std::move(node_dofs));
        element.rows.push_back(it->second);
      }
      // the reference positions of the quadrature points, their reference
      // surface measures and the values of the primal shape functions
      auto x = mfem::Vector(dim);
      auto shape = mfem::Vector(n_e);
      auto zero = mfem::Vector(dim);
      zero = 0.;
      for (int q = 0; q != rule.Size(); ++q) {
        const auto& ip = rule[q];
        tr->SetIntPoint(&ip);
        tr->Transform(ip, x);
        element.quadrature_points.push_back(x);
        // the quadrature weight is the rule weight times the absolute value
        // of the Jacobian determinant: the reference surface measure
        element.quadrature_weights.push_back(ip.weight * tr->Weight());
        be->CalcShape(ip, shape);
        for (int j = 0; j != n_e; ++j) {
          element.shape.push_back(shape[j]);
          element.shape_integrals[j] += ip.weight * tr->Weight() * shape[j];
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
      mfem::CalcInverse(mass, mass_inv);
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
    };  // end of build_element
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
      this->mortar_contact_elements.push_back(
          build_element(i, first_dof_to_row));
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
  }  // end of RigidBodyUnilateralContact::buildMortarContactElements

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
        // positive
        auto n_b = mfem::Vector(this->mesh_dimension);
        n_b = 0.0;
        for (const auto r : element.rows) {
          for (int d = 0; d != this->mesh_dimension; ++d) {
            n_b[d] += this->row_boundary_normals[r][d];
          }
        }
        auto dot = real{};
        for (int d = 0; d != this->mesh_dimension; ++d) {
          dot += n[d] * n_b[d];
        }
        if (tfel::math::ieee754::fpclassify(dot) == FP_ZERO) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::orientMortarElements: the normal "
              "of the rigid body outer surface is orthogonal to the normal of "
              "the elastic boundary at one of the contact elements");
          return false;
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
    // audit finding
    const auto n_rows = static_cast<int>(this->row_scales.size());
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
          // deformed position at the current estimate of the unknowns
          for (int d = 0; d != this->mesh_dimension; ++d) {
            x[d] = element.quadrature_points[q][d];
            if (u != nullptr) {
              for (int j = 0; j != n_e; ++j) {
                x[d] += element.shape[q * n_e + j] * (*u)[element.dofs[j][d]];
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
            return false;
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
          row_gaps_acc[r] += g_i;
          if (!rebuild_rows) {
            continue;
          }
          for (int d = 0; d != this->mesh_dimension; ++d) {
            row_normals_acc[r][d] += v[d];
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

  bool RigidBodyUnilateralContact::refreshMortarRowGeometry(
      Context& ctx,
      const mfem::Vector& u,
      std::vector<real>& gaps,
      real& normal_change,
      real& gap_change) noexcept {
    // the distances and the normals at the deformed position of the
    // quadrature points are computed first, so that the candidate rows and
    // the row gaps are left unchanged on failure, see the A33 audit finding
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
    // estimate of the unknowns
    this->gap_work.SetSize(this->candidate_matrix->Height());
    this->candidate_matrix->Mult(u, this->gap_work);
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      this->row_gaps[r] = this->gap_work[r] + new_gaps[r];
    }
    // the output is the pure weighted gap at the deformed position of the
    // quadrature points, as the distances output by refreshRowGeometry: the
    // active-set method decides the membership with it, the stored row gaps
    // following the invariant above
    gaps = new_gaps;
    this->updateRowBodyDisplacements(u);
    return true;
  }  // end of RigidBodyUnilateralContact::refreshMortarRowGeometry

  bool RigidBodyUnilateralContact::buildCandidateRowsMortar(Context& ctx,
                                                            const bool orient) {
    // the mortar contact elements are built by the constructors, from the
    // reference geometry: they must exist here
    if (this->mortar_contact_elements.empty()) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::buildCandidateRowsMortar: the mortar "
          "contact elements are not available, which happens in parallel "
          "computations only, the mortar discretization not supporting them "
          "yet, see issue #553");
      return false;
    }
    // the orientation factors of the elements are fixed by the normal of
    // the rigid body outer surface at the initial time, as for the
    // node-to-segment rows
    if (!this->orientMortarElements(ctx, orient, 0.0)) {
      return false;
    }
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
    for (const auto& element : this->mortar_contact_elements) {
      const auto n_e = static_cast<int>(element.rows.size());
      const auto n_q = static_cast<int>(element.quadrature_points.size());
      auto x = mfem::Vector(this->mesh_dimension);
      for (int i = 0; i != n_e; ++i) {
        const auto r = element.rows[i];
        if (!this->active_rows[r]) {
          continue;
        }
        const auto exposed = this->exposed_normal_rows[r];
        if ((exposed < 0) || (exposed >= row_multipliers.Size())) {
          continue;
        }
        const auto lambda = row_multipliers[exposed];
        if (lambda == real{}) {
          continue;
        }
        for (int q = 0; q != n_q; ++q) {
          // the deformed position of the quadrature point
          for (int d = 0; d != this->mesh_dimension; ++d) {
            x[d] = element.quadrature_points[q][d];
            for (int j = 0; j != n_e; ++j) {
              x[d] += element.shape[q * n_e + j] * u[element.dofs[j][d]];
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
                      hessian.Add(element.dofs[k][a], element.dofs[l][b], v);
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
                      hessian.Add(element.dofs[k][a], element.dofs[l][b], v);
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
      std::vector<std::vector<MortarTangentRow>>& rows_out) const {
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
      if ((!this->active_rows[r]) || (this->sticking_rows[r] == 0)) {
        continue;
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
              const auto r2 = element.rows[k2];
              // the weighted tangential displacement at the beginning of the
              // time step, relative to the rigid body
              auto ref = real{};
              for (int d = 0; d != this->mesh_dimension; ++d) {
                ref += t[d] *
                       (this->row_reference_displacements[r2][d] +
                        this->row_body_displacements[r2][d]);
              }
              row.rhs += w * ref;
              for (int d = 0; d != this->mesh_dimension; ++d) {
                const auto v = w * t[d];
                if (v == real{}) {
                  continue;
                }
                const auto col = element.dofs[k2][d];
                if (has_u && is_essential(col)) {
                  row.rhs -= v * this->last_contact_u[col];
                  continue;
                }
                entries[col] += v;
              }
            }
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