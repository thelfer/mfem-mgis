/*!
 * \file   tests/unit_tests/GetCoordinatesTest.cxx
 * \brief  This test checks the `getCoordinates` functions: the dof function
 * built on a dof space and the partial quadrature function built on a partial
 * quadrature space. The values are checked against the vertices of the mesh
 * for a first-order discretization and against the `evaluate` machinery for
 * the partial quadrature functions.
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/DOFSpace.hxx"
#include "MFEMMGIS/DOFFunction.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"

struct {
  const char* mesh_file = nullptr;
  int parallel = 0;
  int order = 1;
} parameters;

/*!
 * \return the integration rule used by the partial quadrature spaces
 * \param[in] e: finite element
 * \param[in] tr: element transformation
 *
 * \note this rule has more than one integration point for all the elements
 * of the test meshes.
 */
static const mfem::IntegrationRule& getIntegrationRule(
    const mfem::FiniteElement& e,
    const mfem::ElementTransformation& tr) noexcept {
  return mfem::IntRules.Get(e.GetGeomType(), 2 * tr.OrderGrad(&e) + 2);
}  // end of getIntegrationRule

struct GetCoordinatesTest final : public tfel::tests::TestCase {
  GetCoordinatesTest()
      : tfel::tests::TestCase("MFEMMGIS", "GetCoordinatesTest") {}
  tfel::tests::TestResult execute() override {
    this->testDofCoordinates();
    this->testQuadratureCoordinates();
    return this->result;
  }  // end of execute

 private:
  //! \brief tolerance
  static constexpr auto eps = mfem_mgis::real{1e-12};
  /*!
   * \return a finite element discretization built on the given mesh file
   * \param[in, out] ctx: execution context
   */
  static mfem_mgis::FiniteElementDiscretization makeFiniteElementDiscretization(
      mfem_mgis::Context& ctx) {
    return mfem_mgis::FiniteElementDiscretization{
        ctx,
        {{"MeshFileName", parameters.mesh_file},
         {"FiniteElementFamily", "H1"},
         {"FiniteElementOrder", parameters.order},
         {"UnknownsSize", 1},
         {"Parallel", bool(parameters.parallel)}}};
  }
  /*!
   * \brief check the dof function built on the dof space defined on the
   * material covering the whole mesh
   * \param[in, out] ctx: execution context
   */
  void testDofCoordinates() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = makeFiniteElementDiscretization(ctx);
    const auto& md = static_cast<const MeshDiscretization&>(fed);
    const auto dim = getSpaceDimension(md);
    // the dof space is defined on the material covering the whole mesh
    const auto space = DOFSpace(fed, MaterialIdentifier{.id = 1});
    const auto coords = getCoordinates(ctx, space);
    TFEL_TESTS_CHECK_EQUAL(coords.getNumberOfComponents(), dim);
    TFEL_TESTS_CHECK_EQUAL(coords.getSpaceSize(), space.getSpaceSize());
    TFEL_TESTS_CHECK_EQUAL(coords.getSpace().getSpaceSize(),
                           space.getSpaceSize());
    // for a first-order discretization the degrees of freedom are the
    // vertices of the mesh: the values shall be the coordinates of the
    // vertices associated with the degrees of freedom of the cells
    if (parameters.order == 1) {
      const auto& mesh = fed.getMesh<false>();
      auto vertices = mfem::Vector{};
      mesh.GetVertices(vertices);
      const auto nv = static_cast<size_type>(vertices.Size()) / dim;
      // the material covers the whole mesh: every degree of freedom appears
      // exactly once in the space
      TFEL_TESTS_CHECK_EQUAL(nv, space.getSpaceSize());
      for (size_type c = 0; c != space.getNumberOfCells(); ++c) {
        const auto points = space.getCellPoints(c);
        for (size_type p = 0; p != points.size(); ++p) {
          const auto d = points[p];
          const auto values = coords(c, p);
          for (size_type k = 0; k != dim; ++k) {
            // the vertices are stored component-major
            const auto r = vertices[static_cast<int>(k) * nv + d];
            TFEL_TESTS_CHECK_LT(std::abs(values[k] - r), eps);
          }
        }
      }
    }
  }  // end of testDofCoordinates
  /*!
   * \brief check the partial quadrature function built on a partial
   * quadrature space, on a material and on a boundary
   * \param[in, out] ctx: execution context
   */
  void testQuadratureCoordinates() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = makeFiniteElementDiscretization(ctx);
    const auto& md = static_cast<const MeshDiscretization&>(fed);
    const auto dim = getSpaceDimension(md);
    // material
    const auto mqspace =
        PartialQuadratureSpace(fed, MaterialIdentifier{.id = 1},
                               &getIntegrationRule);
    this->checkQuadratureCoordinates(
        ctx, mqspace, getCoordinates(ctx, mqspace), dim);
    // boundary: cube2d.msh has three boundaries: 2, 3 and 4
    const auto bqspace =
        PartialQuadratureSpace(fed, BoundaryIdentifier{.id = 2},
                               &getIntegrationRule);
    this->checkQuadratureCoordinates(
        ctx, bqspace, getCoordinates(ctx, bqspace), dim);
  }  // end of testQuadratureCoordinates
  /*!
   * \brief check that the values of a partial quadrature function are the
   * coordinates of the integration points
   * \param[in, out] ctx: execution context
   * \param[in] s: partial quadrature space
   * \param[in] f: partial quadrature function
   * \param[in] dim: space dimension of the mesh
   */
  void checkQuadratureCoordinates(
      mfem_mgis::Context& ctx,
      const mfem_mgis::PartialQuadratureSpace& s,
      const mfem_mgis::PartialQuadratureFunction& f,
      const mfem_mgis::size_type dim) {
    using namespace mfem_mgis;
    static_cast<void>(ctx);
    TFEL_TESTS_CHECK_EQUAL(f.getNumberOfComponents(), dim);
    TFEL_TESTS_CHECK(getSpaceSize(f.getPartialQuadratureSpace()) ==
                     getSpaceSize(s));
    // each component shall be the k-th physical coordinate of the
    // integration point, as computed by the `evaluate` machinery
    for (size_type k = 0; k != dim; ++k) {
      auto ref = PartialQuadratureFunction::evaluate(
          s, [k](const mfem::FiniteElement&,
                 mfem::ElementTransformation& tr) {
            auto p = mfem::Vector{};
            tr.Transform(tr.GetIntPoint(), p);
            return p[k];
          });
      TFEL_TESTS_ASSERT(isValid(ref));
      for (const auto& [i, o] : s.getOffsets()) {
        static_cast<void>(o);
        for (size_type g = 0; g != s.getNumberOfQuadraturePoints(i); ++g) {
          const auto values = f.getIntegrationPointValues(i, g);
          TFEL_TESTS_CHECK_LT(std::abs(values[k] -
                                       ref->getIntegrationPointValue(i, g)),
                              eps);
        }
      }
    }
  }  // end of checkQuadratureCoordinates
};

TFEL_TESTS_GENERATE_PROXY(GetCoordinatesTest, "GetCoordinatesTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&parameters.order, "-o", "--order",
                 "Finite element order (polynomial degree).");
  args.AddOption(&parameters.parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (parameters.mesh_file == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  const auto mesh = std::filesystem::path(parameters.mesh_file).stem().string();
  m.addXMLTestOutput("GetCoordinatesTest-" + mesh + "-" +
                     std::to_string(parameters.order) + ".xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main