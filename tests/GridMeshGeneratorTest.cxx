/*!
 * \file   tests/GridMeshGeneratorTest.cxx
 * \brief  Tests of the `Grid` mesh generator
 * \author Thomas Helfer
 */

#include <cassert>
#include <cmath>
#include <exception>
#include <string>
#include <vector>

#include <mfem/mesh/mesh.hpp>

#include "MGIS/Context.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/Parameters.hxx"

using namespace mfem_mgis;

//! \brief checks that the construction of the mesh discretization fails
static bool expectFailure(const Parameters& params) {
  auto ctx = mgis::Context{};
  try {
    auto md = MeshDiscretization{ctx, params};
    // touch the mesh in order to force the generation
    auto mesh = md.getMeshPointer<false>();
    return !mesh;
  } catch (const std::exception&) {
    return true;
  }
}  // end of expectFailure

//! \brief tests the generation of a 1D grid
static void test1DGrid() {
  auto ctx = mgis::Context{};
  auto md = MeshDiscretization{
      ctx,
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 1},
                 {"Length", 2.5},
                 {"NumberOfElement", 30}}};
  auto mesh = md.getMeshPointer<false>();
  assert(mesh->GetDimension() == 1);
  assert(mesh->GetNV() == 31);
  assert(mesh->GetNE() == 30);
  // the grid spans [0, 2.5]
  assert(std::abs(mesh->GetVertex(0)[0]) < 1e-12);
  assert(std::abs(mesh->GetVertex(30)[0] - 2.5) < 1e-12);
  assert(std::abs(mesh->GetVertex(15)[0] - 1.25) < 1e-12);
  // boundaries: 1 = left, 2 = right
  assert(mesh->bdr_attributes.Size() == 2);
  assert(mesh->bdr_attributes[0] == 1);
  assert(mesh->bdr_attributes[1] == 2);
  // the elements belong to the material whose identifier is 1
  assert(mesh->attributes.Size() == 1);
  assert(mesh->attributes[0] == 1);
}  // end of test1DGrid

//! \brief tests the generation of a centred 1D grid
static void test1DGridWithCenter() {
  auto ctx = mgis::Context{};
  auto md = MeshDiscretization{
      ctx,
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 1},
                 {"Length", 2.},
                 {"NumberOfElement", 4},
                 {"CenterPosition", 5.}}};
  auto mesh = md.getMeshPointer<false>();
  assert(mesh->GetNV() == 5);
  assert(mesh->GetNE() == 4);
  // the grid spans [4, 6]
  assert(std::abs(mesh->GetVertex(0)[0] - 4.) < 1e-12);
  assert(std::abs(mesh->GetVertex(4)[0] - 6.) < 1e-12);
}  // end of test1DGridWithCenter

//! \brief tests the generation of a 2D grid
static void test2DGrid() {
  auto ctx = mgis::Context{};
  auto md = MeshDiscretization{
      ctx,
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 2},
                 {"Lengths", Parameter::from(std::vector<real>{2.5, 0.25})},
                 {"NumberOfElements",
                  Parameter::from(std::vector<int>{30, 1})}}};
  auto mesh = md.getMeshPointer<false>();
  assert(mesh->GetDimension() == 2);
  assert(mesh->GetNV() == 62);
  assert(mesh->GetNE() == 30);
  // the grid spans [0, 2.5] x [0, 0.25]
  real xmin = mesh->GetVertex(0)[0];
  real xmax = xmin;
  real ymin = mesh->GetVertex(0)[1];
  real ymax = ymin;
  for (int i = 0; i < mesh->GetNV(); ++i) {
    xmin = std::min(xmin, mesh->GetVertex(i)[0]);
    xmax = std::max(xmax, mesh->GetVertex(i)[0]);
    ymin = std::min(ymin, mesh->GetVertex(i)[1]);
    ymax = std::max(ymax, mesh->GetVertex(i)[1]);
  }
  assert(std::abs(xmin) < 1e-12);
  assert(std::abs(xmax - 2.5) < 1e-12);
  assert(std::abs(ymin) < 1e-12);
  assert(std::abs(ymax - 0.25) < 1e-12);
  // boundaries: 1 = bottom, 2 = right, 3 = top, 4 = left
  assert(mesh->bdr_attributes.Size() == 4);
  assert(mesh->bdr_attributes[0] == 1);
  assert(mesh->bdr_attributes[1] == 2);
  assert(mesh->bdr_attributes[2] == 3);
  assert(mesh->bdr_attributes[3] == 4);
  // the elements belong to the material whose identifier is 1
  assert(mesh->attributes.Size() == 1);
  assert(mesh->attributes[0] == 1);
}  // end of test2DGrid

//! \brief tests the generation of a centred 2D grid with named entities
static void test2DGridWithCenterAndNames() {
  auto ctx = mgis::Context{};
  auto md = MeshDiscretization{
      ctx,
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 2},
                 {"Lengths", Parameter::from(std::vector<real>{1., 1.})},
                 {"NumberOfElements",
                  Parameter::from(std::vector<int>{2, 2})},
                 {"CenterPosition",
                  Parameter::from(std::vector<real>{1., 2.})},
                 {"Materials", Parameters{{"bar", 1}}},
                 {"Boundaries",
                  Parameters{{"left", 4},
                             {"right", 2},
                             {"bottom", 1},
                             {"top", 3}}}}};
  auto mesh = md.getMeshPointer<false>();
  assert(mesh->GetNV() == 9);
  assert(mesh->GetNE() == 4);
  // the grid spans [0.5, 1.5] x [1.5, 2.5]
  real xmin = mesh->GetVertex(0)[0];
  real xmax = xmin;
  real ymin = mesh->GetVertex(0)[1];
  real ymax = ymin;
  for (int i = 0; i < mesh->GetNV(); ++i) {
    xmin = std::min(xmin, mesh->GetVertex(i)[0]);
    xmax = std::max(xmax, mesh->GetVertex(i)[0]);
    ymin = std::min(ymin, mesh->GetVertex(i)[1]);
    ymax = std::max(ymax, mesh->GetVertex(i)[1]);
  }
  assert(std::abs(xmin - 0.5) < 1e-12);
  assert(std::abs(xmax - 1.5) < 1e-12);
  assert(std::abs(ymin - 1.5) < 1e-12);
  assert(std::abs(ymax - 2.5) < 1e-12);
  auto mnames = md.getMaterialsNames();
  assert(mnames.size() == 1);
  assert(mnames.at(1) == "bar");
  auto bnames = md.getBoundariesNames();
  assert(bnames.size() == 4);
  assert(bnames.at(1) == "bottom");
  assert(bnames.at(2) == "right");
  assert(bnames.at(3) == "top");
  assert(bnames.at(4) == "left");
}  // end of test2DGridWithCenterAndNames

//! \brief tests the validation of the parameters
static void testValidation() {
  // unsupported space dimension
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 3},
                                  {"Lengths",
                                   Parameter::from(
                                       std::vector<real>{1., 1., 1.})},
                                  {"NumberOfElements",
                                   Parameter::from(
                                       std::vector<int>{1, 1, 1})}}));
  // unsupported mesh generator
  assert(expectFailure(Parameters{{"MeshGenerator", "Foo"},
                                  {"SpaceDimension", 1},
                                  {"Length", 1.},
                                  {"NumberOfElement", 1}}));
  // MeshFileName cannot be used along with MeshGenerator
  assert(expectFailure(
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 1},
                 {"Length", 1.},
                 {"NumberOfElement", 1},
                 {"MeshFileName", "whatever.mesh"}}));
  // neither MeshFileName nor MeshGenerator
  assert(expectFailure(Parameters{{"SpaceDimension", 1}}));
  // missing SpaceDimension
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"Length", 1.},
                                  {"NumberOfElement", 1}}));
  // Lengths and NumberOfElements cannot be used in 1D
  assert(expectFailure(
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 1},
                 {"Lengths", Parameter::from(std::vector<real>{1.})},
                 {"NumberOfElement", 1}}));
  // Length and NumberOfElement cannot be used in 2D
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 2},
                                  {"Lengths",
                                   Parameter::from(std::vector<real>{1., 1.})},
                                  {"NumberOfElements",
                                   Parameter::from(std::vector<int>{1, 1})},
                                  {"Length", 1.}}));
  // invalid lengths
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 1},
                                  {"Length", 0.},
                                  {"NumberOfElement", 1}}));
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 1},
                                  {"Length", -1.},
                                  {"NumberOfElement", 1}}));
  // invalid number of elements
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 1},
                                  {"Length", 1.},
                                  {"NumberOfElement", 0}}));
  // invalid CenterPosition
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 1},
                                  {"Length", 1.},
                                  {"NumberOfElement", 1},
                                  {"CenterPosition",
                                   Parameter::from(std::vector<real>{0.})}}));
  assert(expectFailure(Parameters{{"MeshGenerator", "Grid"},
                                  {"SpaceDimension", 2},
                                  {"Lengths",
                                   Parameter::from(std::vector<real>{1., 1.})},
                                  {"NumberOfElements",
                                   Parameter::from(std::vector<int>{1, 1})},
                                  {"CenterPosition",
                                   Parameter::from(std::vector<real>{0.})}}));
  // MeshReadMode must be FromScratch when MeshGenerator is used
  assert(expectFailure(
      Parameters{{"MeshGenerator", "Grid"},
                 {"SpaceDimension", 1},
                 {"Length", 1.},
                 {"NumberOfElement", 1},
                 {"MeshReadMode", "Restart"}}));
}  // end of testValidation

int main() {
  test1DGrid();
  test1DGridWithCenter();
  test2DGrid();
  test2DGridWithCenterAndNames();
  testValidation();
  return 0;
}