/*!
 * \file   tests/unit_tests/MeshDiscretizationTest.cxx
 * \brief  Tests of the `MeshDiscretization` class
 * \author Thomas Helfer
 * \date   14/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <tuple>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <cstdlib>
#include <iostream>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/MPI.hxx"

struct TestParameters {
  const char* mesh_file = nullptr;
  int parallel = 0;
};  // end of struct TestParameters

auto parameters = TestParameters{};
auto ctx = mgis::Context{};

static void parseCommandLineOptions(int argc, char** argv) {
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&parameters.parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (parameters.mesh_file == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
}  // end of parseCommandLineOptions

struct MeshDiscretizationTest final : public tfel::tests::TestCase {
  MeshDiscretizationTest()
      : tfel::tests::TestCase("MFEMMGIS", "MeshDiscretizationTest") {
  }  // end of MeshDiscretizationTest
  tfel::tests::TestResult execute() override {
#ifdef MFEM_USE_MPI
    if (parameters.parallel == 1) {
      this->test1<true>();
      this->test2<true>();
      this->test3<true>();
      this->test4<true>();
      this->test5<true>();
    }
#endif /* MFEM_USE_MPI */
    if (parameters.parallel == 0) {
      this->test1<false>();
      this->test2<false>();
      this->test3<false>();
      this->test4<false>();
      this->test5<false>();
    }
    return this->result;
  }

 private:
  template <bool parallel>
  void test1() {
    using namespace mfem_mgis;
    auto omesh = construct<MeshDiscretization>(
        ctx,
        Parameters{{"MeshFileName", parameters.mesh_file},
                   {"NumberOfUniformRefinements", parameters.parallel ? 1 : 0},
                   {"Materials", dict{{"Attr1", 1}, {"Attr2", 2}}},
                   {"Boundaries", dict{{"left", 1}, {"right", 2}}},
                   {"Parallel", bool(parameters.parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh));
    TFEL_TESTS_CHECK(omesh->manages(omesh->template getMesh<parallel>()));
    const auto osm1a = omesh->template getSubMesh<parallel>(
        ctx, "Attr1", MeshDiscretization::Location::ON_MATERIALS);
    TFEL_TESTS_ASSERT(isValid(osm1a));
    TFEL_TESTS_CHECK(omesh->manages(*osm1a));
    const auto ook1 = omesh->isDefinedOnMaterials(ctx, *osm1a);
    TFEL_TESTS_ASSERT(isValid(ook1));
    TFEL_TESTS_CHECK(*ook1);
    const auto ook2 = omesh->isDefinedOnBoundaries(ctx, *osm1a);
    TFEL_TESTS_ASSERT(isValid(ook2));
    TFEL_TESTS_CHECK(!(*ook2));
    const auto& attr1 = osm1a->attributes;
    TFEL_TESTS_ASSERT(attr1.Size() == 1);
    TFEL_TESTS_CHECK_EQUAL(attr1[0], 1);
    //
    const auto osm1b = omesh->template getSubMesh<parallel>(
        ctx, 1, MeshDiscretization::Location::ON_MATERIALS);
    TFEL_TESTS_ASSERT(isValid(osm1b));
    TFEL_TESTS_CHECK(omesh->manages(*osm1b));
    TFEL_TESTS_CHECK(&(*osm1a) == &(*osm1b));
    //
    const auto osm2 = omesh->template getSubMesh<parallel>(
        ctx, "Attr2", MeshDiscretization::Location::ON_MATERIALS);
    TFEL_TESTS_CHECK(omesh->manages(*osm2));
    TFEL_TESTS_CHECK(&(*osm1a) != &(*osm2));
    const auto& attr2 = osm2->attributes;
    TFEL_TESTS_ASSERT(attr2.Size() == 1);
    TFEL_TESTS_CHECK_EQUAL(attr2[0], 2);
    const auto osm3 = omesh->template getSubMesh<parallel>(
        ctx, list{"Attr1", "Attr2"},
        MeshDiscretization::Location::ON_MATERIALS);
    TFEL_TESTS_CHECK(isInvalid(osm3));
    if (parameters.parallel) {
      TFEL_TESTS_CHECK_EQUAL(
          ctx.getRawErrorMessage(),
          "can't create a parallel sub mesh on all materials");
    } else {
      TFEL_TESTS_CHECK_EQUAL(
          ctx.getRawErrorMessage(),
          "can't create a sequential sub mesh on all materials");
    }
    //
    const auto osm4 = omesh->template getSubMesh<parallel>(
        ctx, "Att1", MeshDiscretization::Location::ON_MATERIALS);
    TFEL_TESTS_ASSERT(isInvalid(osm4));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "getMaterialsIdentifiers: no material matching "
                           "regular expression 'Att1'");
    //
    const auto osm5 = omesh->template getSubMesh<parallel>(
        ctx, list{-1, -2, -3}, MeshDiscretization::Location::ON_MATERIALS);
    TFEL_TESTS_ASSERT(isInvalid(osm5));
    TFEL_TESTS_CHECK_EQUAL(
        ctx.getRawErrorMessage(),
        "getMaterialsIdentifiers: no material associated with attribute '-1'");
    //
    const auto obsm1 = omesh->template getSubMesh<parallel>(
        ctx, list{"left", "right"},
        MeshDiscretization::Location::ON_BOUNDARIES);
    TFEL_TESTS_ASSERT(isValid(obsm1));
    TFEL_TESTS_CHECK(omesh->manages(*obsm1));
    const auto ook3 = omesh->isDefinedOnMaterials(ctx, *obsm1);
    TFEL_TESTS_ASSERT(isValid(ook3));
    TFEL_TESTS_CHECK(!(*ook3));
    const auto ook4 = omesh->isDefinedOnBoundaries(ctx, *obsm1);
    TFEL_TESTS_ASSERT(isValid(ook4));
    TFEL_TESTS_CHECK(*ook4);
    const auto& attr3 = obsm1->attributes;
    TFEL_TESTS_ASSERT(attr3.Size() == 2);
    TFEL_TESTS_CHECK_EQUAL(attr3[0], 1);
    TFEL_TESTS_CHECK_EQUAL(attr3[1], 2);
    // check that attributes are indeed sorted
    const auto obsm2 = omesh->template getSubMesh<parallel>(
        ctx, list{"right", "left"},
        MeshDiscretization::Location::ON_BOUNDARIES);
    TFEL_TESTS_ASSERT(isValid(obsm2));
    TFEL_TESTS_CHECK(omesh->manages(*obsm2));
    TFEL_TESTS_CHECK_EQUAL(&(*obsm1), &(*obsm2));
    // an attribute can't appear twice or more
    const auto obsm3 = omesh->template getSubMesh<parallel>(
        ctx, list{"right", "right"},
        MeshDiscretization::Location::ON_BOUNDARIES);
    TFEL_TESTS_CHECK(isInvalid(obsm3));
    TFEL_TESTS_CHECK_EQUAL(
        ctx.getRawErrorMessage(),
        "getBoundariesIdentifiers: identifier '2' multiply selected");
    // bad boundary attribute
    const auto obsm4 = omesh->template getSubMesh<parallel>(
        ctx, -1, MeshDiscretization::Location::ON_BOUNDARIES);
    TFEL_TESTS_CHECK(isInvalid(obsm4));
    TFEL_TESTS_CHECK_EQUAL(
        ctx.getRawErrorMessage(),
        "getBoundariesIdentifiers: no boundary associated with attribute '-1'");
    // creating a sub mesh not managed by the mesh description
    auto mids = mfem::Array<size_type>{1};
    mids[0] = 1;
    auto sm = SubMesh<parallel>::CreateFromDomain(
        *(omesh->template getMutableMeshPointer<parallel>()), mids);
    TFEL_TESTS_CHECK(!omesh->manages(sm));
  }  // end of test1
  //! \brief MPI functions on a mesh discretization
  template <bool parallel>
  void test2() {
    using namespace mfem_mgis;
    auto omesh = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshFileName", parameters.mesh_file},
                        {"Parallel", bool(parameters.parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh));
    TFEL_TESTS_CHECK_EQUAL(isMPIMainProcess(*omesh),
                           isMPIMainProcessForDefaultCommunicator());
    TFEL_TESTS_CHECK_EQUAL(getMPIRank(*omesh),
                           getMPIRankForDefaultCommunicator());
    TFEL_TESTS_CHECK_EQUAL(getMPISize(*omesh),
                           getMPISizeForDefaultCommunicator());
  }  // end of test2
  //! \brief gathering the error messages of all processes
  template <bool parallel>
  void test3() {
    using namespace mfem_mgis;
    auto omesh = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshFileName", parameters.mesh_file},
                        {"Parallel", bool(parameters.parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh));
    const auto rank = getMPIRank(*omesh);
    const auto size = getMPISize(*omesh);
    const auto report = [](const std::string& msg) {
      std::ignore = ctx.registerErrorMessageWithoutSourceLocation(msg);
    };
    // no error message
    synchronize(ctx, *omesh);
    TFEL_TESTS_CHECK(ctx.empty());
    // the same error message on all processes
    report("error");
    synchronize(ctx, *omesh);
    TFEL_TESTS_CHECK_EQUAL(ctx.getErrorMessage(), "error");
    // an error message on the last process only
    if (rank == size - 1) {
      report("error on the last process");
    }
    synchronize(ctx, *omesh);
    TFEL_TESTS_CHECK_EQUAL(ctx.getErrorMessage(), "error on the last process");
    // a different error message on each process
    report("error " + std::to_string(rank));
    synchronize(ctx, *omesh);
    auto e1 = std::string{"error 0"};
    if (size > 1) {
      e1.clear();
      for (int r = 0; r != size; ++r) {
        if (r != 0) {
          e1 += '\n';
        }
        e1 += "- Error on rank " + std::to_string(r) + ": error " +
              std::to_string(r);
      }
    }
    TFEL_TESTS_CHECK_EQUAL(ctx.getErrorMessage(), e1);
    // a multiline error message on the first process
    if (rank == 0) {
      report("first line\nsecond line");
    } else {
      report("error " + std::to_string(rank));
    }
    synchronize(ctx, *omesh);
    auto e2 = std::string{"first line\nsecond line"};
    if (size > 1) {
      e2 = "# Error on rank 0\n\nfirst line\nsecond line";
      for (int r = 1; r != size; ++r) {
        e2 += "\n\n# Error on rank " + std::to_string(r) + "\n\nerror " +
              std::to_string(r);
      }
    }
    TFEL_TESTS_CHECK_EQUAL(ctx.getErrorMessage(), e2);
  }  // end of test3
  //! \brief tests of the mesh generator
  template <bool parallel>
  void test4() {
    using namespace mfem_mgis;
    if constexpr (!parallel) {
      // a one-dimensional mesh spanning [1.5,2.5] and made of 4 segments
      auto omesh1 = construct<MeshDiscretization>(
          ctx,
          Parameters{
              {"MeshGenerator",
               dict{{"CartesianMesh", dict{{"SpaceDimension", 1},
                                           {"Lengths", list{1.0}},
                                           {"CenterPosition", list{2.0}},
                                           {"NumberOfElements", list{4}}}}}},
              {"Parallel", bool(parallel)}});
      TFEL_TESTS_ASSERT(isValid(omesh1));
      TFEL_TESTS_CHECK(omesh1->manages(omesh1->template getMesh<parallel>()));
      const auto& mesh1 = omesh1->template getMesh<false>();
      TFEL_TESTS_CHECK_EQUAL(mesh1.SpaceDimension(), 1);
      TFEL_TESTS_CHECK_EQUAL(mesh1.GetNE(), 4);
      TFEL_TESTS_CHECK_EQUAL(mesh1.GetNV(), 5);
      TFEL_TESTS_CHECK(std::abs(mesh1.GetVertex(0)[0] - 1.5) < 1.e-14);
      TFEL_TESTS_CHECK(std::abs(mesh1.GetVertex(4)[0] - 2.5) < 1.e-14);
    }
    // a two-dimensional mesh spanning [-1,1]x[-2,2] and made of 16 quads
    auto omesh2 = construct<MeshDiscretization>(
        ctx,
        Parameters{
            {"MeshGenerator",
             dict{{"CartesianMesh", dict{{"SpaceDimension", 2},
                                         {"Lengths", list{2.0, 4.0}},
                                         {"CenterPosition", list{0.0, 0.0}},
                                         {"NumberOfElements", list{2, 2}}}}}},
            {"NumberOfUniformRefinements", 1},
            {"Parallel", bool(parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh2));
    TFEL_TESTS_CHECK(omesh2->manages(omesh2->template getMesh<parallel>()));
    if constexpr (!parallel) {
      const auto& mesh2 = omesh2->template getMesh<false>();
      TFEL_TESTS_CHECK_EQUAL(mesh2.SpaceDimension(), 2);
      TFEL_TESTS_CHECK_EQUAL(mesh2.GetNE(), 16);
      auto min_x = std::numeric_limits<real>::max();
      auto max_x = std::numeric_limits<real>::lowest();
      auto min_y = std::numeric_limits<real>::max();
      auto max_y = std::numeric_limits<real>::lowest();
      for (int i = 0; i != mesh2.GetNV(); ++i) {
        const auto* v = mesh2.GetVertex(i);
        min_x = std::min(min_x, v[0]);
        max_x = std::max(max_x, v[0]);
        min_y = std::min(min_y, v[1]);
        max_y = std::max(max_y, v[1]);
      }
      TFEL_TESTS_CHECK(std::abs(min_x + 1.0) < 1.e-14);
      TFEL_TESTS_CHECK(std::abs(max_x - 1.0) < 1.e-14);
      TFEL_TESTS_CHECK(std::abs(min_y + 2.0) < 1.e-14);
      TFEL_TESTS_CHECK(std::abs(max_y - 2.0) < 1.e-14);
    }
    // a three-dimensional mesh spanning [-0.5,0.5]x[-1,1]x[-1.5,1.5] and made
    // of 4 hexahedra
    auto omesh3 = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshGenerator",
                         dict{{"CartesianMesh",
                               dict{{"SpaceDimension", 3},
                                    {"Lengths", list{1.0, 2.0, 3.0}},
                                    {"CenterPosition", list{0.0, 0.0, 0.0}},
                                    {"NumberOfElements", list{1, 2, 2}}}}}},
                        {"Parallel", bool(parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh3));
    TFEL_TESTS_CHECK(omesh3->manages(omesh3->template getMesh<parallel>()));
    if constexpr (!parallel) {
      const auto& mesh3 = omesh3->template getMesh<false>();
      TFEL_TESTS_CHECK_EQUAL(mesh3.SpaceDimension(), 3);
      TFEL_TESTS_CHECK_EQUAL(mesh3.GetNE(), 4);
      TFEL_TESTS_CHECK_EQUAL(mesh3.GetNV(), 18);
      auto min_z = std::numeric_limits<real>::max();
      auto max_z = std::numeric_limits<real>::lowest();
      for (int i = 0; i != mesh3.GetNV(); ++i) {
        const auto* v = mesh3.GetVertex(i);
        min_z = std::min(min_z, v[2]);
        max_z = std::max(max_z, v[2]);
      }
      TFEL_TESTS_CHECK(std::abs(min_z + 1.5) < 1.e-14);
      TFEL_TESTS_CHECK(std::abs(max_z - 1.5) < 1.e-14);
    }
    if constexpr (!parallel) {
      // MeshReadMode can be used with MeshFileName
      auto omesh4 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshFileName", parameters.mesh_file},
                          {"MeshReadMode", "FromScratch"}});
      TFEL_TESTS_ASSERT(isValid(omesh4));
      // MeshFileName and MeshGenerator are exclusive
      auto oinvalid1 = construct<MeshDiscretization>(
          ctx,
          Parameters{
              {"MeshFileName", parameters.mesh_file},
              {"MeshGenerator",
               dict{{"CartesianMesh", dict{{"SpaceDimension", 1},
                                           {"Lengths", list{1.0}},
                                           {"CenterPosition", list{0.0}},
                                           {"NumberOfElements", list{1}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid1));
      TFEL_TESTS_CHECK_EQUAL(
          ctx.getRawErrorMessage(),
          "parameters 'MeshFileName' and 'MeshGenerator' are exclusive: only "
          "one shall be defined");
      // MeshReadMode requires MeshFileName
      auto oinvalid2 = construct<MeshDiscretization>(
          ctx,
          Parameters{
              {"MeshReadMode", "FromScratch"},
              {"MeshGenerator",
               dict{{"CartesianMesh", dict{{"SpaceDimension", 1},
                                           {"Lengths", list{1.0}},
                                           {"CenterPosition", list{0.0}},
                                           {"NumberOfElements", list{1}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid2));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "parameter 'MeshReadMode' requires parameter "
                             "'MeshFileName'");
      // one of MeshFileName or MeshGenerator must be defined
      auto oinvalid3 = construct<MeshDiscretization>(ctx, Parameters{});
      TFEL_TESTS_CHECK(isInvalid(oinvalid3));
      TFEL_TESTS_CHECK_EQUAL(
          ctx.getRawErrorMessage(),
          "one of the following parameter must be defined: 'MeshFileName', "
          "'MeshGenerator'");
      // unknown mesh generator
      auto oinvalid4 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshGenerator", dict{{"Foo", dict{}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid4));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "unsupported mesh generator 'Foo'");
      // invalid space dimension
      auto oinvalid5 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshGenerator",
                           dict{{"CartesianMesh",
                                 dict{{"SpaceDimension", 4},
                                      {"Lengths", list{1.0}},
                                      {"CenterPosition", list{0.0}},
                                      {"NumberOfElements", list{1}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid5));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "parameter 'SpaceDimension' must be 1, 2 or 3");
      // missing space dimension
      auto oinvalid6 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshGenerator",
                           dict{{"CartesianMesh",
                                 dict{{"Lengths", list{1.0}},
                                      {"CenterPosition", list{0.0}},
                                      {"NumberOfElements", list{1}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid6));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "required parameter 'SpaceDimension' is missing");
      // invalid number of lengths
      auto oinvalid7 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshGenerator",
                           dict{{"CartesianMesh",
                                 dict{{"SpaceDimension", 2},
                                      {"Lengths", list{1.0, 2.0, 3.0}},
                                      {"CenterPosition", list{0.0, 0.0}},
                                      {"NumberOfElements", list{1, 1}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid7));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "the parameter 'Lengths' must contain 2 values");
      // non-positive length
      auto oinvalid8 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshGenerator",
                           dict{{"CartesianMesh",
                                 dict{{"SpaceDimension", 1},
                                      {"Lengths", list{0.0}},
                                      {"CenterPosition", list{0.0}},
                                      {"NumberOfElements", list{1}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid8));
      TFEL_TESTS_CHECK_EQUAL(
          ctx.getRawErrorMessage(),
          "the values of the parameter 'Lengths' must be strictly positive");
      // non-positive number of elements
      auto oinvalid9 = construct<MeshDiscretization>(
          ctx, Parameters{{"MeshGenerator",
                           dict{{"CartesianMesh",
                                 dict{{"SpaceDimension", 1},
                                      {"Lengths", list{1.0}},
                                      {"CenterPosition", list{0.0}},
                                      {"NumberOfElements", list{0}}}}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid9));
      TFEL_TESTS_CHECK_EQUAL(
          ctx.getRawErrorMessage(),
          "the values of the parameter 'NumberOfElements' must be strictly "
          "positive");
    }
  }  // end of test4
  //! \brief tests of the naming of the material and the boundaries of a
  //! Cartesian mesh
  template <bool parallel>
  void test5() {
    using namespace mfem_mgis;
    auto collectNames = [](const std::map<size_type, std::string>& names) {
      auto r = std::set<std::string>{};
      for (const auto& [id, n] : names) {
        static_cast<void>(id);
        r.insert(n);
      }
      return r;
    };
    // 1D mesh: the material is named "line" and the boundaries are named
    // "left" and "right"
    auto omesh1 = construct<MeshDiscretization>(
        ctx, Parameters{
                 {"MeshGenerator",
                  dict{{"CartesianMesh", dict{{"SpaceDimension", 1},
                                              {"Lengths", list{1.0}},
                                              {"CenterPosition", list{0.0}},
                                              {"NumberOfElements", list{4}}}}}},
                 {"Parallel", bool(parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh1));
    TFEL_TESTS_CHECK(
        collectNames(omesh1->getMaterialsNames()).contains("line"));
    const auto boundaries1 = collectNames(omesh1->getBoundariesNames());
    TFEL_TESTS_CHECK(boundaries1.contains("left"));
    TFEL_TESTS_CHECK(boundaries1.contains("right"));
    // 2D mesh: the material is named "square" and the boundaries are named
    // "left", "right", "bottom" and "top"
    auto omesh2 = construct<MeshDiscretization>(
        ctx,
        Parameters{
            {"MeshGenerator",
             dict{{"CartesianMesh", dict{{"SpaceDimension", 2},
                                         {"Lengths", list{1.0, 2.0}},
                                         {"CenterPosition", list{0.0, 0.0}},
                                         {"NumberOfElements", list{2, 2}}}}}},
            {"Parallel", bool(parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh2));
    TFEL_TESTS_CHECK(
        collectNames(omesh2->getMaterialsNames()).contains("square"));
    const auto boundaries2 = collectNames(omesh2->getBoundariesNames());
    TFEL_TESTS_CHECK(boundaries2.contains("left"));
    TFEL_TESTS_CHECK(boundaries2.contains("right"));
    TFEL_TESTS_CHECK(boundaries2.contains("bottom"));
    TFEL_TESTS_CHECK(boundaries2.contains("top"));
    // 3D mesh: the material is named "cube" and the boundaries are named
    // "left", "right", "bottom", "top", "front" and "rear"
    auto omesh3 = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshGenerator",
                         dict{{"CartesianMesh",
                               dict{{"SpaceDimension", 3},
                                    {"Lengths", list{1.0, 2.0, 3.0}},
                                    {"CenterPosition", list{0.0, 0.0, 0.0}},
                                    {"NumberOfElements", list{1, 2, 2}}}}}},
                        {"Parallel", bool(parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh3));
    TFEL_TESTS_CHECK(
        collectNames(omesh3->getMaterialsNames()).contains("cube"));
    const auto boundaries3 = collectNames(omesh3->getBoundariesNames());
    TFEL_TESTS_CHECK(boundaries3.contains("left"));
    TFEL_TESTS_CHECK(boundaries3.contains("right"));
    TFEL_TESTS_CHECK(boundaries3.contains("bottom"));
    TFEL_TESTS_CHECK(boundaries3.contains("top"));
    TFEL_TESTS_CHECK(boundaries3.contains("front"));
    TFEL_TESTS_CHECK(boundaries3.contains("rear"));
    // the Material and Boundaries parameters modify the default names
    auto omesh4 = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshGenerator",
                         dict{{"CartesianMesh",
                               dict{{"SpaceDimension", 2},
                                    {"Lengths", list{1.0, 2.0}},
                                    {"CenterPosition", list{0.0, 0.0}},
                                    {"NumberOfElements", list{2, 2}},
                                    {"Material", "domain"},
                                    {"Boundaries", dict{{"left", "Oxz0"},
                                                        {"top", "Oxz1"}}}}}}},
                        {"Parallel", bool(parallel)}});
    TFEL_TESTS_ASSERT(isValid(omesh4));
    const auto materials4 = collectNames(omesh4->getMaterialsNames());
    TFEL_TESTS_CHECK(materials4.contains("domain"));
    TFEL_TESTS_CHECK(!materials4.contains("square"));
    const auto boundaries4 = collectNames(omesh4->getBoundariesNames());
    TFEL_TESTS_CHECK(boundaries4.contains("Oxz0"));  // the left boundary
    TFEL_TESTS_CHECK(boundaries4.contains("Oxz1"));  // the top boundary
    TFEL_TESTS_CHECK(!boundaries4.contains("left"));
    TFEL_TESTS_CHECK(!boundaries4.contains("top"));
    TFEL_TESTS_CHECK(boundaries4.contains("right"));
    TFEL_TESTS_CHECK(boundaries4.contains("bottom"));
    if constexpr (!parallel) {
      // the names shall be unique
      auto bad_material = dict{{"SpaceDimension", 2},
                               {"Lengths", list{1.0, 2.0}},
                               {"CenterPosition", list{0.0, 0.0}},
                               {"NumberOfElements", list{2, 2}},
                               {"Material", "left"}};
      auto oinvalid1 = construct<MeshDiscretization>(
          ctx,
          Parameters{{"MeshGenerator", dict{{"CartesianMesh", bad_material}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid1));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "the name 'left' is multiply defined");
      // the Boundaries parameter shall not refer to an unknown boundary
      auto bad_boundaries = dict{{"SpaceDimension", 2},
                                 {"Lengths", list{1.0, 2.0}},
                                 {"CenterPosition", list{0.0, 0.0}},
                                 {"NumberOfElements", list{2, 2}},
                                 {"Boundaries", dict{{"front", "Oxz0"}}}};
      auto oinvalid2 = construct<MeshDiscretization>(
          ctx, Parameters{
                   {"MeshGenerator", dict{{"CartesianMesh", bad_boundaries}}}});
      TFEL_TESTS_CHECK(isInvalid(oinvalid2));
      TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                             "there is no boundary named 'front'");
    }
  }  // end of test5
};

TFEL_TESTS_GENERATE_PROXY(MeshDiscretizationTest, "MeshDiscretizationTest");

int main(int argc, char** argv) {
  // options treatment
  mfem_mgis::initialize(argc, argv);
  parseCommandLineOptions(argc, argv);
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  if (parameters.parallel == 1) {
    m.addXMLTestOutput(
        "ParallelMeshDiscretizationTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("MeshDiscretizationTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
