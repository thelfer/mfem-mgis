/*!
 * \file   tests/unit_tests/LoadingEvolutionTest.cxx
 * \brief  Tests of the loading evolution classes, of the
 * `LoadingEvolutionFactory` class and of the `LoadingEvolutionManager` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Loading/ConstantLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionManager.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"

struct LoadingEvolutionTest final : public tfel::tests::TestCase {
  LoadingEvolutionTest()
      : tfel::tests::TestCase("MFEMMGIS", "LoadingEvolutionTest") {
  }  // end of LoadingEvolutionTest

  tfel::tests::TestResult execute() override {
    this->testFactory();
    this->testManager();
    this->testConstant();
    this->testFunction();
    this->testLinearInterpolation();
    this->testLinearExtrapolation();
    this->testTimeValueLists();
    this->testCubicSpline();
    this->testCubicSplineExtrapolation();
    this->testDataErrors();
    this->testFormula();
    this->testFormulaShorthand();
    this->testFormulaErrors();
    return this->result;
  }

 private:
  //! \brief check that a loading evolution provides the expected value
  void checkValue(const mfem_mgis::AbstractLoadingEvolution& loading,
                  const mfem_mgis::real t,
                  const mfem_mgis::real expected) {
    auto ctx = mfem_mgis::Context{};
    const auto value = loading.getValue(ctx, t);
    TFEL_TESTS_ASSERT(mfem_mgis::isValid(value));
    TFEL_TESTS_CHECK(std::abs(*value - expected) < 1e-12);
  }  // end of checkValue

  //! \brief check that the factory rejects the given parameters
  void checkInvalid(const std::string& name,
                    const mfem_mgis::Parameters& params,
                    const std::string& expected_message) {
    auto ctx = mfem_mgis::Context{};
    const auto loading =
        mfem_mgis::LoadingEvolutionFactory::get().generate(ctx, name, params);
    TFEL_TESTS_CHECK(mfem_mgis::isInvalid(loading));
    TFEL_TESTS_CHECK(ctx.getRawErrorMessage().find(expected_message) !=
                     std::string::npos);
  }  // end of checkInvalid

  void testFactory() {
    using namespace mfem_mgis;
    auto& factory = LoadingEvolutionFactory::get();
    TFEL_TESTS_CHECK(factory.contains("Data"));
    TFEL_TESTS_CHECK(factory.contains("Formula"));
    TFEL_TESTS_CHECK(!factory.contains("Unknown"));
  }  // end of testFactory

  void testManager() {
    using namespace mfem_mgis;
    auto manager = LoadingEvolutionManager{};
    auto ctx = Context{};
    // no loading evolution is registered
    TFEL_TESTS_CHECK(!manager.contains("ramp"));
    // registering a loading evolution from parameters: the type of the
    // loading evolution is the name declared in the `LoadingEvolutionFactory`
    const auto params = Parameters{
        {"Data",
         Parameters{{"Values", Parameters{{"0.0", 0.0}, {"1.0", 1.0}}}}}};
    TFEL_TESTS_CHECK(manager.add(ctx, "ramp", params));
    TFEL_TESTS_CHECK(manager.contains("ramp"));
    // registering another loading evolution of the same type
    TFEL_TESTS_CHECK(manager.add(
        ctx, "ramp2",
        Parameters{
            {"Data",
             Parameters{{"Values", Parameters{{"0.0", 0.0}, {"1.0", 4.0}}}}}}));
    const auto oloading2 = manager.get(ctx, "ramp2");
    TFEL_TESTS_ASSERT(isValid(oloading2));
    this->checkValue(*oloading2, 0.5, 2.0);
    // registering a loading evolution with the same name fails
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!manager.add(ctx2, "ramp", params));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find(
                         "a loading evolution named 'ramp' has already been "
                         "registered") != std::string::npos);
    // registering a loading evolution with invalid parameters fails
    auto ctx3 = Context{};
    TFEL_TESTS_CHECK(!manager.add(
        ctx3, "invalid",
        Parameters{
            {"Formula", Parameters{{"Values", Parameters{{"toto", 1.0}}}}}}));
    TFEL_TESTS_CHECK(!manager.contains("invalid"));
    // getting a registered loading evolution
    const auto oloading = manager.get(ctx, "ramp");
    TFEL_TESTS_ASSERT(isValid(oloading));
    this->checkValue(*oloading, 0.5, 0.5);
    // getting an unregistered loading evolution fails
    auto ctx4 = Context{};
    TFEL_TESTS_CHECK(isInvalid(manager.get(ctx4, "unknown")));
    TFEL_TESTS_CHECK(ctx4.getRawErrorMessage().find(
                         "no loading evolution named 'unknown' registered") !=
                     std::string::npos);
    // registering a loading evolution from a shared pointer: the name is
    // not constrained by the `LoadingEvolutionFactory`
    auto loading = LoadingEvolutionFactory::get().generate(
        ctx, "Formula", Parameters{{"Formula", "t"}});
    TFEL_TESTS_ASSERT(isValid(loading));
    const auto ptr =
        std::shared_ptr<AbstractLoadingEvolution>(std::move(loading));
    TFEL_TESTS_CHECK(manager.add(ctx, "identity", ptr));
    const auto oidentity = manager.get(ctx, "identity");
    TFEL_TESTS_ASSERT(isValid(oidentity));
    TFEL_TESTS_CHECK(oidentity.get() == ptr.get());
    this->checkValue(*oidentity, 3.0, 3.0);
    // registering an invalid shared pointer fails
    auto ctx5 = Context{};
    TFEL_TESTS_CHECK(!manager.add(ctx5, "null",
                                  std::shared_ptr<AbstractLoadingEvolution>{}));
    TFEL_TESTS_CHECK(
        ctx5.getRawErrorMessage().find("invalid loading evolution 'null'") !=
        std::string::npos);
  }  // end of testManager

  void testConstant() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    // a raw number is converted to a ConstantLoadingEvolution
    auto loading = makeLoadingEvolution(ctx, Parameter(5.0));
    TFEL_TESTS_ASSERT(isValid(loading));
    TFEL_TESTS_CHECK(dynamic_cast<ConstantLoadingEvolution*>(loading.get()) !=
                     nullptr);
    this->checkValue(*loading, -10.0, 5.0);
    this->checkValue(*loading, 10.0, 5.0);
    // integers are accepted as well
    auto loading2 = makeLoadingEvolution(ctx, Parameter(2));
    TFEL_TESTS_ASSERT(isValid(loading2));
    this->checkValue(*loading2, 3.0, 2.0);
    // {"Constant": value} is equivalent to a raw number
    auto loading3 = makeLoadingEvolution(ctx, Parameters{{"Constant", 5.0}});
    TFEL_TESTS_ASSERT(isValid(loading3));
    TFEL_TESTS_CHECK(dynamic_cast<ConstantLoadingEvolution*>(loading3.get()) !=
                     nullptr);
    this->checkValue(*loading3, 0.0, 5.0);
    // a boolean is not a number
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(isInvalid(makeLoadingEvolution(ctx2, Parameter(true))));
    // a string is not a specification: names are resolved by the manager
    auto ctx3 = Context{};
    TFEL_TESTS_CHECK(isInvalid(makeLoadingEvolution(ctx3, Parameter("ramp"))));
    // the manager registers a loading evolution built from a raw number
    auto manager = LoadingEvolutionManager{};
    TFEL_TESTS_CHECK(manager.add(ctx, "constant", 5.0));
    const auto oloading = manager.get(ctx, "constant");
    TFEL_TESTS_ASSERT(isValid(oloading));
    this->checkValue(*oloading, 7.0, 5.0);
  }  // end of testConstant

  void testFunction() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    // a simple function
    auto evolution = std::make_shared<FunctionLoadingEvolution>(
        [](const real t) noexcept { return 2.0 * t; });
    this->checkValue(*evolution, 1.5, 3.0);
    this->checkValue(*evolution, 0.0, 0.0);
    // an empty function is rejected
    TFEL_TESTS_CHECK(isInvalid(construct<FunctionLoadingEvolution>(
        ctx, std::function<real(const real)>(nullptr))));
    // a function which throws is reported through the context
    auto ctx2 = Context{};
    auto throwing = std::make_shared<FunctionLoadingEvolution>(
        [](const real) -> real { throw std::runtime_error("test"); });
    const auto value = throwing->getValue(ctx2, 0.0);
    TFEL_TESTS_CHECK(isInvalid(value));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find("test") !=
                     std::string::npos);
  }  // end of testFunction

  void testLinearInterpolation() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    // the times do not need to be provided in ascending order and lexicographic
    // and numeric orders may differ
    auto params = Parameters{
        {"Values", Parameters{{"10.0", -1.0}, {"2.0", 1.5}, {"0.0", 0.0}}}};
    auto loading = LoadingEvolutionFactory::get().generate(ctx, "Data", params);
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, 0.0, 0.0);
    this->checkValue(*loading, 1.0, 0.75);
    this->checkValue(*loading, 2.0, 1.5);
    this->checkValue(*loading, 6.0, 0.25);
    this->checkValue(*loading, 10.0, -1.0);
    // the default extrapolation scheme is bounded
    this->checkValue(*loading, -1.0, 0.0);
    this->checkValue(*loading, 11.0, -1.0);
  }  // end of testLinearInterpolation

  void testLinearExtrapolation() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    const auto values = Parameters{{"0.0", 0.0}, {"1.0", 2.0}, {"3.0", 1.0}};
    // "Linear" extrapolation
    auto params = Parameters{{"Values", values}, {"Extrapolation", "Linear"}};
    auto loading = LoadingEvolutionFactory::get().generate(ctx, "Data", params);
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, 0.5, 1.0);    // interpolation is unchanged
    this->checkValue(*loading, -1.0, -2.0);  // slope of the first segment
    this->checkValue(*loading, 10.0, -2.5);  // slope of the last segment
    // "Constant" is equivalent to "Bounded"
    auto params2 =
        Parameters{{"Values", values}, {"Extrapolation", "Constant"}};
    auto loading2 =
        LoadingEvolutionFactory::get().generate(ctx, "Data", params2);
    TFEL_TESTS_ASSERT(isValid(loading2));
    this->checkValue(*loading2, -1.0, 0.0);
    this->checkValue(*loading2, 10.0, 1.0);
    // "Bounded" extrapolation
    auto params3 = Parameters{{"Values", values}, {"Extrapolation", "Bounded"}};
    auto loading3 =
        LoadingEvolutionFactory::get().generate(ctx, "Data", params3);
    TFEL_TESTS_ASSERT(isValid(loading3));
    this->checkValue(*loading3, -1.0, 0.0);
    this->checkValue(*loading3, 10.0, 1.0);
  }  // end of testLinearExtrapolation

  void testTimeValueLists() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    // the times and the values are provided as two lists: they do not need
    // to be provided in ascending order
    auto params =
        Parameters{{"Times", std::vector<Parameter>{10.0, 2.0, 0.0}},
                   {"Values", std::vector<Parameter>{-1.0, 1.5, 0.0}}};
    auto loading = LoadingEvolutionFactory::get().generate(ctx, "Data", params);
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, 0.0, 0.0);
    this->checkValue(*loading, 1.0, 0.75);
    this->checkValue(*loading, 2.0, 1.5);
    this->checkValue(*loading, 10.0, -1.0);
    // the times and the values shall have the same size
    this->checkInvalid("Data",
                       Parameters{{"Times", std::vector<Parameter>{0.0, 1.0}},
                                  {"Values", std::vector<Parameter>{0.0}}},
                       "same size");
    // the times and the values shall be real numbers
    this->checkInvalid("Data",
                       Parameters{{"Times", std::vector<Parameter>{0.0}},
                                  {"Values", std::vector<Parameter>{"a"}}},
                       "index 0");
    // the times and the values shall be finite
    for (const auto v : {std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::quiet_NaN()}) {
      this->checkInvalid("Data",
                         Parameters{{"Times", std::vector<Parameter>{0.0, v}},
                                    {"Values", std::vector<Parameter>{0., 1.}}},
                         "must be finite");
      this->checkInvalid("Data",
                         Parameters{{"Times", std::vector<Parameter>{0., 1.}},
                                    {"Values", std::vector<Parameter>{0.0, v}}},
                         "must be finite");
    }
    // a list of values requires the times, which exclude a dictionary
    this->checkInvalid("Data",
                       Parameters{{"Values", std::vector<Parameter>{0.0}}},
                       "must be a list if parameter 'Times' is given");
    this->checkInvalid("Data",
                       Parameters{{"Times", std::vector<Parameter>{0.0}},
                                  {"Values", Parameters{{"0.0", 0.0}}}},
                       "must be a list if parameter 'Times' is given");
    // the 'Values' parameter is still required when 'Times' is set
    this->checkInvalid(
        "Data", Parameters{{"Times", std::vector<Parameter>{0.0}}}, "Values");
  }  // end of testTimeValueLists

  void testCubicSpline() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto params = Parameters{
        {"Values", Parameters{{"0.0", 0.0}, {"1.0", 1.0}, {"2.0", 0.0}}},
        {"Interpolation", "CubicSpline"}};
    auto loading = LoadingEvolutionFactory::get().generate(ctx, "Data", params);
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, 0.0, 0.0);
    this->checkValue(*loading, 0.5, 0.6875);
    this->checkValue(*loading, 1.0, 1.0);
    this->checkValue(*loading, 1.5, 0.6875);
    this->checkValue(*loading, 2.0, 0.0);
    // a single time/value pair provides a constant loading
    auto params2 = Parameters{{"Values", Parameters{{"0.0", 5.0}}},
                              {"Interpolation", "CubicSpline"}};
    auto loading2 =
        LoadingEvolutionFactory::get().generate(ctx, "Data", params2);
    TFEL_TESTS_ASSERT(isValid(loading2));
    this->checkValue(*loading2, -10.0, 5.0);
    this->checkValue(*loading2, 10.0, 5.0);
    // two time/value pairs provide a linear loading
    auto params3 =
        Parameters{{"Values", Parameters{{"0.0", 0.0}, {"1.0", 1.0}}},
                   {"Interpolation", "CubicSpline"}};
    auto loading3 =
        LoadingEvolutionFactory::get().generate(ctx, "Data", params3);
    TFEL_TESTS_ASSERT(isValid(loading3));
    this->checkValue(*loading3, 0.5, 0.5);
  }  // end of testCubicSpline

  void testCubicSplineExtrapolation() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    const auto values = Parameters{{"0.0", 0.0}, {"1.0", 1.0}};
    // the default extrapolation scheme is bounded
    auto params =
        Parameters{{"Values", values}, {"Interpolation", "CubicSpline"}};
    auto loading = LoadingEvolutionFactory::get().generate(ctx, "Data", params);
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, -1.0, 0.0);
    this->checkValue(*loading, 2.0, 1.0);
    // linear extrapolation uses the derivative of the spline at the boundaries
    auto params2 = Parameters{{"Values", values},
                              {"Interpolation", "CubicSpline"},
                              {"Extrapolation", "Linear"}};
    auto loading2 =
        LoadingEvolutionFactory::get().generate(ctx, "Data", params2);
    TFEL_TESTS_ASSERT(isValid(loading2));
    this->checkValue(*loading2, -1.0, -1.0);
    this->checkValue(*loading2, 2.0, 2.0);
  }  // end of testCubicSplineExtrapolation

  void testDataErrors() {
    using namespace mfem_mgis;
    // missing Values
    this->checkInvalid("Data", Parameters{{"Interpolation", "Linear"}},
                       "required parameter 'Values' is missing");
    // Values is not a dictionary or a list
    this->checkInvalid("Data", Parameters{{"Values", 1}},
                       "parameter 'Values' does not hold any of the expected "
                       "types");
    // invalid time
    this->checkInvalid("Data",
                       Parameters{{"Values", Parameters{{"toto", 1.0}}}},
                       "invalid time 'toto'");
    // non finite time
    this->checkInvalid("Data", Parameters{{"Values", Parameters{{"nan", 1.0}}}},
                       "invalid time 'nan'");
    // non numeric value
    this->checkInvalid("Data", Parameters{{"Values", Parameters{{"0.0", "a"}}}},
                       "the type of parameter is not the expected one");
    // empty Values
    this->checkInvalid("Data", Parameters{{"Values", Parameters{}}},
                       "must not be empty");
    // duplicated times: "0.0" and "0" give the same time
    this->checkInvalid(
        "Data", Parameters{{"Values", Parameters{{"0.0", 0.0}, {"0", 1.0}}}},
        "strictly increasing");
    // invalid interpolation scheme
    this->checkInvalid("Data",
                       Parameters{{"Values", Parameters{{"0.0", 0.0}}},
                                  {"Interpolation", "Cubic"}},
                       "invalid interpolation scheme 'Cubic'");
    // invalid extrapolation scheme
    this->checkInvalid("Data",
                       Parameters{{"Values", Parameters{{"0.0", 0.0}}},
                                  {"Extrapolation", "Quadratic"}},
                       "invalid extrapolation scheme 'Quadratic'");
    // unknown parameter
    this->checkInvalid(
        "Data", Parameters{{"Values", Parameters{{"0.0", 0.0}}}, {"Toto", 1}},
        "invalid parameter 'Toto'");
    // unknown loading evolution
    this->checkInvalid("Unknown", Parameters{},
                       "no loading evolution named 'Unknown' declared");
  }  // end of testDataErrors

  void testFormula() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto params = Parameters{{"Formula", "2*t + 1"}};
    auto loading =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params);
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, 0.0, 1.0);
    this->checkValue(*loading, 2.0, 5.0);
    this->checkValue(*loading, -1.5, -2.0);
    // a formula which does not depend on t
    auto params2 = Parameters{{"Formula", "42"}};
    auto loading2 =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params2);
    TFEL_TESTS_ASSERT(isValid(loading2));
    this->checkValue(*loading2, -10.0, 42.0);
    this->checkValue(*loading2, 10.0, 42.0);
    // powers and trigonometric functions
    auto params3 = Parameters{{"Formula", "t**2"}};
    auto loading3 =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params3);
    TFEL_TESTS_ASSERT(isValid(loading3));
    this->checkValue(*loading3, 3.0, 9.0);
    this->checkValue(*loading3, -2.0, 4.0);
    auto params4 = Parameters{{"Formula", "sin(t)"}};
    auto loading4 =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params4);
    TFEL_TESTS_ASSERT(isValid(loading4));
    this->checkValue(*loading4, 0.0, 0.0);
    this->checkValue(*loading4, std::numbers::pi_v<real> / 2, 1.0);
    // additional variables
    auto params5 = Parameters{{"Formula", "a * t"},
                              {"Parameters", Parameters{{"a", 1e-2}}}};
    auto loading5 =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params5);
    TFEL_TESTS_ASSERT(isValid(loading5));
    this->checkValue(*loading5, 100.0, 1.0);
    this->checkValue(*loading5, 0.0, 0.0);
    // several additional variables
    auto params6 =
        Parameters{{"Formula", "a * b + t"},
                   {"Parameters", Parameters{{"a", 2.0}, {"b", 3.0}}}};
    auto loading6 =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params6);
    TFEL_TESTS_ASSERT(isValid(loading6));
    this->checkValue(*loading6, 1.0, 7.0);
    // an empty dictionary of additional variables
    auto params7 = Parameters{{"Formula", "t"}, {"Parameters", Parameters{}}};
    auto loading7 =
        LoadingEvolutionFactory::get().generate(ctx, "Formula", params7);
    TFEL_TESTS_ASSERT(isValid(loading7));
    this->checkValue(*loading7, 2.5, 2.5);
  }  // end of testFormula

  void testFormulaShorthand() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    // the FormulaLoadingEvolution accepts a single string: the specification
    // {"Formula": "t"} is a shorthand for {"Formula": {"Formula": "t"}}
    auto loading = makeLoadingEvolution(ctx, Parameters{{"Formula", "t"}});
    TFEL_TESTS_ASSERT(isValid(loading));
    this->checkValue(*loading, 3.0, 3.0);
    // the two forms are equivalent
    auto ctx2 = Context{};
    auto loading2 = makeLoadingEvolution(
        ctx2, Parameters{{"Formula", Parameters{{"Formula", "t"}}}});
    TFEL_TESTS_ASSERT(isValid(loading2));
    this->checkValue(*loading2, 3.0, 3.0);
    // the shorthand is accepted by the manager
    auto manager = LoadingEvolutionManager{};
    TFEL_TESTS_CHECK(manager.add(ctx, "ramp", Parameters{{"Formula", "2*t"}}));
    const auto oloading = manager.get(ctx, "ramp");
    TFEL_TESTS_ASSERT(isValid(oloading));
    this->checkValue(*oloading, 2.0, 4.0);
    // an invalid formula written in the shorthand form is reported
    auto ctx3 = Context{};
    TFEL_TESTS_CHECK(
        isInvalid(makeLoadingEvolution(ctx3, Parameters{{"Formula", "t +"}})));
    TFEL_TESTS_CHECK(
        ctx3.getRawErrorMessage().find("analysis of formula 't +' failed") !=
        std::string::npos);
    // the shorthand is specific to the Formula type
    auto ctx4 = Context{};
    TFEL_TESTS_CHECK(
        isInvalid(makeLoadingEvolution(ctx4, Parameters{{"Data", "t"}})));
    TFEL_TESTS_CHECK(ctx4.getRawErrorMessage().find(
                         "expected a dictionary to define the parameter of "
                         "the 'Data' object") != std::string::npos);
    // a value which is not a string is parsed as usual
    auto ctx5 = Context{};
    TFEL_TESTS_CHECK(
        isInvalid(makeLoadingEvolution(ctx5, Parameters{{"Formula", 1}})));
    TFEL_TESTS_CHECK(ctx5.getRawErrorMessage().find(
                         "expected a dictionary to define the parameter of "
                         "the 'Formula' object") != std::string::npos);
  }  // end of testFormulaShorthand

  void testFormulaErrors() {
    using namespace mfem_mgis;
    // missing Formula
    this->checkInvalid("Formula", Parameters{{"Toto", 1}},
                       "required parameter 'Formula' is missing");
    // invalid formula
    this->checkInvalid("Formula", Parameters{{"Formula", "t +"}},
                       "analysis of formula 't +' failed");
    // unknown variable
    this->checkInvalid("Formula", Parameters{{"Formula", "t + x"}},
                       "unknown variable 'x'");
    // unknown variable: neither 't' nor an additional variable
    this->checkInvalid("Formula", Parameters{{"Formula", "a * t"}},
                       "unknown variable 'a'");
    // 't' is reserved for the time
    this->checkInvalid(
        "Formula",
        Parameters{{"Formula", "t"}, {"Parameters", Parameters{{"t", 1.0}}}},
        "reserved for the time");
    // additional variable value is not a number
    this->checkInvalid("Formula",
                       Parameters{{"Formula", "a * t"},
                                  {"Parameters", Parameters{{"a", "x"}}}},
                       "the type of parameter is not the expected one");
    // Parameters is not a dictionary
    this->checkInvalid("Formula",
                       Parameters{{"Formula", "t"}, {"Parameters", 1}},
                       "parameter 'Parameters' does not hold the expected "
                       "type");
    // Formula is not a string
    this->checkInvalid("Formula", Parameters{{"Formula", 1}},
                       "parameter 'Formula' does not hold the expected type");
  }  // end of testFormulaErrors
};

TFEL_TESTS_GENERATE_PROXY(LoadingEvolutionTest, "LoadingEvolutionTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("LoadingEvolutionTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main