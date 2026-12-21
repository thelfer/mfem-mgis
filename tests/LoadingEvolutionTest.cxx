/*!
 * \file   tests/LoadingEvolutionTest.cxx
 * \brief  Tests of the loading evolution classes and of the
 * `LoadingEvolutionFactory` class
 * \author Thomas Helfer
 * \date   21/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <numbers>
#include <string>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/LoadingEvolutionFactory.hxx"

struct LoadingEvolutionTest final : public tfel::tests::TestCase {
  LoadingEvolutionTest()
      : tfel::tests::TestCase("MFEMMGIS", "LoadingEvolutionTest") {
  }  // end of LoadingEvolutionTest

  tfel::tests::TestResult execute() override {
    this->testFactory();
    this->testLinearInterpolation();
    this->testLinearExtrapolation();
    this->testCubicSpline();
    this->testCubicSplineExtrapolation();
    this->testDataErrors();
    this->testFormula();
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
    // Values is not a dictionary
    this->checkInvalid("Data", Parameters{{"Values", 1}},
                       "parameter 'Values' does not hold the expected type");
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
  }  // end of testFormula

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