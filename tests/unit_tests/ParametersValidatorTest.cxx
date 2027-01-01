/*!
 * \file   tests/unit_tests/ParametersValidatorTest.cxx
 * \brief  Tests of the `ParametersValidator` class
 * \author Thomas Helfer
 * \date   19/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Parameters.hxx"

struct ParametersValidatorTest final : public tfel::tests::TestCase {
  ParametersValidatorTest()
      : tfel::tests::TestCase("MFEMMGIS", "ParametersValidatorTest") {
  }  // end of ParametersValidatorTest

  tfel::tests::TestResult execute() override {
    this->test1();
    this->test2();
    this->test3();
    this->test4();
    this->test5();
    this->test6();
    this->test7();
    return this->result;
  }  // end of execute

 private:
  //
  void test1() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto validator = ParametersValidator{}.add<std::string>("a");
    //
    auto d1 = Parameters{};
    // a is not required, so this is ok
    TFEL_TESTS_CHECK(validator.validate(ctx, d1));
    // a has not the good type
    auto d2 = Parameters{{"a", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d2));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' does not hold the expected type");
    // b is not authorized, only a is
    auto d3 = Parameters{{"b", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d3));  // b is not authorized
    TFEL_TESTS_CHECK_EQUAL(
        ctx.getRawErrorMessage(),
        "invalid parameter 'b'. Valid parameters are:\n- 'a' (undocumented)");
  }
  void test2() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto validator = ParametersValidator{}.addIncompatibleParametersList(
        std::vector<std::string>{"a", "b"});
    //
    // a and b are not required, so this is ok
    auto d1 = Parameters{};
    TFEL_TESTS_CHECK(validator.validate(ctx, d1));
    // a is authorized, so this is ok
    auto d2 = Parameters{{"a", 12}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d2));
    // b is authorized, so this is ok
    auto d3 = Parameters{{"b", 12}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d3));
    //
    auto d4 = Parameters{{"a", "t"}, {"b", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d4));  // b is not authorized
    const auto e = ctx.getRawErrorMessage();
    TFEL_TESTS_CHECK(
        (e ==
         "parameters 'a' and 'b' are exclusive: only one shall be defined") ||
        (e ==
         "parameters 'b' and 'a' are exclusive: only one shall be defined"));
  }
  void test3() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto validator = ParametersValidator{}.addStrictlyPositiveIntegerCheck(
        "a", {.required = true});
    auto oad = validator.getDescription(ctx, "a");
    TFEL_TESTS_ASSERT(isValid(oad));
    TFEL_TESTS_CHECK_EQUAL(oad.value(), "");
    // a is required
    auto d1 = Parameters{};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d1));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "required parameter 'a' is missing");
    // a is not an integer
    auto d2 = Parameters{{"a", "b"}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d2));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' is not an integer");
    // a is a strictly positive integer
    auto d3 = Parameters{{"a", 12}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d3));
    // a is a negative integer
    auto d4 = Parameters{{"a", -12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d4));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' is not strictly positive");
    // a is a null
    auto d5 = Parameters{{"a", 0}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d5));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' is not strictly positive");
  }
  void test4() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto validator =
        ParametersValidator{}.addIncompatibleParametersList<std::string>(
            std::vector<std::string>{"a", "b"}, {.required = true});
    auto oad = validator.getDescription(ctx, "a");
    TFEL_TESTS_ASSERT(isValid(oad));
    TFEL_TESTS_CHECK_EQUAL(oad.value(), "");
    auto obd = validator.getDescription(ctx, "b");
    TFEL_TESTS_ASSERT(isValid(oad));
    TFEL_TESTS_CHECK_EQUAL(obd.value(), "");
    //
    auto d1 = Parameters{};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d1));
    const auto e = ctx.getRawErrorMessage();
    TFEL_TESTS_CHECK(
        (e == "one of the following parameter must be defined: 'a', 'b'") ||
        (e == "one of the following parameter must be defined: 'b', 'a'"));
    //
    auto d2 = Parameters{{"a", "test"}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d2));
    //
    auto d3 = Parameters{{"b", "test"}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d3));
    //
    auto d4 = Parameters{{"a", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d4));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' does not hold the expected type");
    //
    auto d5 = Parameters{{"b", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d5));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'b' does not hold the expected type");
    //
    auto d6 = Parameters{{"b", "test"}, {"a", "test"}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d6));
  }
  void test5() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto validator =
        ParametersValidator{}.addIncompatibleParametersList<std::string>(
            std::map<std::string, std::string>{{"a", "a parameter"},
                                               {"b", "b parameter"}},
            {.required = true});
    //
    auto oad = validator.getDescription(ctx, "a");
    TFEL_TESTS_ASSERT(isValid(oad));
    TFEL_TESTS_CHECK_EQUAL(oad.value(), "a parameter");
    auto obd = validator.getDescription(ctx, "b");
    TFEL_TESTS_ASSERT(isValid(oad));
    TFEL_TESTS_CHECK_EQUAL(obd.value(), "b parameter");
    //
    auto d1 = Parameters{};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d1));
    const auto e = ctx.getRawErrorMessage();
    TFEL_TESTS_CHECK(
        (e == "one of the following parameter must be defined: 'a', 'b'") ||
        (e == "one of the following parameter must be defined: 'b', 'a'"));
    //
    auto d2 = Parameters{{"a", "test"}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d2));
    //
    auto d3 = Parameters{{"b", "test"}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d3));
    //
    auto d4 = Parameters{{"a", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d4));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' does not hold the expected type");
    //
    auto d5 = Parameters{{"b", 12}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d5));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'b' does not hold the expected type");
    //
    auto d6 = Parameters{{"b", "test"}, {"a", "test"}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d6));
  }
  void test6() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    // a is declared twice
    auto validator = ParametersValidator{}
                         .add("a", "a parameter")
                         .add("a", {.required = true});
    auto oad = validator.getDescription(ctx, "a");
    TFEL_TESTS_ASSERT(isValid(oad));
    TFEL_TESTS_CHECK_EQUAL(oad.value(), "a parameter");
    auto d1 = Parameters{};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d1));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "required parameter 'a' is missing");
  }
  void test7() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto validator = ParametersValidator{}
                         .add<std::string>("a")
                         .add<std::string>("b")
                         .add<std::string>("c")
                         .addRequirements("a", {"b", "c"});
    // a is not required, so this is ok
    auto d1 = Parameters{};
    TFEL_TESTS_CHECK(validator.validate(ctx, d1));
    // b and c can be present without a
    auto d2 = Parameters{{"b", "test"}, {"c", "test"}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d2));
    // a is present, but b and c are not
    auto d3 = Parameters{{"a", "test"}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d3));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' requires parameter 'b'");
    // a and b are present, but c is not
    auto d4 = Parameters{{"a", "test"}, {"b", "test"}};
    TFEL_TESTS_CHECK(!validator.validate(ctx, d4));
    TFEL_TESTS_CHECK_EQUAL(ctx.getRawErrorMessage(),
                           "parameter 'a' requires parameter 'c'");
    // a, b and c are present
    auto d5 = Parameters{{"a", "test"}, {"b", "test"}, {"c", "test"}};
    TFEL_TESTS_CHECK(validator.validate(ctx, d5));
    // the required keys are automatically declared
    auto validator2 = ParametersValidator{}.addRequirements("a", {"b"});
    auto obd = validator2.getDescription(ctx, "b");
    TFEL_TESTS_ASSERT(isValid(obd));
    TFEL_TESTS_CHECK_EQUAL(obd.value(), "");
  }
};

TFEL_TESTS_GENERATE_PROXY(ParametersValidatorTest, "ParametersValidatorTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("ParametersValidatorTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
