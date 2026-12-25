#include <limits>
#include "gtest_common.h"
#include "manta/components-core/resources_manager.h"
#include "manta/components-system/construct.h"
#include "manta/components-system/context.h"
#include "manta/components-core/mesh/mesh.h"
#include "manta/components-system/containers/hmap.h"
#include "manta/components-system/containers/array.h"
#include "manta/components-core/io/reader.h"
#include "manta/components-evaluators/ip/ip_evaluator_description.h"
#include "manta/components-evaluators/ip/uniform_scalar_ip_evaluator.h"
#include "manta/components-evaluators/ip/time_ip_evaluator.h"
#include "manta/components-evaluators/ip/scalar_ip_evaluators_function.h"
#include "manta/components-evaluators/ip/ip_evaluators_factory.h"
#include "manta/components-testing_utilities/paths.h"

namespace manta {

  struct IPEvaluatorsFactoryTestBase : public ::testing::Test {
    IPEvaluatorsFactoryTestBase() : rm_(2), mesh_(rm_.getMesh()) {
      raiseOnFailure(readGmshMesh, this->mesh_,
                     manta::testing_utilities::getMeshFilesForTestsDirectory() +
                         "mesh0.msh",
                     Vector<std::string>{"mesh=2", "left=1", "bottom=1",
                                         "right=1", "top=1"});
      this->meshset_by_geometric_types_ =
          splitSetByGeoType(this->mesh_.getSet("mesh"));
      this->scalarIPField_ = &(this->rm_.make<IPField<>>(
          *(this->meshset_by_geometric_types_.at(GeoType::qua4)),
          "ip field (quad)", 1, 1, QuadId::qua4));
      raiseOnFailure(&ResourcesManager::init, this->rm_);
    }

   protected:
    //! \brief the resources_manager.handling mesh and fields creation
    ResourcesManager rm_;
    //! \brief the mesh
    Mesh &mesh_;
    //! \brief list of mesh set, stored by geometric types
    HMap<GeoType, MeshSet *> meshset_by_geometric_types_;
    //! \brief pointer to a scalar integration point field
    IPField<> *scalarIPField_;
  };

  TEST_F(IPEvaluatorsFactoryTestBase, BasicTests) {
    constexpr auto Tref = Real{293.15};
    constexpr auto eps = Real{1.e-14};
    constexpr auto bts = TimeStepStage::beginningOfTimeStep;
    const auto &m = *(this->meshset_by_geometric_types_.at(GeoType::qua4));
    const auto &m2 = mesh_.getSet("mesh");
    auto ctx = Context{};
    auto f = IPEvaluatorsFactory{this->rm_};
    auto check = [](const auto r) { EXPECT_TRUE(r.get() == nullptr); };
    //
    EXPECT_TRUE(
        f.registerGenerator(ctx, m, QuadId::qua4, bts, "Temperature", Tref));
    //
    EXPECT_TRUE(f.containsGenerator(m, QuadId::qua4, bts, "Temperature"));
    // test the containsGenerator method in case of  handling missing mesh set
    EXPECT_FALSE(f.containsGenerator(m2, QuadId::qua4, bts, "Temperature"));
    // test the containsGenerator method in case of  handling missing quadrature
    // type
    EXPECT_FALSE(f.containsGenerator(m, QuadId::tri3, bts, "Temperature"));
    // test the containsGenerator method in case of  handling of invalid name
    EXPECT_FALSE(f.containsGenerator(m, QuadId::qua4, bts, "Temprature"));
    // check that one can't override an evalutor
    EXPECT_FALSE(
        f.registerGenerator(ctx, m, QuadId::qua4, bts, "Temperature", 1.2));
    // check handling missing mesh set
    check(f.generate(ctx, m2, QuadId::qua4, bts, "Temperature"));
    // check handling missing quadrature type
    check(f.generate(ctx, m, QuadId::tri3, bts, "Temperature"));
    //   // check handling of invalid name
    check(f.generate(ctx, m, QuadId::qua4, bts, "Temprature"));
    // this one shall work
    const auto r = f.generate(ctx, m, QuadId::qua4, bts, "Temperature");
    ASSERT_TRUE(r.get() != nullptr);
    const auto &T = *r;
    EXPECT_TRUE(T.isUniform());
    EXPECT_TRUE(&(T.getMeshSet()) == &m);
    EXPECT_TRUE(T.getQuadId() == QuadId::qua4);
    EXPECT_TRUE(T.getNumRows() == 1);
    EXPECT_TRUE(T.getNumCols() == 1);
    auto Tv = Real{};
    EXPECT_TRUE(T(ctx, &Tv));
    EXPECT_TRUE(std::abs(Tv - Tref) < eps);
  }

  TEST_F(IPEvaluatorsFactoryTestBase, RegisterIPFieldGeneratorTests) {
    constexpr auto reference_value1 = Real{1.2};
    constexpr auto reference_value2 = Real{3.4};
    constexpr auto eps = Real{1e-14};
    constexpr auto bts = TimeStepStage::beginningOfTimeStep;
    constexpr auto ets = TimeStepStage::endOfTimeStep;
    const auto &m = this->scalarIPField_->getMeshSet();
    const auto &qid = this->scalarIPField_->getQuadId();
    ASSERT_TRUE(fill(*(this->scalarIPField_), reference_value1));
    auto ctx = Context{};
    auto f = IPEvaluatorsFactory{this->rm_};
    EXPECT_TRUE(
        f.registerGenerator(ctx, bts, "ScalarField", *(this->scalarIPField_)));
    EXPECT_TRUE(f.containsGenerator(m, qid, bts, "ScalarField"));
    EXPECT_FALSE(f.containsGenerator(m, qid, ets, "ScalarField"));
    const auto o = f.generate(ctx, m, qid, bts, "ScalarField");
    ASSERT_TRUE(o.get() != nullptr);
    const auto &ev = *o;
    EXPECT_FALSE(ev.isUniform());
    ASSERT_TRUE(ev.getNumRows() == 1);
    ASSERT_TRUE(ev.getNumCols() == 1);
    //
    auto check = [this, &ev, &ctx](const Real reference_value) {
      for (const auto &ie : this->scalarIPField_->getMeshSet()) {
        const auto &d = this->scalarIPField_->getEntityDataPack(ie);
        for (Index r = 0; r < this->scalarIPField_->getNumValsPerEntity();
             ++r) {
          auto v = Real{};
          EXPECT_TRUE(ev(ctx, &v, ie, d, r));
          EXPECT_TRUE(std::abs(v - reference_value) < eps);
        }
      }
    };
    //
    check(reference_value1);
    ASSERT_TRUE(fill(*(this->scalarIPField_), reference_value2));
    check(reference_value2);
  }

  TEST_F(IPEvaluatorsFactoryTestBase, ScalarIPEvaluatorsFunctionTests) {
    constexpr auto eps = Real{1e-14};
    constexpr auto ets = TimeStepStage::endOfTimeStep;
    const auto &m = this->scalarIPField_->getMeshSet();
    const auto &qid = this->scalarIPField_->getQuadId();
    auto ctx = Context{};
    auto f = IPEvaluatorsFactory{this->rm_};
    EXPECT_TRUE(f.registerGenerator(
        ctx, m, qid, ets, "SecondFunction",
        [](const Real x, const Real y) noexcept {
          return std::cos(x * std::sin(y));
        },
        "Argument", "FirstFunction"));
    EXPECT_TRUE(f.registerGenerator(
        ctx, m, qid, ets, "FirstFunction",
        [](const Real x) noexcept { return 12 * x; }, "Argument"));
    EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "Argument", 12.));
    const auto g = f.generate(ctx, m, qid, ets, "FirstFunction");
    ASSERT_TRUE(g.get() != nullptr);
    auto v = Real{};
    EXPECT_TRUE(g->isUniform());
    EXPECT_TRUE(g->operator()(ctx, &v));
    EXPECT_TRUE(std::abs(v - 144) < eps);
    const auto g2 = f.generate(ctx, m, qid, ets, "SecondFunction");
    ASSERT_TRUE(g2.get() != nullptr);
    auto v2 = Real{};
    EXPECT_TRUE(g2->isUniform());
    EXPECT_TRUE(g2->operator()(ctx, &v2));
    EXPECT_TRUE(std::abs(v2 - std::cos(12 * std::sin(144))) < eps);
  }

  TEST_F(IPEvaluatorsFactoryTestBase, RegisterCustomGeneratorTests) {
    // Here we treat an evaluator that makes a reference to an existing value
    // This can be very helpful, but also a very good way to shoot oneself' in
    // the foot (this is way this evaluator is not "standard"). If we want to do
    // this, we need to provide a mechanism to avoid dangling references...
    class UniformScalarReferenceIPEvaluator : public IPEvaluatorBase {
     public:
      UniformScalarReferenceIPEvaluator(const MeshSet &m,
                                        const QuadId qid,
                                        const Real &v)
          : IPEvaluatorBase(m, qid), value_(v) {}
      [[nodiscard]] constexpr Bool isUniform() const noexcept override {
        return true;
      }
      [[nodiscard]] constexpr Int getNumRows() const override { return 1; }
      [[nodiscard]] constexpr Int getNumCols() const override { return 1; };
      ExitStatus operator()(Context &, Real *const b) const override {
        *b = this->value_;
        return ExitStatus::success;
      }
      ExitStatus operator()(Context &ctx,
                            Real *const b,
                            const EntityHandle &,
                            const EntityDataPack &,
                            const Int) const override {
        return this->operator()(ctx, b);
      }
      ExitStatus operator()(Context &ctx,
                            Real *const b,
                            const EntityHandle &,
                            const Int) const override {
        return this->operator()(ctx, b);
      }
      ~UniformScalarReferenceIPEvaluator() override = default;

     protected:
      const Real &value_;
    };
    //
    class UniformScalarReferenceIPEvaluatorGenerator
        : public AbstractIPEvaluatorGenerator {
     public:
      UniformScalarReferenceIPEvaluatorGenerator(const Real &v) noexcept
          : value_(v) {}
      [[nodiscard]] constexpr Int getNumRows() const override { return 1; }
      [[nodiscard]] constexpr Int getNumCols() const override { return 1; };
      [[nodiscard]] Vector<IPEvaluatorDescription> getDependencies()
          const override {
        return {};
      }
      [[nodiscard]] std::shared_ptr<AbstractIPEvaluator> operator()(
          Context &,
          const IPEvaluatorsFactory &,
          const MeshSet &m,
          const QuadId qid,
          const TimeStepStage) const override {
        return std::shared_ptr<AbstractIPEvaluator>{
            new UniformScalarReferenceIPEvaluator(m, qid, this->value_)};
      }
      ~UniformScalarReferenceIPEvaluatorGenerator() override = default;

     protected:
      const Real &value_;
    };
    // This generator is inconsistent with the generated evaluator (the number
    // of rows does not match). This shall be detected by the `generate` method
    class InconsistentUniformScalarReferenceIPEvaluatorGenerator
        : public UniformScalarReferenceIPEvaluatorGenerator {
     public:
      InconsistentUniformScalarReferenceIPEvaluatorGenerator(
          const Real &v) noexcept
          : UniformScalarReferenceIPEvaluatorGenerator(v) {}
      [[nodiscard]] constexpr Int getNumRows() const override { return 2; }
      ~InconsistentUniformScalarReferenceIPEvaluatorGenerator() override =
          default;
    };
    //
    constexpr auto eps = Real{1e-14};
    constexpr auto ets = TimeStepStage::endOfTimeStep;
    const auto &m = this->scalarIPField_->getMeshSet();
    const auto &qid = this->scalarIPField_->getQuadId();
    auto ctx = Context{};
    auto f = IPEvaluatorsFactory{this->rm_};
    //
    auto value = Real{};
    ASSERT_TRUE(f.registerGenerator(
        ctx, m, qid, ets, "ScalarReference",
        makeShared<UniformScalarReferenceIPEvaluatorGenerator>(ctx, value)));
    const auto r = f.generate(ctx, m, qid, ets, "ScalarReference");
    ASSERT_TRUE(r.get() != nullptr);
    const auto &ev = *r;
    EXPECT_TRUE(ev.isUniform());
    ASSERT_TRUE(ev.getNumRows() == 1);
    ASSERT_TRUE(ev.getNumCols() == 1);
    auto evalue = Real{};
    EXPECT_TRUE(ev(ctx, &evalue));
    EXPECT_TRUE(std::abs(evalue - value) < eps);
    value = Real{1};
    EXPECT_TRUE(ev(ctx, &evalue));
    EXPECT_TRUE(std::abs(evalue - value) < eps);
    //
    const auto g =
        makeShared<InconsistentUniformScalarReferenceIPEvaluatorGenerator>(
            ctx, value);
    ASSERT_TRUE(f.registerGenerator(ctx, m, qid, ets, "InvalidGenerator", g));
    const auto r2 = f.generate(ctx, m, qid, ets, "InvalidReference");
    ASSERT_TRUE(r2.get() == nullptr);
  }

  TEST_F(IPEvaluatorsFactoryTestBase, TimeIPEvaluatorTests) {
    constexpr auto bts = TimeStepStage::beginningOfTimeStep;
    constexpr auto ets = TimeStepStage::endOfTimeStep;
    const auto &m = this->scalarIPField_->getMeshSet();
    const auto &qid = this->scalarIPField_->getQuadId();
    auto ctx = Context{};
    auto f = IPEvaluatorsFactory{this->rm_};
    auto c = Clock{};
    EXPECT_TRUE(c.update(ctx, 0, 1));
    const auto g = makeShared<TimeIPEvaluatorGenerator>(ctx, c);
    ASSERT_TRUE(f.registerGenerator(ctx, m, qid, bts, "Time", g));
    ASSERT_TRUE(f.registerGenerator(ctx, m, qid, ets, "Time", g));
    const auto t_bts = f.generate(ctx, m, qid, bts, "Time");
    const auto t_ets = f.generate(ctx, m, qid, ets, "Time");
    ASSERT_TRUE(t_bts.get() != nullptr);
    ASSERT_TRUE(t_ets.get() != nullptr);
    EXPECT_TRUE(t_bts->isUniform());
    EXPECT_TRUE(t_ets->isUniform());
    auto t = Real{};
    EXPECT_TRUE(t_bts->operator()(ctx, &t));
    EXPECT_EQ(t, 0);
    EXPECT_TRUE(t_ets->operator()(ctx, &t));
    EXPECT_EQ(t, 1);
    EXPECT_TRUE(c.update(ctx, 2));
    EXPECT_TRUE(t_bts->operator()(ctx, &t));
    EXPECT_EQ(t, 1);
    EXPECT_TRUE(t_ets->operator()(ctx, &t));
    EXPECT_EQ(t, 3);
  }

  TEST_F(IPEvaluatorsFactoryTestBase, ScalarIPEvaluatorsFunctionNvTests) {
    constexpr auto ets = TimeStepStage::endOfTimeStep;
    const auto &m = this->scalarIPField_->getMeshSet();
    const auto &qid = this->scalarIPField_->getQuadId();
    auto ctx = Context{};
    auto f = IPEvaluatorsFactory{this->rm_};
    auto fct = [](const Real x, const Real y, const Real z) noexcept {
      return std::sin(x * x + y * y) * exp(-z);
    };
    const auto g = makeShared<ScalarIPEvaluatorsFunctionNvGenerator<
        3, std::function<Real(const Real, const Real, const Real)>>>(
        ctx, fct, Vector<std::string>{"x", "y", "z"});
    EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "f", g));
    EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "x", 0.2));
    EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "y", 0.3));
    EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "z", 1.2));
    const auto fev = f.generate(ctx, m, qid, ets, "f");
    ASSERT_TRUE(fev.get() != nullptr);
    auto value = Real{};
    EXPECT_TRUE(fev->isUniform());
    EXPECT_TRUE(fev->operator()(ctx, &value));
    EXPECT_EQ(value, fct(0.2, 0.3, 1.2));
  }

  TEST_F(IPEvaluatorsFactoryTestBase, DependenciesHandlingTest) {
    class NullIPEvaluator : public IPEvaluatorBase {
     public:
      NullIPEvaluator(const MeshSet &m, const QuadId qid)
          : IPEvaluatorBase(m, qid) {}
      [[nodiscard]] constexpr Bool isUniform() const noexcept override {
        return true;
      }
      [[nodiscard]] constexpr Int getNumRows() const override { return 1; }
      [[nodiscard]] constexpr Int getNumCols() const override { return 1; };
      ExitStatus operator()(Context &, Real *const b) const override {
        *b = Real{};
        return ExitStatus::success;
      }
      ExitStatus operator()(Context &ctx,
                            Real *const b,
                            const EntityHandle &,
                            const EntityDataPack &,
                            const Int) const override {
        return this->operator()(ctx, b);
      }
      ExitStatus operator()(Context &ctx,
                            Real *const b,
                            const EntityHandle &,
                            const Int) const override {
        return this->operator()(ctx, b);
      }
      ~NullIPEvaluator() override = default;
    };
    //
    class DummyIPEvaluatorGenerator : public AbstractIPEvaluatorGenerator {
     public:
      DummyIPEvaluatorGenerator(const Vector<IPEvaluatorDescription> &deps)
          : dependencies_(deps) {}
      [[nodiscard]] constexpr Int getNumRows() const override { return 1; }
      [[nodiscard]] constexpr Int getNumCols() const override { return 1; };
      [[nodiscard]] Vector<IPEvaluatorDescription> getDependencies()
          const override {
        return this->dependencies_;
      }
      [[nodiscard]] std::shared_ptr<AbstractIPEvaluator> operator()(
          Context &,
          const IPEvaluatorsFactory &,
          const MeshSet &m,
          const QuadId qid,
          const TimeStepStage) const override {
        return std::shared_ptr<AbstractIPEvaluator>{
            new NullIPEvaluator(m, qid)};
      }
      ~DummyIPEvaluatorGenerator() override = default;

     protected:
      Vector<IPEvaluatorDescription> dependencies_;
    };
    constexpr auto ets = TimeStepStage::endOfTimeStep;
    const auto &m = this->scalarIPField_->getMeshSet();
    const auto &qid = this->scalarIPField_->getQuadId();
    //
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.analyseDependencies(ctx, m, qid, ets, "YoungModulus") ==
                  AdvancedExitStatus::success);
      EXPECT_FALSE(f.analyseDependencies(ctx, m, qid, ets, "YounModulus")
                       .shallContinue());
    }
    //
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      const auto T = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "Temperature", T));
      EXPECT_TRUE(f.analyseDependencies(ctx, m, qid, ets, "YoungModulus") ==
                  AdvancedExitStatus::success);
    }
    // first level missing dependency
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      const auto r = f.analyseDependencies(ctx, m, qid, ets, "YoungModulus");
      ASSERT_EQ(r.missingIPDependencies.size(), 1);
      const auto &d = r.missingIPDependencies[0];
      EXPECT_EQ(d.getName(), "Temperature");
      EXPECT_EQ(d.getNumRows(), 1);
      EXPECT_EQ(d.getNumCols(), 1);
    }
    // second level missing dependency
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto G = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"YoungModulus", 1, 1}});
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "ShearModulus", G));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      const auto r = f.analyseDependencies(ctx, m, qid, ets, "ShearModulus");
      ASSERT_EQ(r.missingIPDependencies.size(), 1);
      const auto &d = r.missingIPDependencies[0];
      EXPECT_EQ(d.getName(), "Temperature");
      EXPECT_EQ(d.getNumRows(), 1);
      EXPECT_EQ(d.getNumCols(), 1);
    }
    // second level missing dependency (2)
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto G = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"YoungModulus", 1, 1},
                                              {"PoissonRatio", 1, 1}});
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "ShearModulus", G));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      const auto r = f.analyseDependencies(ctx, m, qid, ets, "ShearModulus");
      EXPECT_EQ(r, AdvancedExitStatus::recoverableError);
      ASSERT_EQ(r.missingIPDependencies.size(), 2);
      const auto p = r.missingIPDependencies.begin();
      const auto pe = r.missingIPDependencies.end();
      const auto p1 = std::find_if(
          p, pe, [](const auto &d) { return d.getName() == "Temperature"; });
      ASSERT_TRUE(p1 != pe);
      EXPECT_EQ(p1->getName(), "Temperature");
      EXPECT_EQ(p1->getNumRows(), 1);
      EXPECT_EQ(p1->getNumCols(), 1);
      const auto p2 = std::find_if(
          p, pe, [](const auto &d) { return d.getName() == "PoissonRatio"; });
      ASSERT_TRUE(p2 != pe);
      EXPECT_EQ(p2->getName(), "PoissonRatio");
      EXPECT_EQ(p2->getNumRows(), 1);
      EXPECT_EQ(p2->getNumCols(), 1);
    }
    // second level missing dependency (3)
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto G = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"YoungModulus", 1, 1},
                                              {"PoissonRatio", 1, 1}});
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      const auto n = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "ShearModulus", G));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "PoissonRatio", n));
      const auto r = f.analyseDependencies(ctx, m, qid, ets, "ShearModulus");
      EXPECT_EQ(r, AdvancedExitStatus::recoverableError);
      ASSERT_EQ(r.missingIPDependencies.size(), 1);
      const auto &d = r.missingIPDependencies[0];
      EXPECT_EQ(d.getName(), "Temperature");
      EXPECT_EQ(d.getNumRows(), 1);
      EXPECT_EQ(d.getNumCols(), 1);
    }
    // second level missing dependency (3)
    // The Young's modulus and the Poisson's ratio declares a dependency to
    // Temperaturc, but with inconsistent sizes
    {
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto G = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"YoungModulus", 1, 1},
                                              {"PoissonRatio", 1, 1}});
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 1}});
      const auto n = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 2, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "ShearModulus", G));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "PoissonRatio", n));
      const auto r = f.analyseDependencies(ctx, m, qid, ets, "ShearModulus");
      EXPECT_EQ(r, AdvancedExitStatus::unrecoverableError);
      ASSERT_EQ(r.missingIPDependencies.size(), 0);
    }
    //
    {
      // invalid expected number of rows for the temperature
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 2, 1}});
      const auto T = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "Temperature", T));
      EXPECT_FALSE(f.analyseDependencies(ctx, m, qid, ets, "YoungModulus")
                       .shallContinue());
    }
    {
      // invalid expected number of columns for the temperature
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"Temperature", 1, 2}});
      const auto T = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "Temperature", T));
      EXPECT_FALSE(f.analyseDependencies(ctx, m, qid, ets, "YoungModulus")
                       .shallContinue());
    }
    {
      // first level cyclic dependency
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"YoungModulus", 1, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_FALSE(f.analyseDependencies(ctx, m, qid, ets, "YoungModulus")
                       .shallContinue());
    }
    {
      // second level cyclic dependency
      auto ctx = Context{};
      auto f = IPEvaluatorsFactory{this->rm_};
      const auto E = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"ShearModulus", 1, 1}});
      const auto G = makeShared<DummyIPEvaluatorGenerator>(
          ctx, Vector<IPEvaluatorDescription>{{"YoungModulus", 1, 1}});
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "YoungModulus", E));
      EXPECT_TRUE(f.registerGenerator(ctx, m, qid, ets, "ShearModulus", G));
      EXPECT_FALSE(f.analyseDependencies(ctx, m, qid, ets, "YoungModulus")
                       .shallContinue());
    }

  }  // end of DependenciesHandlingTest

}  // end of namespace manta
