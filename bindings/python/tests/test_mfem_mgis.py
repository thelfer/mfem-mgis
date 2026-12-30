"""Tests of the core python bindings of the MFEM/MGIS library."""

import unittest

import mfem_mgis


class VerbosityLevelTest(unittest.TestCase):
    def test_enum(self):
        vl = mfem_mgis.VerbosityLevel
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("quiet"), vl.verboseQuiet)
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("level0"), vl.verboseLevel0)
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("level1"), vl.verboseLevel1)
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("level2"), vl.verboseLevel2)
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("level3"), vl.verboseLevel3)
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("debug"), vl.verboseDebug)
        self.assertEqual(
            mfem_mgis.convertToVerbosityLevel("full"), vl.verboseFull)

    def test_convert_to_verbosity_level(self):
        # version without context: an invalid level raises an exception
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.convertToVerbosityLevel("not_a_verbosity_level")
        self.assertIn("not_a_verbosity_level", str(cm.exception))

    def test_default_verbosity_level(self):
        original = mfem_mgis.getDefaultVerbosityLevel()
        try:
            level = mfem_mgis.VerbosityLevel.verboseLevel1
            mfem_mgis.setDefaultVerbosityLevel(level)
            self.assertEqual(mfem_mgis.getDefaultVerbosityLevel(), level)

            # the context is created internally: the level is given as a string
            mfem_mgis.setDefaultVerbosityLevel("level2")
            self.assertEqual(
                mfem_mgis.getDefaultVerbosityLevel(),
                mfem_mgis.VerbosityLevel.verboseLevel2)

            # an invalid level raises an exception
            with self.assertRaises(RuntimeError) as cm:
                mfem_mgis.setDefaultVerbosityLevel("not_a_verbosity_level")
            self.assertIn("not_a_verbosity_level", str(cm.exception))
        finally:
            mfem_mgis.setDefaultVerbosityLevel(original)


class ContextTest(unittest.TestCase):
    def test_verbosity(self):
        ctx = mfem_mgis.Context()
        self.assertEqual(
            ctx.getVerbosityLevel(), mfem_mgis.getDefaultVerbosityLevel())
        ctx.setVerbosityLevel(mfem_mgis.VerbosityLevel.verboseDebug)
        self.assertEqual(
            ctx.getVerbosityLevel(), mfem_mgis.VerbosityLevel.verboseDebug)

    def test_profiling(self):
        ctx = mfem_mgis.Context()
        self.assertFalse(ctx.isProfilingEnabled())
        ctx.enableProfiling(True)
        self.assertTrue(ctx.isProfilingEnabled())
        ctx.enableProfiling(False)
        self.assertFalse(ctx.isProfilingEnabled())

    def test_error_messages(self):
        ctx = mfem_mgis.Context()
        self.assertTrue(ctx.empty())
        self.assertEqual(ctx.getErrorMessage(), "")
        self.assertEqual(ctx.getRawErrorMessage(), "")

        # clearing an empty error backtrace is a no-op
        ctx.clearErrorMessages()
        self.assertTrue(ctx.empty())

    def test_log_streams(self):
        ctx = mfem_mgis.Context()
        ctx.resetLogStream()
        ctx.disableLogStream()


class ExitStatusTest(unittest.TestCase):
    def test_statuses(self):
        es = mfem_mgis.ExitStatus
        self.assertTrue(es.success.shallContinue())
        self.assertFalse(es.success.shallStop())
        self.assertTrue(es.unreliableResults.shallContinue())
        self.assertFalse(es.unreliableResults.shallStop())
        self.assertFalse(es.recoverableError.shallContinue())
        self.assertTrue(es.recoverableError.shallStop())
        self.assertFalse(es.unrecoverableError.shallContinue())
        self.assertTrue(es.unrecoverableError.shallStop())

    def test_comparisons(self):
        es = mfem_mgis.ExitStatus
        self.assertEqual(es.success, es.success)
        self.assertNotEqual(es.success, es.recoverableError)
        self.assertNotEqual(es.unreliableResults, es.unrecoverableError)


class ExceptionsTest(unittest.TestCase):
    def test_hierarchy(self):
        self.assertTrue(issubclass(mfem_mgis.RecoverableError, RuntimeError))
        self.assertTrue(issubclass(mfem_mgis.UnrecoverableError, RuntimeError))

    def test_message(self):
        e = mfem_mgis.RecoverableError("something happened")
        self.assertEqual(str(e), "something happened")


class AbstractBehaviourIntegratorTest(unittest.TestCase):
    def test_exposed_methods(self):
        # only the hasMaterial and getMaterial methods are exposed
        cls = mfem_mgis.AbstractBehaviourIntegrator
        for name in ("hasMaterial", "getMaterial"):
            self.assertTrue(hasattr(cls, name), f"missing method: {name}")

    def test_not_instantiable(self):
        # the class is abstract: it cannot be instantiated from python
        with self.assertRaises(TypeError):
            mfem_mgis.AbstractBehaviourIntegrator()

    def test_material_is_exposed(self):
        # the material returned by getMaterial is exposed as an opaque type
        self.assertTrue(hasattr(mfem_mgis, "Material"))


if __name__ == "__main__":
    unittest.main()