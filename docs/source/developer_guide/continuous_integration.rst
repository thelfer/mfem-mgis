.. _mfem_mgis_developer_guide_continuous_integration:

======================
Continuous integration
======================

.. contents::
    :depth: 2
    :local:

How it works
============

The continuous integration runs on GitHub Actions. It builds and tests
mfem-mgis in two complementary ways:

- ``cmake.yml`` installs the dependencies with Spack, then builds mfem-mgis
  with CMake in ``Release``, ``Debug`` and ``Coverage`` modes. It also builds
  and tests `mfem-mgis-examples <https://github.com/latug0/mfem-mgis-examples>`_
  and `mm-opera-hpc <https://github.com/rprat-pro/mm-opera-hpc>`_.
- ``spack.yml`` builds and tests mfem-mgis as a Spack package, as a user
  would install it.

Two kinds of caches keep the runs short:

- the dependencies are stored as Spack binaries in the GitHub Container
  Registry;
- the compilations are stored by ccache in the GitHub Actions cache.

Only the runs on ``master`` write to the Spack binary caches. Pull requests
only read them.

A run with empty caches builds all the dependencies, which takes about 1h30.
The next runs take about 15 minutes, because they find the dependencies and
most of the compilations in the caches.

Workflows
=========

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - Workflow
     - Triggers
     - Role
   * - ``cmake.yml``
     - pushes and pull requests on ``master``, every night, manual
     - CMake builds, tests, examples, OperaHPC and coverage report
   * - ``full-tests.yml``
     - weekly and manual
     - full test suite: every test except the known failures, the heavy
       contact benchmarks included
   * - ``audit-exceptions.yml``
     - pushes and pull requests on ``master``, manual
     - runs ``tools/audit_exceptions.py`` and rejects the addition of new
       exception sites (see :ref:`the exception audit
       <mfem_mgis_developer_guide_continuous_integration_exception_audit>`)
   * - ``audit-communicators.yml``
     - pushes and pull requests on ``master``, manual
     - runs ``tools/audit_communicators.py`` and reports the default
       communicator usage sites (warn-only, see :ref:`the default-communicator
       audit
       <mfem_mgis_developer_guide_continuous_integration_communicator_audit>`)
   * - ``spack.yml``
     - pushes and pull requests on ``master``, every night, releases, manual
     - Spack builds and tests of the checked out sources
   * - ``clean-build-cache.yml``
     - first day of every month, manual
     - empties the two Spack binary caches
   * - ``doxygen.yml`` and ``sphinx.yml``
     - pushes and pull requests on ``master``
     - build the documentation, published on pushes. ``doxygen.yml`` fails
       on any warning, unless ``FAIL_ON_DOXYGEN_WARNINGS`` is set to ``false``
       in the workflow
   * - ``ci.yml``
     - end of a run of ``cmake.yml`` or ``spack.yml`` on ``master``
     - succeeds when the last runs of both succeeded, for the ci badge of the
       README. Cancelled runs are ignored.

``cmake.yml``
-------------

The ``run_tests`` job runs once per build type, on Ubuntu 24.04, which
provides GCC 12. It uses Spack 1.2.3 and the ``develop`` branch of the Spack
packages. The compilers are restricted to GCC 12.4. TFEL and MGIS are built
from their ``master`` branches, without Python. The ``Debug`` job also uses a
debug build of MFEM.

The runners provide two cores. ``OMP_NUM_THREADS`` is set to 1 for every
step of the workflow: the tests which use MUMPS (``--linearsolver 3``) run
MUMPS with several MPI processes, and MUMPS spawns internal threads when
``OMP_NUM_THREADS`` is greater than one, which oversubscribes the two cores
(see the warning of ``LinearSolverFactory``).

The workflow runs ``make check-standard``: the light and standard categories
of the test suite (see `Test categories and check targets`_), the heavy
contact benchmarks excluded. They are run on demand by ``full-tests.yml``,
which is triggered weekly and manually.

The ``Coverage`` job uploads its report as the ``code-coverage-report``
artifact.

The ``python_bindings`` job builds the python bindings with
``-Denable-python-bindings=ON`` and runs the python tests, which the other
jobs do not cover because their dependencies are installed without Python.
TFEL and MGIS are built with their python bindings: the python bindings of
MGIS require the python bindings of TFEL (the ``mfront.database`` module).
The bindings are built against the python of Spack, which is the one the
python bindings of MGIS are built with, and the pybind11 recorded by MGIS is
reused, so that both modules are built with the same pybind11 version.

``spack.yml``
-------------

The ``build`` job covers Spack 1.2.3 with the ``develop`` packages, which
provide mfem-mgis, with and without MPI, on the latest Ubuntu. The older
package releases are not tested anymore: the mfem of ``releases/v2025.11``,
which was the last package release usable with an older Spack version, stops at
4.8.0, which is below the minimum MFEM version required by mfem-mgis.

The job first creates a Spack environment, where ``spack develop`` points
mfem-mgis to the checked out sources. It installs the dependencies and, on
``master``, pushes them to the cache. ``spack install --test=root`` then builds
and tests mfem-mgis. Only the hash of mfem-mgis differs from a regular
installation, so the dependencies still come from the cache.

.. _mfem_mgis_developer_guide_continuous_integration_exception_audit:

``audit-exceptions.yml``
------------------------

The library follows a dual error handling model: functions taking an execution
context report errors through it and do not throw, while exceptions are allowed
only in constructors and in functions marked with ``attributes::Throwing`` /
``attributes::MayThrow`` (see the :ref:`coding guidelines
<mfem_mgis_developer_guide_guidelines>`). The ``audit`` job runs
``tools/audit_exceptions.py``, which attributes every ``raise``, ``throw`` and
throwing failure handler usage site to its enclosing function and reports the
sites which escape these rules.

The job runs the tool with ``--baseline tools/exceptions-audit.txt``: the
number of sites to review is compared to the number recorded in the tracked
snapshot and the run fails when the current number is greater. A change must
thus not add new exception sites. A smaller number is reported as an
improvement and the snapshot shall be regenerated:

.. code-block:: bash

   python3 tools/audit_exceptions.py > tools/exceptions-audit.txt

The full report is uploaded as the ``exceptions-audit-report`` artifact, so
that the sites can be reviewed even when the run fails.

The enforcement is graduated (issue #626): the backlog of sites recorded in
the snapshot is accepted, and the workflow rejects the regressions only. It
becomes strict once the snapshot records no site anymore. The file-scope
entries, which the tool cannot attribute to a function, are part of the
counted sites and of the backlog: they require a manual review.

.. _mfem_mgis_developer_guide_continuous_integration_communicator_audit:

``audit-communicators.yml``
---------------------------

The coding guidelines forbid the use of the default communicator
(``MPI_COMM_WORLD``) and of the MFEM world communicator (``mfem::Mpi::World``,
``mfem::Mpi::WorldSize``) in the library: a collective operation is carried
over the communicator of the mesh or of the finite element space (see the
:ref:`coding guidelines <mfem_mgis_developer_guide_guidelines>`). The ``audit``
job runs ``tools/audit_communicators.py``, which reports every such usage site
found in ``src/`` and ``include/``; the tests and the benchmarks are not
inspected.

The job-level operations which have no mesh nor finite element space in scope
are provisional exceptions: they are reported and classified but not counted as
violations. The check is warn-only: the report is produced and uploaded as the
``communicators-audit-report`` artifact and the run does not fail. Issue #638
settles the exact scope of the exception; once it is settled, the check can
become strict with ``tools/audit_communicators.py --strict``, which exits with
a nonzero status on a usage site that falls into no exception.

Test categories and check targets
=================================

The tests are classified in three categories by their measured duration on
the reference machine, a Linux x86_64 workstation running the suite in
``Release`` mode with four parallel jobs (December 30, 2026):

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Category
     - Duration
     - Content
   * - ``light``
     - below 30 s
     - the unit tests and the small problems, the vast majority. If MFEM is
       built with MUMPS, the ``IPMContact`` variants of the Cast3M ``Coulomb3D``
       and SSNP157 benchmarks, except the fine mesh of the latter
   * - ``standard``
     - up to 60 s
     - the medium problems: ``RigidBodyCoulombFrictionTestP`` (33.6 s),
       ``SSNP155SheetFormingTest`` (55.6 s) and
       ``SSNP157RollerOnRubberTestIPM`` (56.1 s)
   * - ``heavy``
     - above 60 s
     - the other contact benchmarks: the Cast3M ``Coulomb3D`` reproductions,
       the SSNP157 and SSNP155 variants and
       ``RigidBodyUnilateralContactHertzTest3DLM`` (111.8 s), most of the test
       time

The categories are carried by the test labels: a heavy test is labeled
``heavy`` and keeps the ``stress`` label of the former tier; a test of 30
to 60 s is labeled ``standard``. A test which carries none of these labels is
light: a new test which is not classified is thus run by every target until it
is measured.

The check targets run the categories:

- ``make check-light``: the light tests;
- ``make check`` and ``make check-standard``, which are equivalent: the light
  and standard tests. ``cmake.yml`` runs ``check-standard``, and Spack, hence
  ``spack.yml``, runs ``check``;
- ``make check-all``: every working test, the heavy benchmarks included.

Known failures
--------------

A test which fails for a reason known to the library is labeled ``broken``
and excluded from every check target. It is listed in the pull request which
introduces it. At the time of writing, there is none.

Re-measuring the categories
---------------------------

The durations depend on the machine. To re-classify the tests: run the suite
once and record the duration of each test, then move the labels of the tests
which cross a threshold. The labels are set in ``tests/CMakeLists.txt``,
next to the registration of each test.

Spack binary caches
===================

Each workflow has its own cache, as their dependencies differ:

- ``ghcr.io/<owner>/mfem-mgis-buildcache`` for ``cmake.yml``;
- ``ghcr.io/<owner>/mfem-mgis-spack-buildcache`` for ``spack.yml``.

``<owner>`` is the owner of the repository. A fork thus has its own caches.

Reusing the binaries
--------------------

Spack only reuses a binary when its hash matches. The configuration must thus
stay the same from one run to the next. The ``setup-build-cache`` action sets
it:

- the ``x86_64_v3`` target, which all the runners support;
- padded installation paths, so that the binaries can be relocated;
- no reuse of the installed packages, so that the latest versions are used.

The ``master`` branches of TFEL and MGIS are pinned to their latest commit.
Otherwise, an older binary of ``tfel@master`` could be reused.

Any change of the configuration, of the Spack version or of the specs changes
the hashes. The first run after such a change rebuilds the dependencies.

Filling and cleaning
--------------------

1. Each job of a run on ``master`` pushes the dependencies it installed.
   mfem-mgis itself is never pushed.
2. Each job also records the hashes of all the packages it used.
3. Once all the jobs are done, ``update_build_cache`` removes the packages
   that no job used, but only if all the jobs succeeded. It then updates the
   index of the cache.
4. On the first day of every month, ``clean-build-cache.yml`` empties the
   caches. The next nightly runs fill them again.

Pull requests, manual runs on other branches and releases never write to
these caches.

Spack cannot prune a cache stored in a container registry.
``spack buildcache prune`` only supports local, S3 and Google Cloud Storage
mirrors. The ``clean-build-cache`` action thus deletes the package versions
with the GitHub API.

Visibility
----------

The first run on ``master`` creates the two caches as private packages. They
should be made public in their package settings. Public packages are free,
whereas private ones count against the storage quota of the owner.

Once public, the caches can also be used by the continuous integration of
other repositories, such as mfem-mgis-examples and mm-opera-hpc. These
repositories can only read them. Only the workflows of mfem-mgis can write to
them.

ccache
======

The compilations of mfem-mgis, of its tests, of the examples and of OperaHPC
go through ccache. In ``spack.yml``, only the compilation of mfem-mgis does.

- ``setup-ccache`` installs ccache. It restores the latest cache saved under
  the same key: the build type, or the Spack version and the MPI variant.
- ``save-ccache`` removes the entries that the job did not use. It then saves
  the cache under a new key.

GitHub removes the caches unused for 7 days and limits a repository to 10 GB.
A pull request reads the caches of ``master``. It saves its own caches, which
only this pull request can read.

The runners have different processors. The ccache of Ubuntu 24.04 ignores
what ``-march=native`` stands for, so it could reuse an object built for
another processor. ``cmake.yml`` thus builds mfem-mgis with
``-Denable-portable-build=ON``, which removes ``-march=native``. This caused no
measurable slowdown.

Safety
======

Nobody outside the project can fill or corrupt the caches.

- The steps writing to the Spack binary caches only run on ``master``. Only
  the users with write access to the repository can push to ``master``.
- A pull request from a fork runs with a read-only token. It cannot write to
  the Spack binary caches, even if it modifies the workflows. No workflow uses
  ``pull_request_target``, the event that would give it a write token.
- The size of the Spack binary caches is bounded. Each run on ``master``
  removes the unused packages, and the caches are emptied every month.
- A pull request can save ccache entries, but only this pull request can read
  them. They never reach ``master``.
- All the ccache entries share the 10 GB of the repository. Beyond this limit,
  GitHub removes the least recently used entries. A pull request can thus at
  worst slow down the next runs. It cannot make them wrong.

Common operations
=================

Empty the Spack binary caches
   Run the ``Clean the build caches`` workflow from the Actions tab.

Refresh the Spack binary caches
   Run ``Build with Cmake and Run Examples`` or ``Spack`` manually on
   ``master``.

Empty the ccache caches
   Delete them in the Caches page of the Actions tab, or run
   ``gh cache delete --all``.

Understand a slow job
   In the step installing the dependencies, ``fetching from build cache``
   marks a reused binary and ``no binary available`` a built one. The
   ``Save ccache`` step shows the ccache statistics of the job.

Rerun a failed job
   Reruns are safe. The artifacts of the previous attempt are overwritten.

Rules to keep
=============

- Never write to the Spack binary caches from a pull request.
- Never enable the ``Send write tokens to workflows from pull requests``
  setting of the repository.
- Never use ``-march=native`` in the compilations cached by ccache.
- Keep the Spack configuration shared by the workflows in
  ``setup-build-cache``.
- The nightly runs are scheduled at 01:17 UTC. GitHub delays the scheduled
  runs the most at the start of an hour. They may still start a few hours
  late.
