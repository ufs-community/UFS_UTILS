.. _testing:

****************************
Testing
****************************

UFS_UTILS has two kinds of tests:

* **Unit tests** (``./tests``) - small, fast tests of individual routines.
  They are built and run with CMake/CTest, run automatically by GitHub
  Actions on every push and pull request, and can be run on any machine
  where UFS_UTILS builds.
* **Consistency (regression) tests** (``./reg_tests``) - end-to-end runs
  of the UFS_UTILS programs that compare output against a set of baseline
  files. They need large input and baseline data sets, so they can only
  be run on the officially supported HPC platforms.

Before a pull request is merged, the unit tests must pass on a Tier 1
machine and the consistency tests for each affected program must pass
on the supported platforms. See the repository pull request template for
the current list of required tests.

Unit tests
==========

Configuring
-----------

The unit tests are controlled by the standard CTest ``BUILD_TESTING``
CMake option. It defaults to ``ON`` when CMake is called directly, but
``build_all.sh`` turns it **off** unless the ``BUILD_TESTING``
environment variable is set.

Other CMake settings that affect the unit tests:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Description
   * - ``BUILD_TESTING``
     - Build and register the unit tests under ``./tests``.
   * - ``TEST_FILE_DIR``
     - Some tests need large data files. CMake downloads them from the EMC
       FTP site (``https://ftp.emc.ncep.noaa.gov/static_files/public/UFS/``)
       **when CMake configures the build**, and the configure step fails if
       a download fails. If the machine has no outside network access, or
       you don't want to download the files every time, put the files in one
       directory and pass ``-DTEST_FILE_DIR=/path/to/files``. Files found
       there are copied instead of downloaded.
   * - ``OROG_MASK_TOOLS``
     - The ``orog`` and ``lake`` tests are only built when this is ``ON``.
   * - ``REGRID``
     - The ``regrid_sfc`` tests are only built when this is ``ON``.

Building and running
--------------------

With the build environment loaded (on a supported machine, load the
``modulefiles/build.<machine>.<compiler>`` module), run the following from
the root of the clone:

.. code-block:: console

   cmake -S . -B build -DCMAKE_INSTALL_PREFIX=install [-DTEST_FILE_DIR=/path/to/files]
   cmake --build build --parallel 4
   ctest --test-dir build --output-on-failure

or use ``build_all.sh``:

.. code-block:: console

   BUILD_TESTING=ON ./build_all.sh
   cd build
   ctest --output-on-failure

Useful ``ctest`` options:

* ``ctest -N`` - list the tests without running them.
* ``ctest -R <regex>`` - run only the tests whose names match. Test names
  start with the program name, so ``ctest -R chgres_cube`` runs all
  chgres_cube tests.
* ``ctest --verbose`` - write each test's standard output to the screen.
* ``ctest --rerun-failed --output-on-failure`` - rerun only the tests that
  failed last time.

Standard output from ``make test`` goes to ``build/Testing/Temporary``.

Parallel (MPI) tests
--------------------

Some tests are registered with ``add_mpi_test()`` (see
``cmake/LibMPI.cmake``). How they are launched depends on the host name
where CMake ran:

* **On a recognized HPC login node** (Orion, Hercules, Ursa, Gaea C6,
  WCOSS2), CTest runs the tests through the wrapper script
  ``cmake/mpiexec.<platform>``. That script sends the test to the batch
  system with a **hard-coded account and queue**. Change ``ACCOUNT`` and
  ``QOS``/``QUEUE`` in the script to your own allocation before you run
  ``ctest``.
* **Anywhere else**, including inside an interactive compute-node
  allocation or a container, CTest runs the tests directly with the
  ``MPIEXEC`` that CMake's ``FindMPI`` detected.

If the login-node wrapper doesn't work for your account, a reliable
alternative is to get an interactive compute node and run CMake and
``ctest`` there.

Continuous integration
----------------------

The GitHub Actions workflows in ``.github/workflows`` build UFS_UTILS and
run ``ctest`` on every push and pull request:

* ``ubuntu_gcc.yaml`` - GCC and MPICH in a prebuilt spack-stack container.
* ``ubuntu_intel.yaml`` - Intel oneAPI and Intel MPI in a prebuilt
  spack-stack container.
* ``macos_clang.yaml`` - Clang/gfortran on macOS.

Writing new unit tests
----------------------

See ``tests/README.md`` for the conventions: ``ftst_``/``tst_`` file
names, ``<program>-`` test names, the ``SUCCESS!`` message, how to add
small and large input data, and the commented example in
``tests/chgres_cube/ftst_example.F90``.

Consistency tests
=================

Supported platforms
-------------------

The consistency tests run on **Hercules, Orion, Ursa, Gaea C6 and
WCOSS2**. ``reg_tests/detect_machine.sh`` detects the platform. To skip
detection, set ``MACHINE_ID`` before you start a test, for example
``export MACHINE_ID=ursa``.

Available test suites
---------------------

Each program has its own directory under ``./reg_tests``:

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   * - Suite
     - Entry point
     - Tests
   * - chgres_cube
     - ``driver.sh``
     - c96.fv3.restart, c192.fv3.history, c96.fv3.netcdf,
       c96.fv3.netcdf2wam, c96.gefs.grib2, c192.gfs.grib2,
       25km.conus.gfs.grib2, 25km.conus.gfs.pbgrib2,
       3km.conus.hrrr.gfssdf.grib2, 3km.conus.hrrr.newsfc.grib2,
       13km.conus.nam.grib2, 13km.conus.rap.grib2,
       13km.conus.rap-smoke.grib2, 13km.na.gfs.ncei.grib2. The
       directory also has scripts for nemsio and sigio input
       (c96.fv3.nemsio, c96.gfs.nemsio, c96.gfs.sigio), but ``driver.sh``
       doesn't submit them. They need a ``-DCHGRES_ALL=ON`` build.
   * - cpld_gridgen
     - ``rt.sh``
     - One test per ocean resolution listed in ``rt.conf`` (mx025, mx050,
       mx100, mx500, mx900)
   * - global_cycle
     - ``driver.sh``
     - C768.fv3gfs, C768.lndincsnow, C48.noahmp.coupled,
       C192.jedi_lndincsoilnoahmp, C192.gsitile_lndincsoilnoahmp
   * - grid_gen
     - ``driver.sh``
     - c96.uniform, c96.viirs.bnu, gfdl.regional, esg.regional,
       esg.regional.pct.cat, regional.gsl.gwd
   * - ice_blend
     - ``driver.sh``
     - ice_blend
   * - ocnice_prep
     - ``rt.sh``
     - Ocean and ice warm starts from mx025 to mx050 and mx100, as listed in
       ``rt.conf``
   * - regrid_sfc
     - ``driver.sh``
     - gauss2fv3incr
   * - snow2mdl
     - ``driver.sh``
     - snow2mdl.global, snow2mdl.hemi
   * - weight_gen
     - ``driver.sh``
     - weight_gen

Configuration: ``rt.control``
-----------------------------

Every consistency test script sources ``reg_tests/rt.control``. It holds
all of the machine and user settings, and loads the
``build.<machine>.<compiler>`` module. Edit this file before you run any
test.

**Machine settings**, in the ``case ${MACHINE_ID}`` block:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Variable
     - Description
   * - ``WORK_DIR``
     - Scratch directory for clones, run directories and output. Defaults
       to a per-user ``stmp`` location.
   * - ``HOMEreg``
     - Root of the shared input and baseline data
       (``${HOMEreg}/<suite>/input_data``, ``${HOMEreg}/<suite>/baseline_data``,
       and so on). Normally you don't need to change this.
   * - ``PROJECT_CODE``
     - Batch account that jobs are charged to. **Set this to an allocation
       you can use.**
   * - ``QUEUE``
     - Batch queue or QOS.
   * - ``SCHEDULER``
     - ``slurm`` or ``pbs``.
   * - ``COMPILER``
     - ``intelllvm`` or ``intel``. Selects the build module that gets
       loaded.

**Suite toggles**: ``RUN_CHGRES_CUBE``, ``RUN_CPLD_GRIDGEN``,
``RUN_GLOBAL_CYCLE``, ``RUN_GRID_GEN``, ``RUN_ICE_BLEND``,
``RUN_OCNICE_PREP``, ``RUN_REGRID_SFC``, ``RUN_SNOW2MDL`` and
``RUN_WEIGHT_GEN``. Set one to anything other than ``"true"`` to skip that
suite when you run the full set with ``reg_tests/rt.sh``.

**Other settings:**

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Variable
     - Description
   * - ``MAILTO``
     - Space-separated email addresses that receive the results. The
       scripts call ``mail``.
   * - ``TIMEOUT_LIMIT``
     - Seconds to wait for a suite's ``summary.log`` (default 3600).
   * - ``UPDATE_BASELINE``
     - ``TRUE`` creates new baselines (see `Updating baselines`_).
   * - ``REPO_BRANCH``, ``REPO_LOC``
     - Branch and repository that ``reg_tests/rt.sh`` clones and tests.

Preparing a clone
-----------------

Before you run a single suite from your own clone, build the code and
link the fixed directories:

.. code-block:: console

   ./build_all.sh
   cd fix
   ./link_fixdirs.sh emc <machine>     # e.g. ./link_fixdirs.sh emc ursa

``reg_tests/rt.sh`` does both steps for you on the copy it clones.

Running the full set: ``reg_tests/rt.sh``
-----------------------------------------

Use this mode to test a branch end to end. It is also suitable for
``cron``.

.. code-block:: console

   cd reg_tests
   ./rt.sh [logfile]                  # default log file is ./rtsh.log

``rt.sh`` does the following:

#. Sources ``rt.control`` from the directory you run it in.
#. Deletes any old ``${WORK_DIR}/UFS_UTILS``, then clones ``REPO_BRANCH``
   from ``REPO_LOC`` into ``${WORK_DIR}/UFS_UTILS``.
#. Exits without testing if the cloned commit matches the one in
   ``${WORK_DIR}/prev_hash.txt`` (the last commit tested).
#. Runs ``build_all.sh`` and ``fix/link_fixdirs.sh emc <machine>``.
#. Starts every enabled suite at the same time and waits for all of them
   to finish.
#. Writes a pass or fail line for each suite to
   ``${WORK_DIR}/reg_test_results.txt``, sends it to ``MAILTO``, and
   records the commit hash in ``prev_hash.txt``.

.. note::

   ``rt.sh`` tests the **remote** ``REPO_BRANCH``, not the files in your
   working tree. To test unpushed changes, push them to a branch and set
   ``REPO_BRANCH``/``REPO_LOC`` to it, or run a single suite as described
   below. Delete ``${WORK_DIR}/prev_hash.txt`` to force a commit that was
   already tested to be tested again. On WCOSS2, ``rt.sh`` won't run on the
   production machine.

Running a single suite
----------------------

To test the code in your own clone, run a single suite from its directory
**after you build the clone**.

For chgres_cube, global_cycle, grid_gen, ice_blend, regrid_sfc,
snow2mdl and weight_gen:

.. code-block:: console

   cd reg_tests/<suite>
   ./driver.sh                        # or: nohup ./driver.sh > driver.out 2>&1 &

The driver submits one batch job per test, then submits a summary job
that waits for the test jobs. The driver polls until the summary job
writes ``summary.log``, then emails ``MAILTO``. To change the resources or
the tests that run on your machine, edit the ``submit_test`` lines in
``driver.sh``. The fields are: log suffix, tasks per node, nodes, memory,
wall time, partition, Slurm cluster, exclusive, job name, script and
dependency job ID.

For cpld_gridgen and ocnice_prep:

.. code-block:: console

   cd reg_tests/<suite>
   ./rt.sh [-b] [-c] [-m] [-h]

* ``-b`` - rebuild UFS_UTILS before testing. **This deletes and rebuilds
  the** ``build``, ``exec`` **and** ``lib`` **directories of the clone.**
* ``-c`` - create a new baseline in ``${WORK_DIR}``
  (``${WORK_DIR}/cpld_gridgen/baseline_data`` or
  ``${WORK_DIR}/reg-tests/ocnice_prep/baseline_data``) instead of comparing
  against the official one.
* ``-m`` - compare against the new baseline made with ``-c`` instead of
  the official one.
* ``-h`` - show help.

The tests to run are listed in ``rt.conf``, one line per test. Lines
that start with ``#`` are skipped.

.. warning::

   The global_cycle and regrid_sfc drivers set
   ``NWPROD=${WORK_DIR}/UFS_UTILS`` and run the executables and fixed files
   from that directory, **not** from your clone. When you run these two
   suites by themselves, make sure ``${WORK_DIR}/UFS_UTILS`` contains the
   code you want to test, for example by building there. Otherwise the
   results reflect whatever code is already there, for example the last
   ``rt.sh`` clone. The other suites use the clone that contains the
   ``reg_tests`` directory.

Results
-------

* **Run directories**: ``${WORK_DIR}/reg-tests/<suite>/...``
* **Per-test logs**, in ``reg_tests/<suite>``:

  * ``driver.sh`` suites: ``consistency.log<NN>``.
  * cpld_gridgen and ocnice_prep: ``run_<test>.log``, and
    ``RegressionTests_<machine>.<compiler>.log``, which holds the combined
    per-test comparison logs.

* **Suite summary**: ``reg_tests/<suite>/summary.log``.

  * ``driver.sh`` suites: one ``<<< ... TEST PASSED >>>`` or
    ``<<< ... TEST FAILED >>>`` line per test.
  * cpld_gridgen and ocnice_prep: ``All tests passed``, or the list of
    failed comparisons.

* **Full-set summary** (``rt.sh`` only):
  ``${WORK_DIR}/reg_test_results.txt``. A suite fails if its
  ``summary.log`` is missing or contains ``FAILED``.

A test passes when its output matches the baseline in
``${HOMEreg}/<suite>/baseline_data``. NetCDF output is compared with
``nccmp -dmfqS`` and binary output (snow2mdl) is compared with ``cmp``.
Any test failure must be resolved or explained in the pull request
before it is merged.

Updating baselines
------------------

If a change is expected to alter results, the repository managers make new
baselines after the pull request is reviewed. Making baselines requires
write access to ``HOMEreg``.

* **driver.sh suites**: set ``UPDATE_BASELINE="TRUE"`` in ``rt.control``
  and run the suites. Each test that fails calls ``update_baseline.sh``.
  The script copies the new output to
  ``${HOMEreg}/<suite>/baseline_data/<test>.<commit>`` (``<commit>`` is the
  short hash from ``get_hash.sh``), makes the copy read-only, and points
  the ``<test>`` symlink at it.
* **cpld_gridgen and ocnice_prep**: ``rt.sh -c`` writes a new baseline to
  ``${WORK_DIR}``, and ``rt.sh -m`` checks results against it. When
  ``reg_tests/rt.sh`` runs with ``UPDATE_BASELINE="TRUE"``, it passes
  ``-c`` to these suites. The official baseline is then replaced by hand.

Known issues
------------

* On Hercules, the first ``submit_test`` line in
  ``reg_tests/chgres_cube/driver.sh`` (c96.fv3.restart) has one extra
  ``false`` argument. The remaining arguments shift by one, so the job is
  submitted with an invalid script name and dependency. The submission is
  expected to fail, which stops the chgres_cube driver on Hercules. Remove
  the extra ``false`` in your clone before you run chgres_cube there.
* While a suite runs, its scripts wait in a loop for ``summary.log``. The
  ocnice_prep summary job only starts if every test job succeeds
  (``afterok``). If a test job fails, ``summary.log`` is never written, so
  check the ``run_*.log`` files and the batch queue whenever a run seems
  to hang.
