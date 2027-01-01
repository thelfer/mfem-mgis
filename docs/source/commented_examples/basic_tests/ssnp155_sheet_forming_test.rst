SSNP155SheetFormingTest
=======================

The sources of this test live in mfem-mgis, in
``tests/mechanics/SSNP155SheetFormingTest.cxx``.

Description:

Code_Aster test SSNP155 (V6.03.155), NAFEMS contact benchmark 3: a rigid
punch bends a plastic sheet into a rigid die, then is removed. Half model
in plane strain, without friction, in mm, N and MPa. The sheet is 1 mm
thick and its half length is 60 mm; the punch is a circle of radius
23.5 mm which touches the middle ``A`` of the upper face of the sheet and
goes down by 28.5 mm, then goes up; the die is the half plane y <= 0 with a
groove of radius 25 mm centred 4 mm below its upper face and a fillet of
radius 4 mm. The sheet turns by about 80 degrees: the behaviour is written
with the Hencky strain measure, with von Mises plasticity and the hardening
table of the manual. The mesh is built by the test.

The manual states that a stabilisation is indispensable and uses a slow
dynamic computation: the quasi-static equilibrium becomes unstable when a
node of the upper face leaves the contact and the sheet jumps. The
stabilisation is here a linear viscosity of the behaviour, larger for the
complete case: without it the computation stops at 21.6 mm of stroke.

The force on the punch is read on the curve of Code_Aster in the manual, to
about 2 N: it is checked up to 15 mm of stroke, later it jumps when a node
leaves or enters the contact. The angle between the two wings of the sheet
is defined by the points of the lower face at 40 mm and 60 mm from the
symmetry plane: NAFEMS gives 20.50 degrees at the end of the stroke, and
the angles at 15 mm and after the removal of the punch are those of an
independent computation with beam elements, since the NAFEMS value after
the removal, 45.53 degrees, is not reproduced: the corrected computation
gives 48.19 degrees, as the beam model (48.20) and OptiStruct (48.38).

.. figure:: ../img/SSNP155SheetFormingScheme.png
    :align: center
    :alt: Scheme of the problem: a rigid punch touches the sheet at the point A, the die has a groove of radius 25 and a fillet of radius 4.

.. figure:: ../img/SSNP155SheetFormingResult.png
    :align: center
    :alt: Schematic deformed state at the end of the stroke: the sheet is bent into the die around the punch, the angle between its wings is the checked quantity.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./SSNP155SheetFormingTest libBehaviourTest.so

Only the first 15 mm of the stroke are computed: five forces within 3% and
the angle within 0.5 degree are checked. The variant
``SSNP155SheetFormingTestComplete``, which computes the whole stroke and
the removal of the punch, is in the stress tier. The test fails with a
small-strain behaviour, with yield stresses 5% too high or with a sharp
corner on the die (issue #598).
