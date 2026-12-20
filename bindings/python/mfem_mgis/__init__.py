"""Python bindings of the MFEM/MGIS library.

Importing this package initializes the library: in parallel builds,
``MPI_Init`` is called with the arguments of the python interpreter.
"""

from ._core import *