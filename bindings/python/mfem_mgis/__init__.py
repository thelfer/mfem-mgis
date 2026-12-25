"""Python bindings of the MFEM/MGIS library.

Importing this package initializes the library: in parallel builds,
``MPI_Init`` is called with the arguments of the python interpreter.
"""

import mgis
import mgis.behaviour

from mgis import (
    Context,
    VerbosityLevel,
    convertToVerbosityLevel,
    setDefaultVerbosityLevel,
    getDefaultVerbosityLevel,
)
from ._mfem_mgis import *