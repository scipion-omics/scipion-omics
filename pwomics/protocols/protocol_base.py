# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
"""Base class of the pwomics protocols."""

import json

from pwem.protocols import EMProtocol
from pyworkflow.object import Pointer, PointerList

# Form parameters that change how a run is executed, not what it computes.
EXECUTION_PARAMS = frozenset(['runName', 'runMode', 'hostName', 'numberOfThreads', 'numberOfMpi',
                              'useQueue', 'queueParams', 'useQueueForSteps', 'comment'])


def _describePointer(pointer):
    """Which output a pointer selects: producing run, output name and file."""
    target = pointer.getObjValue()
    try:
        value = pointer.get()
    except Exception:  # A dangling pointer must not stop the run from being defined.
        value = None
    getFileName = getattr(value, 'getFileName', None)
    return [target.getObjId() if target is not None else None, pointer.getExtended() or None,
            getFileName() if callable(getFileName) else None]


class OmicsProtocol(EMProtocol):
    """EMProtocol whose steps are repeated on Continue when the inputs change.

    On Continue, pyworkflow skips every finished step whose function name and
    stored arguments are unchanged. Most steps take no arguments and read
    their inputs from the form, so a run whose inputs were edited was
    reported as finished without running again. Each step's stored
    arguments therefore also carry a signature of the form: parameter values
    and, for each input, the producing run, output and file. The function
    still receives only its own arguments. Execution settings (threads, MPI,
    host, queue) are left out, so changing them does not repeat work.
    """

    def _getInputSignature(self):
        signature = {}
        for name, attr in self.iterDefinitionAttributes():
            if name in EXECUTION_PARAMS or name.startswith('_'):
                continue
            if isinstance(attr, Pointer):
                signature[name] = _describePointer(attr)
            elif isinstance(attr, PointerList):
                signature[name] = [_describePointer(pointer) for pointer in attr]
            elif hasattr(attr, 'get'):
                signature[name] = attr.get()
        return json.dumps(signature, sort_keys=True, default=str)

    def _insertFunctionStep(self, func, *funcArgs, **kwargs):
        index = super()._insertFunctionStep(func, *funcArgs, **kwargs)
        step = self._steps[-1]
        if len(self._steps) == 1 or getattr(self, '_inputSignature', None) is None:
            # First step of this definition: read the form as it is now.
            self._inputSignature = self._getInputSignature()
        step.argsStr.set(json.dumps({'args': json.loads(step.argsStr.get()),
                                     'inputs': self._inputSignature}))
        return index
