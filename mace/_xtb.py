'''GFN2-xTB and GFN1-xTB, semiempirical tight-binding methods, as ASE
calculators for :func:`mace._uma.OptimizeConformer` and
:func:`mace._db.OptimizeDatabase` (package ``tblite``, imported on first use).

Compared with UMA, they need no GPU, no download of a model and no account.
'''

#%% Constants

Models = ('GFN2-xTB', 'GFN1-xTB')
Task = 'xtb'

_Calculators = {}


class XTBError(Exception):
    '''xTB cannot be used: a package is missing'''


#%% Functions

def ModelName(model):
    '''Name of an xTB method in the standard form

    Arguments:
        model (str): name of a method, e.g. "GFN2-xTB" or "gfn2"

    Returns:
        Optional[str]: the name; None if it is not an xTB method
    '''
    text = str(model).lower().replace('-', '').replace('_', '').replace('xtb', '')
    return {'gfn2': 'GFN2-xTB', 'gfn1': 'GFN1-xTB'}.get(text)


def GetXTBCalculator(model = Models[0]):
    '''Returns an ASE calculator of an xTB method; calculators are cached for
    the process. The total charge and the spin multiplicity are read from
    atoms.info ("charge" and "spin"), as UMA does.

    Arguments:
        model (str): "GFN2-xTB" or "GFN1-xTB"

    Returns:
        ase.calculators.calculator.Calculator: the calculator
    '''
    method = ModelName(model)
    if method is None:
        raise ValueError(f'Unknown xTB method "{model}"; known: {", ".join(Models)}')
    if method in _Calculators:
        return _Calculators[method]
    try:
        from tblite.ase import TBLite
    except ImportError as e:
        raise XTBError('xTB optimization is not installed: pip install "epic-mace[xtb]", or with '
                       'conda (also for Windows): conda install -c conda-forge tblite-python ase') from e

    class XTB(TBLite):

        def check_state(self, atoms, tol = 1e-15):
            # tblite takes the charge from its own parameters. This is the
            # first thing that ASE asks, before it decides if old results
            # are still valid.
            state = {'charge': atoms.info.get('charge', 0), 'multiplicity': atoms.info.get('spin', 1)}
            if any(self.parameters[key] != val for key, val in state.items()):
                self.set(**state)
            return super().check_state(atoms, tol)

        @property
        def name(self):
            return method

    _Calculators[method] = XTB(method = method, verbosity = 0)

    return _Calculators[method]
