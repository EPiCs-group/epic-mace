"""Angle restraints must not depend on the RDKit version.

RDKit changed the penalty of UFFAddAngleConstraint between versions 2020.09
(0.5*k*error**2, error in radians) and 2021.09 (k*error**2, error in
degrees). Unconverted, the donor-metal-donor restraints were about 6,565
times stiffer with newer RDKit, and the energy of Ru(bipy)3 was above
10,000 kcal/mol.
"""

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolTransforms

from mace import ComplexFromLigands
from mace._complex_object import _AngleConstraintScale


def test_penalty_is_k_times_squared_error_in_radians():
    mol = Chem.AddHs(Chem.MolFromSmiles('O'))
    assert AllChem.EmbedMolecule(mol, randomSeed = 1) == 0
    conf = mol.GetConformer()
    rdMolTransforms.SetAngleDeg(conf, 1, 0, 2, 100.0)
    ff = AllChem.UFFGetMoleculeForceField(mol)
    ff.Initialize()
    E0 = ff.CalcEnergy()
    k = 200.0
    ff = AllChem.UFFGetMoleculeForceField(mol)
    ff.UFFAddAngleConstraint(1, 0, 2, False, 110.0, 110.0, k * _AngleConstraintScale())
    ff.Initialize()
    assert ff.CalcEnergy() - E0 == pytest.approx(k * np.radians(10.0)**2, rel = 1e-3)


def test_chelate_complex_energy_has_no_large_restraint_penalty():
    bipy = 'c1cc[n:1]c(-c2cccc[n:1]2)c1'
    X = ComplexFromLigands([bipy]*3, '[Ru+2]', 'OH').GetStereomers(regime = 'CA')[0]
    confId = X.AddConformer(randomSeed = 7)
    assert confId != -1
    conf = X.mol3Dx.GetConformer(confId)
    E = conf.GetDoubleProp('E')
    E_uff = AllChem.UFFGetMoleculeForceField(X.mol3Dx, confId = confId).CalcEnergy()
    # all restraints together cost less than 50 kcal/mol
    assert 0.0 <= E - E_uff < 50.0
