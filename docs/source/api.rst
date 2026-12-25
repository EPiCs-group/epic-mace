Package API
===========

.. note::
    Results depend on random numbers. Pass ``randomSeed`` to
    :meth:`mace.Complex.AddConformers` and :meth:`mace.Complex.FindStereomers`
    to get the same structures again; this holds for one version of RDKit.

.. automodule:: mace
   :members:
   :member-order: bysource


Optional modules
----------------

The functions used by the graphical interface can be called from Python as
well: ``mace._uma.OptimizeConformer`` (geometry optimization with UMA or
another ASE calculator, see :doc:`gui`) and ``mace._chemdraft`` (exchange with
ChemDraft). Their modules are marked as internal, and their arguments may
change between versions.
