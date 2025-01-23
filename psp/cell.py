from rdkit.Chem import AllChem as Chem
import numpy as np
from psp import calc
from typing import List
from rdkit.Chem import AllChem as Chem
from openff.toolkit import Molecule, Topology, ForceField, unit
from openff.interchange import Interchange
from openff.interchange.components.mdconfig import MDConfig
from openff.interchange.components._packmol import (
    UNIT_CUBE,
    pack_box,
)


DEFAULT_FF = "openff_unconstrained-2.0.0.offxml"
DEFAULT_BOX_SIZE_GAS = 40  # A for gas phase
DEFAULT_BOX_SIZE_LIQ = 26  # A for liq phase
DEFAULT_NUM_MOLS = 100


def estimate_box_size(smiles: str, n_mols: int = DEFAULT_NUM_MOLS, scaling: float = 2):
    """
    This function is used to estimate box size based on mol volumes
    """
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    embed_success = Chem.EmbedMolecule(mol)
    #make sure the embedding is successful
    if embed_success == 0:
        pass
    else:
        Chem.EmbedMolecule(mol, useRandomCoords = True)
    vol = Chem.ComputeMolVolume(mol)
    total_vol = n_mols * scaling * vol
    size = total_vol ** (1 / 3)
    return size


def topology(mol: Molecule):
    """
    This funcion is used to add conformer for a molecule object and return its topology
    """
    mol.generate_conformers(n_conformers=1, rms_cutoff=0.1 * unit.angstrom),
    top = mol.to_topology()

    return top


def amorphous_cell(smi,
                   num):
    """
    This function is to create amorphous phase polymer
    """
    #initialize molecule
    mol = Chem.MolFromSmiles(smi)
    mol = Chem.addHs(mol)


    return


def crystal_cell(smi, 
                density=0.7, 
                margin=(0.75, 1.0, 1.0),
                alpha=1, theta=1, d=1,
                dist_min=2.5, dist_max=3.0, step=0.1, 
                max_iter=100, wrap=True, confId=0,
                chain1rot=False, FixSelfRot=True):
    """
    This function is to create 
    """

    #initialize molecule and conformer
    mol = Chem.MolFromSmiles(smi)
    mol = Chem.addHs(mol)
    Chem.EmbedMolecule(mol)


    #align the molecule
    conf = mol.GetConformer()
    position = conf.GetPositions()



    

    return 