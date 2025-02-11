from rdkit.Chem import AllChem as Chem
from psp.utils import *
import numpy as np
from psp.calc import *
from psp.poly import *
from openff.toolkit import Molecule, Topology, ForceField, unit
from openff.interchange import Interchange
from openff.interchange.components.mdconfig import MDConfig
from openff.interchange.components._packmol import (
    UNIT_CUBE,
    pack_box,
)


DEFAULT_FF = "openff-2.0.0.offxml"
DEFAULT_NUM_MOLS = 10


def estimate_box_size(smiles: str, n_mols: int = DEFAULT_NUM_MOLS, scaling: float = 1.2):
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


def gas_sim(smi: str, 
            box_size: float = None
            ) -> Interchange:
    """
    This function is to create gas phase polymer
    """
    # initialize molecule
    molecule = Molecule.from_smiles(smi)

    if box_size is None:
        box_size = estimate_box_size(smi, n_mols=1, scaling=2) #should be large enough to prevent self interaction
    else:
        box_size = float(box_size)

    # create topology
    top = molecule.generate_conformers(n_conformers=1, rms_cutoff=0.1 * unit.angstrom)
    ff = ForceField(DEFAULT_FF)

    # create interchange
    interchange = Interchange.from_smirnoff(ff, top, box = box_size * UNIT_CUBE * unit.angstrom)
    interchange.to_lammps("out")
    mdconfig = MDConfig.from_interchange(interchange)
    mdconfig.write_lammps_input(input_file="header.in", interchange=interchange)

    return interchange


def amorphous_sim(smi: str, 
                   n_mols: int = DEFAULT_NUM_MOLS, 
                   box_size: float = None
                   ) -> Interchange:
    """
    This function is to create amorphous phase polymer
    """
    # initialize molecule
    molecule = Molecule.from_smiles(smi)

    if box_size is None:
        box_size = estimate_box_size(smi, n_mols=n_mols)
    else:
        box_size = float(box_size)

    # create topology
    top = pack_box(
        molecules=[molecule],
        number_of_copies=[n_mols],
        box_vectors=box_size * UNIT_CUBE * unit.angstrom,
    )
    ff = ForceField(DEFAULT_FF)

    # create interchange
    interchange = Interchange.from_smirnoff(ff, top, box = box_size * UNIT_CUBE * unit.angstrom)
    interchange.to_lammps("out")
    mdconfig = MDConfig.from_interchange(interchange)
    mdconfig.write_lammps_input(input_file="header.in", interchange=interchange)

    return interchange


def crystal_sim(smi: str, 
                 cell: tuple = (3, 3),
                 dist_min: float = 3, dist_max: float = 4, trans_step: float = 0.1, rot_step: int = 10, max_iter: int =100,
                 ) -> Interchange:
    """
    This function is used to create crystalline phase polymer
    """
    # initialize molecule and conformer
    mol = Chem.MolFromSmiles(smi)
    mol = Chem.AddHs(mol)
    h_idx = head(mol)
    t_idx = tail(mol)
    mol, dist = maximize_atom_distance(mol, h_idx, t_idx, max_distance=100, random_seed=42)
    vector = ht_vec(mol)
    
    # align the molecule to x axis
    positions = mol.GetConformer().GetPositions()
    positions1 = parallel(positions, vector, [1,0,0])
    mol.GetConformer().SetPositions(positions1)

    #connect head and tail 
    mol = connect_ht(mol)
    positions1 = mol.GetConformer().GetPositions()
    mol.RemoveAllConformers()

    #adjust chain distance
    for i in np.arange(0, 2*np.pi, 2*np.pi/rot_step):
        inter_dist = dist_min
        inter_dist_list = []
        positions2 = rotate(positions1, [1,0,0], i) + np.array([0, inter_dist, 0])
        for j in range(max_iter):
            dist_matrix = distance_matrix(positions1, positions2)
            if dist_matrix.min() >= dist_min and dist_matrix.min() <= dist_max:
                break
            elif dist_matrix.min() > dist_max:
                positions2 -= np.array([0,trans_step,0])
                inter_dist -= trans_step
            elif dist_matrix.min() < dist_min:
                positions2 += np.array([0,trans_step,0])
                inter_dist += trans_step
        inter_dist_list.append(inter_dist)
    inter_dist = max(inter_dist_list)

    # create a supercell
    ycell, zcell = cell
    y = np.arange(0, inter_dist * ycell, inter_dist)
    z = np.arange(0, inter_dist * zcell, inter_dist)
    Y, Z = np.meshgrid(y, z)

    final_positions = np.array([positions1] * ycell * zcell)
    add_y_vector = np.array([[0, y, 0] for y in Y.flatten()])[:, np.newaxis, :]
    add_z_vector = np.array([[0, 0, z] for z in Z.flatten()])[:, np.newaxis, :]
    final_positions = np.vstack(final_positions + add_y_vector + add_z_vector)

    # create interchange
    molecule = Molecule.from_rdkit(mol, allow_undefined_stereo=True)
    top = Topology.from_molecules([molecule] * ycell * zcell)
    ff = ForceField(DEFAULT_FF)
    
    xlo, xhi, ylo, yhi, zlo, zhi = calc_crystal_box(final_positions, scaling=1.0)
    box = np.array([
        [xhi-xlo, 0, 0],
        [0, inter_dist * ycell, 0],
        [0, 0, inter_dist * zcell]
    ])

    interchange = Interchange.from_smirnoff(ff, top, positions=final_positions * unit.angstrom, box=box * unit.angstrom)
    interchange.to_lammps("out")
    mdconfig = MDConfig.from_interchange(interchange)
    mdconfig.write_lammps_input(input_file="header.in", interchange=interchange)

    return interchange