from rdkit.Chem import AllChem as Chem
from autopoly.utils import *
import numpy as np
from autopoly.calc import *
from autopoly.poly import *
from openff.toolkit import Molecule, Topology, ForceField, unit
from openff.interchange import Interchange
from openff.interchange.components.mdconfig import MDConfig
from openff.interchange.components._packmol import (
    UNIT_CUBE,
    pack_box,
)
from openff.toolkit import RDKitToolkitWrapper, OpenEyeToolkitWrapper


DEFAULT_FF = "openff-2.0.0.offxml"
DEFAULT_NUM_MOLS = 10


# def estimate_box_size(smiles: str, n_mols: int = DEFAULT_NUM_MOLS, scaling: float = 1.5) -> float:
#     """
#     This function is used to estimate box size based on mol volumes
#     """
#     mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
#     embed_success = Chem.EmbedMolecule(mol)
#     #make sure the embedding is successful
#     if embed_success == 0:
#         pass
#     else:
#         Chem.EmbedMolecule(mol, useRandomCoords = True)
#     vol = Chem.ComputeMolVolume(mol)
#     total_vol = n_mols * scaling * vol
#     size = total_vol ** (1 / 3)

#     return size


def estimate_box_size(smiles: str, n_mols: int = DEFAULT_NUM_MOLS, scaling: float = 1.5):
    """
    This function is used to estimate box size for large molecules
    """
    molecule = Molecule.from_smiles(smiles, allow_undefined_stereo=True)
    molecule.generate_conformers(n_conformers=1, rms_cutoff=0.1 * unit.angstrom, toolkit_registry=RDKitToolkitWrapper())

    dist = distance_matrix(molecule.conformers[0])
    max_dist = np.max(dist)

    return max_dist * scaling


def gas_sim(smi: str, 
            box_size: float = None,
            ) -> Interchange:
    """
    This function is to create gas phase polymer
    """
    # initialize molecule
    molecule = Molecule.from_smiles(smi, allow_undefined_stereo=True)

    if box_size is None:
        box_size = estimate_box_size(smi, n_mols=1, scaling=1.5) #should be large enough to prevent self interaction
    else:
        box_size = float(box_size)

    # create topology
    top = molecule.generate_conformers(n_conformers=1, rms_cutoff=0.1 * unit.angstrom, toolkit_registry=RDKitToolkitWrapper())
    molecule.assign_partial_charges('am1bcc', use_conformers=molecule.conformers, toolkit_registry=OpenEyeToolkitWrapper())
    ff = ForceField(DEFAULT_FF)

    # create interchange
    if len(molecule.atoms) > 100:
        print("Molecule contains over 100 atoms and partial charge assignment will be slow")
    interchange = Interchange.from_smirnoff(ff, top, box = box_size * UNIT_CUBE * unit.angstrom, charge_from_molecules=molecule)

    return interchange


def amorphous_sim(smi: str, 
                   n_mols: int = DEFAULT_NUM_MOLS, 
                   box_size: float = None,
                   sep_charge = True
                   ) -> Interchange:
    """
    This function is to create amorphous phase polymer
    """
    # initialize molecule
    molecule = Molecule.from_smiles(smi, allow_undefined_stereo=True)
    molecule.generate_conformers(n_conformers=1, toolkit_registry=RDKitToolkitWrapper())

    if box_size is None:
        box_size = estimate_box_size(smi, n_mols=n_mols, scaling=1.5)
    else:
        box_size = float(box_size)

    # create topology
    top = pack_box(
        molecules=[molecule],
        number_of_copies=[n_mols],
        box_vectors=box_size * UNIT_CUBE * unit.angstrom,
        tolerance = 0.5 * unit.angstrom
    )
    
    ff = ForceField(DEFAULT_FF)

    # assign charges individually or all together
    if len(molecule.atoms) > 100:
        print("Warning: Molecule contains over 100 atoms and partial charge assignment will be slow")
    if sep_charge:
        molecule.assign_partial_charges('am1bcc', use_conformers=molecule.conformers, toolkit_registry=OpenEyeToolkitWrapper())
        interchange = Interchange.from_smirnoff(ff, top, box = box_size * UNIT_CUBE * unit.angstrom, charge_from_molecules= [molecule] * n_mols)

    # create interchange
    else:
        interchange = Interchange.from_smirnoff(ff, top, box = box_size * UNIT_CUBE * unit.angstrom)

    return interchange


def crystal_sim(smi: str, 
                cell: tuple = (3, 3),
                dist_min: float = 3, dist_max: float = 4, trans_step: float = 0.1, rot_step: int = 10, max_iter: int =100,
                random_seed: int = 42,
                sep_charge = True
                ) -> Interchange:
    """
    This function is used to create crystalline phase polymer
    """
    # initialize molecule and conformer
    mol = Chem.MolFromSmiles(smi)
    mol = Chem.AddHs(mol)
    h_idx = head(mol)
    t_idx = tail(mol)
    max_distance = estimate_shortest_path(mol, h_idx, t_idx)
    mol, dist = maximize_atom_distance(mol, h_idx, t_idx, max_distance=max_distance, random_seed=random_seed)

    # align the molecule to x axis
    positions = mol.GetConformer().GetPositions()
    positions1 = parallel(positions, ht_vec(mol), [1,0,0])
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

    # assign charges individually or all together
    if len(molecule.atoms) > 100:
        print("Warning: Molecule contains over 100 atoms and partial charge assignment will be slow")
    if sep_charge:
        molecule.generate_conformers(n_conformers=1, rms_cutoff=0.1 * unit.angstrom, toolkit_registry=RDKitToolkitWrapper())
        molecule.assign_partial_charges('am1bcc', use_conformers=molecule.conformers, toolkit_registry=OpenEyeToolkitWrapper())
        interchange = Interchange.from_smirnoff(ff, top, positions=final_positions * unit.angstrom, box=box * unit.angstrom, charge_from_molecules = [molecule]*ycell*zcell)
    else:
        interchange = Interchange.from_smirnoff(ff, top, positions=final_positions * unit.angstrom, box=box * unit.angstrom)

    return interchange


def random_crystal_sim(smis: list,
                       nums: list, 
                        cell: tuple = (3, 3),
                        dist_min: float = 3, dist_max: float = 4, trans_step: float = 0.1, rot_step: int = 10, max_iter: int =100,
                        random_seed: int = 42,
                        ) -> Interchange:
    """
    This function is used to create crystalline phase random polymer
    """
    # initialize molecule and conformer
    positions_list = []
    molecule_list = []
    dist_max_list = []
    for i in range(1, 1+cell[0]*cell[1]):
        smi = random_polymer(smis, nums, random_seed=random_seed*i)
        mol = Chem.MolFromSmiles(smi)
        mol = Chem.AddHs(mol)
        h_idx = head(mol)
        t_idx = tail(mol)
        max_distance = estimate_shortest_path(mol, h_idx, t_idx)
        mol, dist = maximize_atom_distance(mol, h_idx, t_idx, max_distance=max_distance, random_seed=random_seed)

        # align the molecule to x axis and move it to x axis
        positions = mol.GetConformer().GetPositions()
        positions1 = parallel(positions, ht_vec(mol), [1,0,0])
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
        dist_max_list.append(max(inter_dist_list))

        positions_list.append(positions1)

        molecule = Molecule.from_rdkit(mol, allow_undefined_stereo=True)
        molecule.generate_conformers(n_conformers=1, rms_cutoff=0.1 * unit.angstrom, toolkit_registry=RDKitToolkitWrapper())
        molecule.assign_partial_charges('gasteiger', use_conformers=molecule.conformers, toolkit_registry=OpenEyeToolkitWrapper())
        molecule._conformers = None # remove conformer
        molecule_list.append(molecule)

    # create a supercell
    inter_dist = max(dist_max_list)
    ycell, zcell = cell
    y = np.arange(0, inter_dist * ycell, inter_dist)
    z = np.arange(0, inter_dist * zcell, inter_dist)
    Y, Z = np.meshgrid(y, z)

    final_positions = np.array(positions_list)
    add_y_vector = np.array([[0, y, 0] for y in Y.flatten()])[:, np.newaxis, :]
    add_z_vector = np.array([[0, 0, z] for z in Z.flatten()])[:, np.newaxis, :]
    final_positions = np.vstack(final_positions + add_y_vector + add_z_vector)
    
    xlo, xhi, ylo, yhi, zlo, zhi = calc_crystal_box(final_positions, scaling=1.0)
    box = np.array([
        [xhi-xlo, 0, 0],
        [0, inter_dist * ycell, 0],
        [0, 0, inter_dist * zcell]
    ])

    top = Topology.from_molecules(molecule_list)
    ff = ForceField(DEFAULT_FF)

    # assign charges individually or all together
    if len(molecule_list[0].atoms) > 100:
        print("Warning: Molecule contains over 100 atoms and partial charge assignment will be slow")
    print("Creating interchange")
    interchange = Interchange.from_smirnoff(ff, top, positions=final_positions * unit.angstrom, box=box * unit.angstrom, charge_from_molecules=molecule_list)

    return interchange


def create_lammps_files(interchange: Interchange) -> None:
    interchange.to_lammps("out")
    mdconfig = MDConfig.from_interchange(interchange)
    mdconfig.write_lammps_input(input_file="header.in", interchange=interchange)