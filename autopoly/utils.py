from rdkit.Chem import AllChem, rdchem, rdmolops
from rdkit import Chem
import numpy as np
import py3Dmol
import ase
from rdkit import Chem
from rdkit.Chem import rdDistGeom
import numpy as np
import json
import pandas as pd


def head(mol: rdchem.Mol, neighbor = False):
    """
    Here we define atom * with isotope 1 as head
    """
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "*" and atom.GetIsotope() == 1:
            if neighbor == True:
                neighbor = atom.GetNeighbors()[0]
                return atom.GetIdx(), neighbor.GetIdx()
            else: 
                return atom.GetIdx()
    raise LookupError("Cannot find the head, please check whether your mol contains [*1] atom")


def tail(mol: rdchem.Mol, neighbor: bool = False):
    """
    Here we define atom * with isotope 2 as tail
    """
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "*" and atom.GetIsotope() == 2:
            if neighbor == True:
                neighbor = atom.GetNeighbors()[0]
                return atom.GetIdx(), neighbor.GetIdx()
            else: 
                return atom.GetIdx()
    raise LookupError("Cannot find the tail, please check whether your mol contains [*2] atom")


def ht_vec(mol: rdchem.Mol):
    """
    Generate vector pointing from head to tail
    """
    head_idx = head(mol)
    tail_idx = tail(mol)
    conf = mol.GetConformer()
    vec = conf.GetPositions()[tail_idx] - conf.GetPositions()[head_idx]
    return vec


def parallel(positions, vector, direction):
    """
    This function is used to parallel a polymer to certain direction based on head tail vector
    """
    vector = vector / np.linalg.norm(vector)
    direction = direction / np.linalg.norm(direction)

    rot_axis = np.cross(vector, direction)

    rot_axis = rot_axis / np.linalg.norm(rot_axis)

    cos_angle = np.dot(vector, direction)
    angle = np.arccos(cos_angle)

    K = np.array([[0, -rot_axis[2], rot_axis[1]],
                  [rot_axis[2], 0, -rot_axis[0]],
                  [-rot_axis[1], rot_axis[0], 0]])
    rotation_matrix = (np.eye(3) + np.sin(angle) * K + 
                      (1 - cos_angle) * np.matmul(K, K))
    
    return np.dot(positions, rotation_matrix.T)


def translate(positions, direction):
    """
    translate a position matrix to certain diection
    """
    return positions + direction


def rotate(positions, axis, angle, point = None):
    """
    rotate a polymer along a vector with angle
    """
    axis = axis / np.linalg.norm(axis)

    K = np.array([[0, -axis[2], axis[1]],
                [axis[2], 0, -axis[0]],
                [-axis[1], axis[0], 0]])

    R = (np.eye(3) + 
        np.sin(angle) * K + 
        (1 - np.cos(angle)) * np.matmul(K, K))
    
    if point == None:
        return np.dot(positions, R.T)
    else:
        translated_positions = positions - point
        return (np.dot(translated_positions, R.T) + point)


def viewer(mol: rdchem.Mol, 
           conf_idx: int = 0,
           width=400, height=400, 
           style={"stick": {}, "sphere": {"scale": 0.3}}):
    """
    view 3d structure of mol object
    """
    conf_id = mol.GetConformers()[conf_idx].GetId()
    data = Chem.MolToMolBlock(mol, confId=conf_id)
    view = py3Dmol.view(data=data, 
                        width=width, 
                        height=height,
                        style=style)
    view.show()


def connect_ht(mol: rdchem.Mol, bond_type = rdchem.BondType.SINGLE):
    """
    connect head and tail, and update conformer
    """
    _, head_idx = head(mol, neighbor=True)
    _, tail_idx = tail(mol, neighbor=True)

    rwmol = Chem.RWMol(mol)
    rwmol.AddBond(head_idx, tail_idx, order = bond_type)

    positions = mol.GetConformer().GetPositions()
    mol.RemoveAllConformers()

    asterisks = []
    for atom in rwmol.GetAtoms():
        if atom.GetSymbol() == '*':
            asterisks.append(atom.GetIdx())
    
    for idx in sorted(asterisks, reverse=True):
        rwmol.RemoveAtom(idx)
        positions = np.delete(positions, idx, axis=0)

    mol = rwmol.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.SetPositions(positions)
    mol.AddConformer(conf)

    return mol


def calc_crystal_box(positions, scaling: float = 1.0):
    """
    calculate the cell for crystal polymers
    """
    xlo = np.min(positions[:,0])
    xhi = np.max(positions[:,0])

    ylo = np.min(positions[:,1]) * scaling
    yhi = np.max(positions[:,1]) * scaling

    zlo = np.min(positions[:,2]) * scaling
    zhi = np.max(positions[:,2]) * scaling
    return xlo, xhi, ylo, yhi, zlo, zhi


def rdmol2ase(mol: rdchem.Mol, positions) -> ase.Atoms:
    """
    transform rdmol to ase atoms
    """
    xlo, xhi, ylo, yhi, zlo, zhi = calc_crystal_box(positions)

    cell = np.array([
        [xhi-xlo, 0, 0],
        [0, yhi-ylo, 0],
        [0, 0, zhi-zlo]
    ])

    ase_atoms = ase.Atoms(
        numbers = [atom.GetAtomicNum() for atom in mol.GetAtoms()],
        positions = positions,
        pbc=True,
        cell=cell
    )

    return ase_atoms

def maximize_atom_distance(mol: rdchem.Mol, atom1_idx: int, atom2_idx: int, max_distance: float = 100.0, random_seed = 42):
    """
    Maximize distance between two atoms by manipulating the bounds matrix
    """
    bm = rdDistGeom.GetMoleculeBoundsMatrix(mol)
    
    # Set upper bound for these atoms
    bm[atom1_idx, atom2_idx] = max_distance  # Upper bound
    bm[atom2_idx, atom1_idx] = max_distance
    
    # Create the distance geometry embedding parameters
    params = rdDistGeom.ETKDGv3()
    params.SetBoundsMat(bm)  # Set our modified bounds matrix
    params.pruneRmsThresh = -1  # Don't prune similar conformers
    params.randomSeed = random_seed
    
    # Generate conformer with our constraints
    success = rdDistGeom.EmbedMolecule(mol, params)
    
    if success == -1:
        raise ValueError("Embedding failed! Try a different max_distance value.")
    
    # Calculate achieved distance
    conf = mol.GetConformer()
    pos = conf.GetPositions()
    achieved_distance = np.linalg.norm(pos[atom1_idx] - pos[atom2_idx])
    
    return mol, achieved_distance


def estimate_shortest_path(mol: rdchem.Mol, idx1: int, idx2: int, scaling: float = 1.1) -> float:
    """
    Find the length of shortest path based on bond length
    """
    # embed molecule based on general method
    AllChem.EmbedMolecule(mol, randomSeed=42)  # Generate 3D coordinates
    AllChem.MMFFOptimizeMolecule(mol) 
    path = rdmolops.GetShortestPath(mol, idx1, idx2)

    total_distance = 0
    for i in range(len(path) - 1):
        # Get bond between consecutive atoms in path
        bond = mol.GetBondBetweenAtoms(path[i], path[i+1])
        # Get bond length
        bond_length = AllChem.GetBondLength(mol.GetConformer(), path[i], path[i+1])
        total_distance += bond_length
    return total_distance * scaling


def gas_phase_charges():
    """
    This function is to assign gas phase charges to the molecule
    (to make sure faster performance instead of AM1-BCC method slowdown for large system)
    """
    
    return


def load_json_file(dir) -> dict:
    with open(dir, 'r') as f:
        data = json.load(dir)
    
    return data

def load_text_file(dir) -> pd.DataFrame:
    with open(dir, 'r') as f:
        df = pd.read_csv(dir, sep=" ", names= ["step", "temp", "tot_p" , "x_p", "y_p", "z_p"], comment= "#")
    
    return df





    
