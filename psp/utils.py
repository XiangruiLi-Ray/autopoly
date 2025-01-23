from rdkit.Chem import rdchem
from rdkit import Chem
import numpy as np
import py3Dmol
import ase


def head(mol: rdchem.Mol):
    """
    Here we define atom * with isotope 1 as head
    """
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "*" and atom.GetIsotope() == 1:
            neighbor = atom.GetNeighbors()[0]
            return neighbor.GetIdx()
    raise LookupError("Cannot find the head, please check whether your mol contains [*1] atom")


def tail(mol: rdchem.Mol):
    """
    Here we define atom * with isotope 2 as tail
    """
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "*" and atom.GetIsotope() == 2:
            neighbor = atom.GetNeighbors()[0]
            return neighbor.GetIdx()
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


def rotate(positions, axis, angle):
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

    return np.dot(positions, R.T)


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
    head_idx = head(mol)
    tail_idx = tail(mol)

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


def calc_crystal_cell(positions, scaling = 1.5):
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


def rdmol2ase(mol: rdchem.Mol, conf_idx = 0) -> ase.Atoms:
    """
    transform rdmol to ase atoms
    """
    positions = mol.GetConformers()[conf_idx].GetPositions()
    xlo, xhi, ylo, yhi, zlo, zhi = calc_crystal_cell(positions)

    cell = np.array([
        [xhi-xlo, 0, 0],
        [0, yhi-ylo, 0],
        [0, 0, zhi-zlo]
    ])

    ase_atoms = ase.Atoms(
        numbers = [atom.GetAtomicNum() for atom in mol.GetAtoms()],
        positions = mol.GetConformers()[conf_idx].GetPositions(),
        pbc=True,
        cell=cell
    )

    return ase_atoms

def to_lammps(mol):
    """
    transform rdkit mol to lammps file
    """

    return
