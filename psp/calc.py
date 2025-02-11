import numpy as np
from rdkit.Chem import rdchem

def distance_matrix(coord1, coord2=None):
    """
    Calculate the distance matrix
    """
    coord1 = np.array(coord1)
    coord2 = np.array(coord2) if coord2 is not None else coord1
    dist_matrix = np.sqrt(np.sum((coord1[:, np.newaxis, :] - coord2[np.newaxis, :, :])**2, axis=-1))
    
    return dist_matrix


