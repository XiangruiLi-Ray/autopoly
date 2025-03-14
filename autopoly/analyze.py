import numpy as np
import json
import pandas as pd
from ase import Atoms


def smooth(x, y, window):
    """
    Smooth y values by averaging neighboring points.
    """
    # Convert inputs to numpy arrays
    x = np.array(x)
    y = np.array(y)
    
    # Create output array
    y_smoothed = np.zeros_like(y)
    
    # Calculate padding size
    pad = window // 2
    
    # Pad the array to handle endpoints
    y_padded = np.pad(y, (pad, pad), mode='edge')
    
    # Apply sliding window
    for i in range(len(y)):
        start = i
        end = i + window
        y_smoothed[i] = np.mean(y_padded[start:end])
    
    return x, y_smoothed


def load_json_file(dir) -> dict:
    with open(dir, 'r') as f:
        data = json.load(dir)
    
    return data


def load_text_file(dir) -> pd.DataFrame:
    with open(dir, 'r') as f:
        df = pd.read_csv(dir, sep="\s+", names= ["step", "temp", "tot_p" , "x_p", "y_p", "z_p", "PotEng"], comment= "#")
    
    return df


def dump_volume(atoms_list: list[Atoms]):
    volume_list = []
    for atoms in atoms_list:
        volume_list.append(atoms.get_volume())

    return np.array(volume_list)