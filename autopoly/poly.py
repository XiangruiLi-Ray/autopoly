from rdkit.Chem import AllChem as Chem
import numpy as np
import re

def homo_polymer(smi: str, multi: int, crystal: bool = True) -> str:
    """
    create homopolymer polymer sting
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    match = re.match(pattern, smi)
    
    chain = match.group(1) * multi

    if crystal == True:
        new_smiles = f'[1*]{chain}[2*]'
        return new_smiles
    
    else:
        new_smiles = f'C{chain}C'
        return new_smiles


def alternating_polymer(smi1: str, smi2: str, multi: int, crystal: bool = True) -> str:
    """
    create a alternating polymer string
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    match1 = re.match(pattern, smi1)
    match2 = re.match(pattern, smi2)

    chain = (match1.group(1) + match2.group(1)) * multi

    if crystal == True:
        new_smiles = f'[1*]{chain}[2*]'
        return new_smiles
    
    else:
        new_smiles = f'C{chain}C'
        return new_smiles


def block_polymer(smi1: str, num1: int, smi2: str, num2: int, multi: int, crystal: bool = True) -> str:
    """
    create block polymer string
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    match1 = re.match(pattern, smi1)
    match2 = re.match(pattern, smi2)

    chain = (match1.group(1) * num1 + match2.group(1) * num2) * multi

    if crystal == True:
        new_smiles = f'[1*]{chain}[2*]'
        return new_smiles
    
    else:
        new_smiles = f'C{chain}C'
        return new_smiles


def random_polymer(smiles: list, numbers: list, random_seed: int = 42, crystal: bool = True) -> str:
    """
    create random polymer string
    """
    if len(numbers) != len(smiles):
        raise ValueError("Smiles list and number list should have the same length.")

    pattern = r'\[1\*\](.*?)\[2\*\]'
    matches = []
    for smi in smiles:
        match = re.match(pattern, smi)
        matches.append(match.group(1))

    monomer_pool = []
    for monomer, count in zip(matches, numbers):
        monomer_pool.extend([monomer] * count)
    np.random.seed(random_seed)
    np.random.shuffle(monomer_pool)

    chain = "".join(monomer_pool)

    if crystal == True:
        new_smiles = f'[1*]{chain}[2*]'
        return new_smiles
    
    else:
        new_smiles = f'C{chain}C'
        return new_smiles