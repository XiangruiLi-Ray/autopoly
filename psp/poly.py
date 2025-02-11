from rdkit.Chem import AllChem as Chem
import re

def homo_polymer(smi, multi):
    """
    create homopolymer polymer sting
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    match = re.match(pattern, smi)
    
    chain = match.group(1)
    new_chain = chain * multi
    new_smiles = f'[1*]{new_chain}[2*]'

    return new_smiles


def alternating_polymer(smi1, smi2, multi):
    """
    create a alternating polymer string
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    match1 = re.match(pattern, smi1)
    match2 = re.match(pattern, smi2)

    chain = (match1.group(1) + match2.group(1)) * multi
    new_smiles = f'[1*]{chain}[2*]'

    return new_smiles


def block_polymer(smi1, num1, smi2, num2, multi):
    """
    create block polymer string
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    match1 = re.match(pattern, smi1)
    match2 = re.match(pattern, smi2)

    chain = (match1.group(1) * num1 + match2.group(1) * num2) * multi
    new_smiles = f'[1*]{chain}[2*]'

    return new_smiles


def random_polymer(smi1, num1, smi2, num2):
    """
    create random polymer string
    """
    pattern = r'\[1\*\](.*?)\[2\*\]'
    return