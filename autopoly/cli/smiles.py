import json
import click
import uuid
import os
from autopoly.poly import *


@click.group()

def smiles():
    """CLI for generatin smiles string of various polymer types"""
    pass


@smiles.command('homo')
@click.option('--smi', help='Monomer smiles (in format like [1*]CC[2*])')
@click.option('--multi', default=20, help='number of mutiplied monomers')
@click.option('--crystal/--no-crystal', default=True, help='whether to create the cell in crystal structure')
def homopolymer(smi, multi, crystal): 
    polysmi = homo_polymer(smi, multi, crystal)
    click.echo(polysmi)


@smiles.command('alter')
@click.option('--smi1', help='Monomer1 smiles (in format like [1*]CC[2*])')
@click.option('--smi2', help='Monomer2 smiles (in format like [1*]COC[2*])')
@click.option('--multi', default=10, help='number of mutiplied monomers')
@click.option('--crystal/--no-crystal', default=True, help='whether to create the cell in crystal structure')
def alterpolymer(smi1, smi2, multi, crystal):
    polysmi = alternating_polymer(smi1, smi2, multi, crystal)
    click.echo(polysmi)


@smiles.command('block')
@click.option('--smi1', help='Monomer1 smiles (in format like [1*]CC[2*])')
@click.option('--num1', default=5, help='Number of monomer1')
@click.option('--smi2', help='Monomer2 smiles (in format like [1*]COC[2*])')
@click.option('--num2', default=5, help='Number of monomer2')
@click.option('--multi', default=2, help='number of mutiplied monomers')
@click.option('--crystal/--no-crystal', default=True, help='whether to create the cell in crystal structure')
def blockpolymer(smi1, num1, smi2, num2, multi, crystal):
    polysmi = block_polymer(smi1, num1, smi2, num2, multi, crystal)
    click.echo(polysmi)


@smiles.command('rand')
@click.option('--smis',  help='comma seperated smiles string of monomers')
@click.option('--nums',  help='Comma seperated number for monomers')
@click.option('--crystal/--no-crystal', default=True, help='whether to create the cell in crystal structure')
def randompolymer(smis, nums, crystal):

    smis_list = [smi.strip() for smi in smis.split(',')]
    nums_list = [int(num.strip()) for num in nums.split(',')]
    polysmi = random_polymer(smis_list, nums_list, crystal)
    click.echo(polysmi)

if __name__ == '__main__':
    smiles()