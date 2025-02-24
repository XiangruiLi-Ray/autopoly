import click
from autopoly.cli.smiles import smiles
from autopoly.cli.amorph import amorphous_simulation
from autopoly.cli.crystal import crystal_simulation
from autopoly.cli.gas import gas_simulation

class AutopolyGroup(click.Group):
    pass

@click.command(cls=AutopolyGroup)

def autopoly():
    """Command line interface for autopoly"""

autopoly.add_command(smiles)
autopoly.add_command(gas_simulation)
autopoly.add_command(amorphous_simulation)
autopoly.add_command(crystal_simulation)

if __name__ == "__main__":
    autopoly()