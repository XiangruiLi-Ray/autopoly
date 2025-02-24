import json
import click
import uuid
import os
from autopoly.create import gas_sim, create_lammps_files
from autopoly.render import write_input_file
from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey

# variables to create system
@click.command("gas")
@click.argument("smiles")
@click.option("-o", "--output", default=None, help="Output directory")
@click.option("--box_size", default=None, help="Size of the simulation box")

# variables to create simulation files
@click.option("--temperature", default=300, help="Simulation temperature in K")
@click.option("--pressure", default=1.0, help="Simulation pressure in atm")
@click.option("--seed", default=12345, help="Random seed for the simulation")
@click.option("--equi_steps", default=50000, help="Number of equilibration steps")
@click.option("--prod_steps", default=100000, help="Number of production steps")
@click.option("--dump_freq", default=1000, help="Dump frequency")

def gas_simulation(smiles, output, box_size, temperature, pressure, seed, equi_steps, prod_steps, dump_freq):
    """Run a crystalline phase simulation for the given SMILES string."""
    mol = Chem.MolFromSmiles(smiles)
    sim_id = str(MolToInchiKey(mol))

    if output is not None:
        sim_dir = output
    else: 
        sim_dir = os.path.join(os.getcwd(), sim_id)
    os.makedirs(sim_dir, exist_ok=True)

    # Change to the simulation directory
    os.chdir(sim_dir)

    # Generate LAMMPS data file and header
    inter = gas_sim(smiles, 
            box_size=box_size
            )
    
    create_lammps_files(inter)

    # Prepare parameters for the main input file
    params = {
        "id": sim_id,
        "smiles": smiles,
        "box_szie": box_size,
        "phase": "gas",
        "temperature": temperature,
        "pressure": pressure,
        "seed": seed,
        "equi_steps": equi_steps,
        "prod_steps": prod_steps,
        "dump_freq": dump_freq,
    }

    # Render and write the main input file
    write_input_file(params, "gas.in")

    with open("job.json", "w") as f:
        json.dump(params, f)

    click.echo(f"Gas phase simulation files created in directory: {sim_dir}")