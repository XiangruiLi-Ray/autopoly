import json
import click
import uuid
import os
from autopoly.create import amorphous_sim, create_lammps_files
from autopoly.render import write_input_file
from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey

# variables to create system
@click.command("amorph")
@click.argument("smiles")
@click.option("-o", "--output", default=None, help="Output directory")
@click.option("--n_mols", default=10, help="Number of polymer strand in system")
@click.option("--box_size", default=None, help="Size of the simulation box")
@click.option("--sep_charge/--no-sep_charge", default=True, help='Whether or not to assign charge of molecules individually')

# variables to create simulation file
@click.option("--temperature", default=300, help="Simulation temperature in K")
@click.option("--pressure", default=1.0, help="Simulation pressure in atm")
@click.option("--seed", default=12345, help="Random seed for the simulation")
@click.option("--equi_steps", default=50000, help="Number of equilibration steps")
@click.option("--prod_steps", default=100000, help="Number of production steps")
@click.option("--dump_freq", default=1000, help="Dump frequency")

def amorphous_simulation(smiles, output, n_mols, box_size, sep_charge, temperature, pressure, seed, equi_steps, prod_steps, dump_freq):
    """Run a amorphous phase simulation for the given SMILES string."""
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
    inter = amorphous_sim(smiles, 
                n_mols=n_mols,
                box_size=box_size
                )
    
    create_lammps_files(inter)

    # Prepare parameters for the main input file
    params = {
        "id": sim_id,
        "smiles": smiles,
        "n_mols": n_mols,
        "box_size": box_size,
        "sep_charge": sep_charge,
        "phase": "amorphous",
        "temperature": temperature,
        "pressure": pressure,
        "seed": seed,
        "equi_steps": equi_steps,
        "prod_steps": prod_steps,
        "dump_freq": dump_freq,
    }

    # Render and write the main input file
    write_input_file(params, "amorphous.in")

    with open("job.json", "w") as f:
        json.dump(params, f)

    click.echo(f"Amorphous phase simulation files created in directory: {sim_dir}")