import json
import click
import os
from autopoly.create import random_crystal_sim, create_lammps_files
from autopoly.render import write_input_file
from autopoly.poly import random_polymer
from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey

# variables to create system
@click.command("randcrystal")
@click.option('--smis',  help='comma seperated smiles string of monomers')
@click.option('--nums',  help='Comma seperated number for monomers')
@click.option("-o", "--output", default=None, help="Output directory")
@click.option("--ycell", default=3, help="Number of cells in y direction")
@click.option("--zcell", default=3, help="Number of cells in z direction")
@click.option("--dist_min", default=3, help="Minimum spacing for polymers")
@click.option("--dist_max", default=4, help="Maximum spacing for polymers")

# variables to create simulation files
@click.option("--temperature", default=300, help="Simulation temperature in K")
@click.option("--pressure", default=1.0, help="Simulation pressure in atm")
@click.option("--seed", default=12345, help="Random seed for the simulation")
@click.option("--equi_steps", default=50000, help="Number of equilibration steps")
@click.option("--prod_steps", default=100000, help="Number of production steps")
@click.option("--dump_freq", default=1000, help="Dump frequency")

def crystal_simulation(smis, nums, output, ycell, zcell, dist_min, dist_max, sep_charge, temperature, pressure, seed, equi_steps, prod_steps, dump_freq):
    """Run a crystalline phase simulation for the given SMILES string."""
    smiles = random_polymer(smis, nums, random_seed=seed)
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
    inter = random_crystal_sim(smis, nums, 
                cell = (ycell,zcell), 
                dist_min=dist_min, dist_max=dist_max, trans_step=0.1, rot_step=10, max_iter=100,
                random_seed=seed,
                sep_charge=sep_charge
                )
    
    create_lammps_files(inter)

    # Prepare parameters for the main input file
    params = {
        "id": sim_id,
        "smiles": smiles,
        "ycell": ycell,
        "zcell": zcell,
        "dist_min": dist_min,
        "dist_max": dist_max,
        "sep_charge": sep_charge,
        "phase": "crystal",
        "temperature": temperature,
        "pressure": pressure,
        "seed": seed,
        "equi_steps": equi_steps,
        "prod_steps": prod_steps,
        "dump_freq": dump_freq,
    }

    # Render and write the main input file
    write_input_file(params, "crystal.in")

    with open("job.json", "w") as f:
        json.dump(params, f)

    click.echo(f"Random crystal phase simulation files created in directory: {sim_dir}")