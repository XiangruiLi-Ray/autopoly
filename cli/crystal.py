import json
import click
import uuid
import os
from psp.create import crystal_sim
from psp.render import write_input_file

@click.command("crystal")
@click.argument("smiles")
@click.option("-o", "--output", default=None, help="Output directory")
@click.option("--ycell", default=3, help="Number of cells in y direction")
@click.option("--zcell", default=3, help="Number of cells in z direction")
@click.option("--temperature", default=300, help="Simulation temperature in K")
@click.option("--pressure", default=1.0, help="Simulation pressure in atm")
@click.option("--box_size", default=None, help="Size of the simulation box (optional)")
@click.option("--seed", default=12345, help="Random seed for the simulation")
@click.option("--equi_steps", default=50000, help="Number of equilibration steps")
@click.option("--prod_steps", default=100000, help="Number of production steps")
@click.option("--dump_freq", default=None, help="Number of production steps")

def crystal_simulation(smiles, ycell, zcell, output, temperature, pressure, seed, equi_steps, prod_steps, dump_freq):
    """Run a crystalline phase simulation for the given SMILES string."""
    sim_id = str(uuid.uuid4())

    if output is not None:
        sim_dir = output
    else: 
        sim_dir = os.path.join(os.getcwd(), sim_id)
    os.makedirs(sim_dir, exist_ok=True)

    # Change to the simulation directory
    os.chdir(sim_dir)

    # Generate LAMMPS data file and header
    crystal_sim(smiles, 
                cell = (ycell,zcell), 
                dist_min=3, dist_max=4, trans_step=0.1, rot_step=10, max_iter=100
                )

    # Prepare parameters for the main input file
    params = {
        "id": sim_id,
        "smiles": smiles,
        "ycell": ycell,
        "zcell": zcell,
        "temperature": temperature,
        "pressure": pressure,
        "seed": seed,
        "equi_steps": equi_steps,
        "prod_steps": prod_steps,
        "dump_freq": dump_freq,
        "phase": "amorphous",
    }

    # Render and write the main input file
    write_input_file(params, "crystal.in")

    with open("job.json", "w") as f:
        json.dump(params, f)

    click.echo(f"Liquid phase simulation files created in directory: {sim_dir}")