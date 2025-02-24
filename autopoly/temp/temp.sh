#!/bin/bash

smi = $(autopoly smiles homo --smi '[1*]CC[2*]' --multi 10 --crystal)

autoply crystal $(smi) --ycell 3 --zcell 3 --dist_min 3 --dist_max 4 --sep-charge --temperature 300 --pressure 1.0 --seed 42 --equi_steps 500000 --prod_steps 100000 --dump_freq 1000
