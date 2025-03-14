#generating homopolymer smiles
autopoly smiles homo --smi '[1*]CC[2*]' --multi 10 --crystal
autopoly smiles homo --smi '[1*]CC[2*]' --multi 10 --no-crystal

#generating alternating polymer smiles
autopoly smiles alter --smi1 '[1*]CC[2*]' --smi2 '[1*]COC[2*]' --multi 5 --crystal 
autopoly smiles alter --smi1 '[1*]CC[2*]' --smi2 '[1*]COC[2*]' --multi 5 --no-crystal 

#generating block polymer smiles
autopoly smiles block --smi1 '[1*]CC[2*]' --num1 5 --smi2 '[1*]COC[2*]' --num2 5 --multi 2 --crystal
autopoly smiles block --smi1 '[1*]CC[2*]' --num1 5 --smi2 '[1*]COC[2*]' --num2 5 --multi 2 --no-crystal

#generating random smiles
autopoly smiles rand --smis '[1*]CC[2*]','[1*]COC[2*]' --nums 5,5 --crystal
autopoly smiles rand --smis '[1*]CC[2*]','[1*]COC[2*]' --nums 5,5 --no-crystal
