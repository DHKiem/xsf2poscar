#!/usr/bin/env python3

import sys
from collections import Counter
import numpy as np

def atomic_symbol(Z):
    periodic_table = {
        1:"H", 2:"He", 3:"Li", 4:"Be", 5:"B", 6:"C", 7:"N", 8:"O", 9:"F", 10:"Ne",
        11:"Na", 12:"Mg", 13:"Al", 14:"Si", 15:"P", 16:"S", 17:"Cl", 18:"Ar",
        19:"K", 20:"Ca", 21:"Sc", 22:"Ti", 23:"V", 24:"Cr", 25:"Mn", 26:"Fe",
        27:"Co", 28:"Ni", 29:"Cu", 30:"Zn", 31:"Ga", 32:"Ge", 33:"As", 34:"Se",
        35:"Br", 36:"Kr", 37:"Rb", 38:"Sr", 39:"Y", 40:"Zr", 41:"Nb", 42:"Mo",
        43:"Tc", 44:"Ru", 45:"Rh", 46:"Pd", 47:"Ag", 48:"Cd", 49:"In", 50:"Sn",
        51:"Sb", 52:"Te", 53:"I", 54:"Xe", 55:"Cs", 56:"Ba", 57:"La", 58:"Ce",
        59:"Pr", 60:"Nd", 61:"Pm", 62:"Sm", 63:"Eu", 64:"Gd", 65:"Tb", 66:"Dy",
        67:"Ho", 68:"Er", 69:"Tm", 70:"Yb", 71:"Lu", 72:"Hf", 73:"Ta", 74:"W",
        75:"Re", 76:"Os", 77:"Ir", 78:"Pt", 79:"Au", 80:"Hg", 81:"Tl", 82:"Pb",
        83:"Bi", 84:"Po", 85:"At", 86:"Rn", 87:"Fr", 88:"Ra", 89:"Ac", 90:"Th",
        91:"Pa", 92:"U", 93:"Np", 94:"Pu", 95:"Am", 96:"Cm", 97:"Bk", 98:"Cf",
        99:"Es", 100:"Fm", 101:"Md", 102:"No", 103:"Lr", 104:"Rf", 105:"Db",
        106:"Sg", 107:"Bh", 108:"Hs", 109:"Mt", 110:"Ds", 111:"Rg", 112:"Cn",
        113:"Nh", 114:"Fl", 115:"Mc", 116:"Lv", 117:"Ts", 118:"Og"
    }
    return periodic_table.get(Z, None)

def from_cart_to_frac(lattice_vectors, cartesian_coords):
    
    L = np.array(lattice_vectors).T
    L_inv = np.linalg.inv(L)
    frac_coords = np.dot(L_inv, np.array(cartesian_coords).T).T
    frac_coords = frac_coords - np.floor(frac_coords)
    return frac_coords.tolist()


if len(sys.argv) != 2:
    print("Usage: python xsf2poscar.py <input_xsf_file>")
    sys.exit(1)


filename = sys.argv[1]
with open(filename, 'r') as f:
    lines = f.readlines()  
    lattice_vectors = [list(map(float, lines[i].strip().split())) for i in range(7, 10)]
    N_atom = int(lines[11].strip())
    atom_label = [lines[i].strip().split()[0] for i in range(12, 12 + N_atom)]
    atom_position = [list(map(float, lines[i].strip().split()[1:4])) for i in range(12, 12 + N_atom)]

print("lattice_vectors:", lattice_vectors)    
print("N_atom:", N_atom)

sorted_indices = sorted(range(N_atom), key=lambda k: atom_label[k])
atom_label = [atom_label[i] for i in sorted_indices]
atom_position = [atom_position[i] for i in sorted_indices]

counts = Counter(atom_label)
num_species = len(counts)
count_array = [counts[k] for k in sorted(counts.keys())]

symbols = [atomic_symbol(Z) for Z in sorted(map(int, counts.keys()))]
print("Types of atoms: ", num_species)     
print(sorted(counts.keys()))
print("Atom types: ",  symbols)
print("Each number of atoms: ", count_array)   

atom_position_frac = from_cart_to_frac(lattice_vectors, atom_position)


with open('converted.vasp', 'w') as f:
    f.write("Converted\n")
    f.write("1.0\n")
    for vec in lattice_vectors:
        f.write("  {:.16f}  {:.16f}  {:.16f}\n".format(vec[0], vec[1], vec[2]))
    f.write("  " + "  ".join(map(str, symbols)) + "\n")
    f.write("  " + "  ".join(map(str, count_array)) + "\n")
    f.write("Direct\n")
    for pos in atom_position_frac:
        f.write("  {:.16f}  {:.16f}  {:.16f}\n".format(pos[0], pos[1], pos[2]))

print("Conversion completed. Output written to 'converted.vasp'")