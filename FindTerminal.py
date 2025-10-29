# -*- coding: utf-8 -*-
"""
Molecular structure terminal atom finder and modifier.
Processes XYZ files to identify terminal atoms and adjust their positions.
"""

from ase import Atoms
from ase.neighborlist import neighbor_list
import numpy as np

def read_xyz_file(file_path):
    """
    Reads atomic symbols and coordinates from an XYZ file.
    
    Args:
        file_path (str): Path to the XYZ coordinate file.
    
    Returns:
        tuple: (symbols, coords) - list of atomic symbols and numpy array of coordinates.
    """
    with open(file_path, 'r') as f:
        next(f)  # Skip atom count
        next(f)  # Skip comment line
        data = [line.split() for line in f if line.strip()]
    
    symbols = [parts[0] for parts in data]
    coords = np.array([[float(parts[1]), float(parts[2]), float(parts[3])] for parts in data])
    return symbols, coords

def find_terminal_atoms(atoms, cutoff=2.1, lower_bound=1.4):
    """
    Identifies terminal atoms (atoms with exactly one neighbor).
    
    Args:
        atoms: ASE Atoms object
        cutoff: Maximum distance for neighbor detection
        lower_bound: Minimum distance for valid neighbors
    
    Returns:
        list: Indices of terminal atoms
    """
    i, j, d = neighbor_list('ijd', atoms, cutoff)
    neighbor_counts = np.bincount(i, minlength=len(atoms))
    
    # Vectorized approach: find atoms with exactly 1 neighbor in valid distance range
    terminal_atoms = []
    for atom_idx in np.where(neighbor_counts == 1)[0]:
        neighbor_idx = np.where(i == atom_idx)[0][0]
        if lower_bound <= d[neighbor_idx] <= cutoff:
            terminal_atoms.append(atom_idx)
    
    return terminal_atoms, i, j, d


# Main processing
file_name = './TempStart.xyz'
symbols, coords = read_xyz_file(file_name)
atoms = Atoms(symbols=symbols, positions=coords)

terminal_atoms_indices, i, j, d = find_terminal_atoms(atoms)
print(f"Found {len(terminal_atoms_indices)} terminal atoms: {terminal_atoms_indices}")

def adjust_terminal_positions(coords, symbols, terminal_atoms_indices, i, j, d, 
                             target_distances={'Si': 0.95, 'O': 1.5}):
    """
    Adjusts positions of terminal atoms and changes their symbols to 'X'.
    
    Args:
        coords: Original coordinates
        symbols: Original symbols
        terminal_atoms_indices: List of terminal atom indices
        i, j, d: Neighbor list arrays
        target_distances: Dictionary mapping element symbols to target distances
    
    Returns:
        tuple: (modified_coords, modified_symbols)
    """
    modified_coords = coords.copy()
    modified_symbols = symbols.copy()
    
    print("Adjusting terminal atom positions:")
    for atom_idx in terminal_atoms_indices:
        neighbor_idx = np.where(i == atom_idx)[0][0]
        neighbor_atom_idx = j[neighbor_idx]
        current_distance = d[neighbor_idx]
        
        terminal_symbol = symbols[atom_idx]
        target_distance = target_distances.get(terminal_symbol)
        
        if target_distance and current_distance > 1e-6:
            # Scale position vector
            connection_vector = modified_coords[atom_idx] - modified_coords[neighbor_atom_idx]
            scaling_factor = target_distance / current_distance
            modified_coords[atom_idx] = modified_coords[neighbor_atom_idx] + connection_vector * scaling_factor
            modified_symbols[atom_idx] = "F"
            
            print(f"  Atom {atom_idx} ({terminal_symbol}→F): {current_distance:.4f}Å → {target_distance:.4f}Å")
    
    return modified_coords, modified_symbols


modified_coords, modified_symbols = adjust_terminal_positions(
    coords, symbols, terminal_atoms_indices, i, j, d
)
atoms_modified = Atoms(symbols=modified_symbols, positions=modified_coords)

def reorder_atoms_terminal_last(coords, symbols, terminal_indices):
    """
    Reorders atoms to place terminal atoms at the end.
    
    Args:
        coords: Atomic coordinates
        symbols: Atomic symbols
        terminal_indices: Indices of terminal atoms
    
    Returns:
        tuple: (reordered_coords, reordered_symbols)
    """
    num_atoms = len(symbols)
    inner_indices = sorted(set(range(num_atoms)) - set(terminal_indices))
    terminal_indices_sorted = sorted(terminal_indices)
    reordered_indices = inner_indices + terminal_indices_sorted
    
    reordered_symbols = [symbols[i] for i in reordered_indices]
    reordered_coords = coords[reordered_indices]
    
    return reordered_coords, reordered_symbols


reordered_coords, reordered_symbols = reorder_atoms_terminal_last(
    modified_coords, modified_symbols, terminal_atoms_indices
)
atoms_reordered = Atoms(symbols=reordered_symbols, positions=reordered_coords)
print(f"\nReordered structure: {len(reordered_symbols) - len(terminal_atoms_indices)} inner + {len(terminal_atoms_indices)} terminal atoms")

def write_xyz_file(atoms, output_path, comment="Modified structure"):
    """
    Writes an ASE Atoms object to an XYZ file.
    
    Args:
        atoms: ASE Atoms object
        output_path: Output file path
        comment: Comment line for XYZ file
    """
    symbols = atoms.get_chemical_symbols()
    positions = atoms.get_positions()
    
    with open(output_path, 'w') as f:
        f.write(f"{len(atoms)}\n{comment}\n")
        for symbol, pos in zip(symbols, positions):
            f.write(f"{symbol} {pos[0]:.6f} {pos[1]:.6f} {pos[2]:.6f}\n")
    
    print(f"Structure exported to {output_path}")


output_file_path = './reordered_terminated_mol.xyz'
write_xyz_file(
    atoms_reordered, 
    output_file_path,
    "Reordered structure (inner atoms first, terminal atoms last) with scaled terminal positions"
)
