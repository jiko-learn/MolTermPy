# MolTermPy

A Python tool for identifying and modifying terminal atoms in molecular structures. This tool processes XYZ coordinate files to find atoms with exactly one neighbor (terminal atoms), adjusts their positions to target bond lengths, and replaces them with specified atomic symbols.

## Features

- **Terminal Atom Detection**: Automatically identifies atoms with exactly one neighbor within a specified distance range
- **Position Adjustment**: Scales terminal atom positions to achieve target bond lengths
- **Symbol Replacement**: Changes terminal atom symbols (e.g., Si→F, O→F) for further processing
- **Structure Reordering**: Reorganizes atoms to place terminal atoms at the end of the coordinate list
- **XYZ File I/O**: Reads and writes standard XYZ format files

## Requirements

- Python 3.8+
- ASE (Atomic Simulation Environment) 3.26.0+
- NumPy 2.0+

## Installation

1. Clone or download this repository
2. Create a virtual environment (recommended):
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate  # On Windows: .venv\Scripts\activate
   ```
3. Install dependencies:
   ```bash
   pip install ase numpy
   ```

## Usage

### Basic Usage

1. Place your input XYZ file in the project directory (default: `TempStart.xyz`)
2. Run the script:
   ```bash
   python FindTerminal.py
   ```
3. The output file will be generated as `reordered_terminated_mol.xyz`

### Input File Format

The input file should be in standard XYZ format:
```
<number_of_atoms>
<comment_line>
<symbol> <x> <y> <z>
...
```

Example (`TempStart.xyz`):
```
9
TestCluster
Si  -3.52125495  -1.12445899   2.50521600
Si  -4.05008740   0.40064361  -1.29230497
O   -1.52405695  -0.00437699   1.43482900
...
```

### Configuration

You can modify the following parameters in `FindTerminal.py`:

#### File Paths
```python
file_name = './TempStart.xyz'           # Input file
output_file_path = './reordered_terminated_mol.xyz'  # Output file
```

#### Detection Parameters
```python
cutoff = 2.1        # Maximum neighbor distance (Å)
lower_bound = 1.4   # Minimum neighbor distance (Å)
```

#### Target Bond Lengths
```python
target_distances = {
    'Si': 0.95,  # Target Si-F bond length (Å)
    'O': 1.5     # Target O-F bond length (Å)
}
```

#### Terminal Atom Symbol
```python
modified_symbols[atom_idx] = "F"  # Change to desired symbol (H, F, X, etc.)
```

## How It Works

1. **Read Structure**: Parses the input XYZ file to extract atomic symbols and coordinates
2. **Find Terminal Atoms**: Uses ASE's neighbor list to identify atoms with exactly one neighbor within the distance range [1.4, 2.1] Å
3. **Adjust Positions**: Scales the position vectors of terminal atoms to achieve target bond lengths based on their element type
4. **Replace Symbols**: Changes terminal atom symbols to 'F' (Fluorine) for identification
5. **Reorder Structure**: Moves all terminal atoms to the end of the atom list (inner atoms first, terminal atoms last)
6. **Export**: Writes the modified structure to a new XYZ file

## Example Output

```
Found 4 terminal atoms: [1, 6, 7, 8]
Adjusting terminal atom positions:
  Atom 1 (Si→F): 1.8300Å → 0.9500Å
  Atom 6 (O→F): 1.8300Å → 1.5000Å
  Atom 7 (O→F): 1.8300Å → 1.5000Å
  Atom 8 (O→F): 1.8300Å → 1.5000Å

Reordered structure: 5 inner + 4 terminal atoms
Structure exported to ./reordered_terminated_mol.xyz
```

## Functions

### `read_xyz_file(file_path)`
Reads atomic symbols and coordinates from an XYZ file.

**Returns**: `(symbols, coords)` - list of atomic symbols and numpy array of coordinates

### `find_terminal_atoms(atoms, cutoff=2.1, lower_bound=1.4)`
Identifies terminal atoms (atoms with exactly one neighbor).

**Returns**: `(terminal_atoms, i, j, d)` - list of terminal atom indices and neighbor list arrays

### `adjust_terminal_positions(coords, symbols, terminal_atoms_indices, i, j, d, target_distances)`
Adjusts positions of terminal atoms and changes their symbols.

**Returns**: `(modified_coords, modified_symbols)` - modified coordinates and symbols

### `reorder_atoms_terminal_last(coords, symbols, terminal_indices)`
Reorders atoms to place terminal atoms at the end.

**Returns**: `(reordered_coords, reordered_symbols)` - reordered coordinates and symbols

### `write_xyz_file(atoms, output_path, comment)`
Writes an ASE Atoms object to an XYZ file.

## Use Cases

- **Surface Termination**: Terminate dangling bonds on molecular clusters or surface models
- **Fluorination Studies**: Replace terminal atoms with fluorine for computational studies
- **Structure Preparation**: Prepare molecular structures for quantum chemistry calculations
- **Bond Length Standardization**: Normalize terminal bond lengths to specific values

## Customization Tips

### Change Terminal Atom Symbol
To use a different element for terminal atoms, modify line 95:
```python
modified_symbols[atom_idx] = "H"  # For hydrogen termination
modified_symbols[atom_idx] = "X"  # For dummy atoms
```

**Note**: Use only valid ASE atomic symbols (H, C, N, O, F, Si, X, etc.)

### Add More Element Types
Extend the `target_distances` dictionary:
```python
target_distances = {
    'Si': 0.95,
    'O': 1.5,
    'C': 1.1,   # Add carbon
    'N': 1.0    # Add nitrogen
}
```

### Adjust Detection Range
Modify the cutoff parameters in the `find_terminal_atoms()` call:
```python
terminal_atoms_indices, i, j, d = find_terminal_atoms(
    atoms, 
    cutoff=3.0,      # Increase for longer bonds
    lower_bound=1.0  # Decrease for shorter bonds
)
```

## Troubleshooting

### "ModuleNotFoundError: No module named 'ase'"
Install ASE: `pip install ase numpy`

### "FileNotFoundError: [Errno 2] No such file or directory: './TempStart.xyz'"
Ensure your input XYZ file exists in the project directory or update the `file_name` variable.

### "Invalid atomic symbol 'D'"
ASE doesn't recognize 'D' as a valid symbol. Use 'H' for hydrogen or 'X' for dummy atoms.

### No terminal atoms found
- Check your cutoff and lower_bound parameters
- Verify your structure has atoms with only one neighbor
- Inspect the neighbor counts output

## License

This project is open source and available for academic and research purposes.

## Contributing

Contributions are welcome! Please feel free to submit issues or pull requests.

## Author

Created for molecular structure manipulation and computational chemistry workflows.
