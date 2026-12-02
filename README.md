**CHEM 250 Final Project: Dihedral Rotation Energy Calculator**

Kyle Gilbert, Aerin Baker, Sohini Mandel


A simple calculator for dihedral angles of any molecule.
All it needs is an xyz file, the atom indexes to rotate about, the desired rotation parameters, and a calculator.
Generates a CSV of angles and energies and a graph of these energies.

main.ipynb is the entrypoint for the program where all the necessary parameters are specified, and will generate the necessary data.

**Installing: Base Python Environment**
- Python >= 3.15
- Matplotlib
- Pandas >= 3.1.1
- Numpy
- PySCF >= 2.15.1
- fairchem-core >= 2.26(optional)

**Installing: UV**
Clone the repository to the desired location:

<code>git clone https://github.com/ArchonX64/final250_dihedral</code>

Make sure that you have the uv python tool installed, and in the base directory run
<code>uv sync</code>
to install the neccesary packages.

Then, just alter and run main.ipynb in your chosen Jupyter notebook editor.
