# Protein Studio

An interactive protein structure workbench that runs entirely in the browser.
Load a structure, turn it with your fingers, tap residues to read their
environment, substitute an amino acid and see the side chain rebuilt, inspect
chain interfaces, and measure whether a protease can reach a linker or cleavage
site. Turkish and English.

## What it does

- **Structure** — loads from AlphaFold DB by UniProt accession, from RCSB PDB by
  entry code, or from a file you choose or paste. Colouring by chain, by
  pLDDT/B-factor, by hydrophobicity or by secondary structure.
- **Residue** — class, volume, hydropathy, solvent accessibility with the
  buried/exposed call, secondary structure, chi angles and the neighbours within
  4.5 angstrom.
- **Mutation** — the side chain is rebuilt from ideal internal coordinates and
  the least-clashing rotamer is chosen; you get the volume, hydropathy and charge
  change, the clashes it creates and its effect on a chain interface.
- **Interface** — residues of each chain within 5 angstrom of another chain.
- **Linker** — accessibility of a chosen stretch measured with three probe radii,
  plus free volume and loop fraction, for judging whether a protease can engage a
  cleavage site.
- **Glossary** — the terms in the panels carry a short plain-language note with
  reference values.

## How the numbers are made

Solvent accessibility is Shrake–Rupley with a 92-point sphere; relative values
divide by the Tien et al. 2013 maxima. Residue volumes are from Zamyatnin 1972
and hydropathy from Kyte–Doolittle 1982.

Side-chain geometry was not taken from a textbook: the bond lengths, angles and
torsion offsets were measured from 1151 residues across six experimental PDB
structures. Rebuilding residues with their own measured chi angles reproduces
the original coordinates to 0.18 angstrom on average (0.13 median), and
clash-based rotamer selection recovers the true chi1 in 67% of 915 test cases,
which is the same class of result as the PyMOL mutagenesis wizard.

It does not predict folding, compute ddG, or perform docking.

## Running it

Open `index.html` in a browser, or serve the folder over HTTP. There is nothing
to build and no dependencies to install; 3Dmol.js is loaded from a CDN.

## Credits

Structures from [AlphaFold DB](https://alphafold.ebi.ac.uk/) (EMBL-EBI and
DeepMind) and the [RCSB PDB](https://www.rcsb.org/). 3D rendering by
[3Dmol.js](https://3dmol.csb.pitt.edu/).
