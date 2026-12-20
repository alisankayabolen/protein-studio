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

A fusion is scored at the peptide bond the linker is spliced into, not at a
side chain, because the chain continues through the backbone. The threshold for
that term was measured as well: across 403 junctions of adenylate kinase and
HIV protease, water-probe accessibility of C(i), O(i), N(i+1) and CA(i+1)
tracks residue exposure at r = +0.60 and runs about 21 A^2 at exposed junctions
against 0 A^2 at buried ones (90th percentile 2.6 A^2), so 20 A^2 is taken as
fully open. A protein-sized probe on those same four atoms is useless here —
its median is 0 A^2 even where the residues are exposed — so the room term
still uses whole residues, where it was calibrated against relative SASA at
r = +0.89.

It does not predict folding, compute ddG, or perform docking.

## Binding

The binding tab measures what holds two chains together and what a mutation
does to it. Buried surface area is SASA(A alone) + SASA(B alone) - SASA(AB);
the same subtraction per residue ranks who is actually carrying the interface.
Salt bridges (4.0 A), polar contacts (3.5 A), hydrophobic contacts (4.5 A) and
clashes are counted only across the interface. Mutate, and it all recomputes
against the unmutated baseline.

Checked against the HIV-1 protease dimer in `demo/1hvr.pdb`: 4073 A^2 buried in
total, and the top contributors come out as Phe99, Leu97, Leu5 and Ile50 — the
four-stranded sheet the two chain termini weave together, plus the flap tip,
which is the dimerisation interface described in the literature. Mutating
Phe99 to alanine costs about 160 A^2 of buried area and three interface
residues while leaving the salt bridges intact, which is the expected signature
for a residue that contributes through hydrophobic burial rather than a
specific bond.

Contacts are keyed by chain and position, never by residue name, since the name
is exactly what a substitution changes.

This is not docking and not a ddG. Where only one chain is loaded there is
nothing to measure, and the tab says so, then shows the binding regions UniProt
annotates and can ask the RCSB search API whether any entry holds this protein
together with a named partner. For ApoE with LDLR or APOER2 the answer is that
no such structure exists, so the app offers the annotated receptor-binding
region (158-168 in UniProt numbering, 140-150 mature) rather than a number.

## Expression

The expression tab fetches, live from the browser, where a protein is found:
RNA by tissue, single-cell type and blood cell; protein by tissue from antibody
staining and mass spectrometry; subcellular location; cancer RNA and TCGA
survival associations; plasma concentration. Sources are the
[Human Protein Atlas](https://www.proteinatlas.org/) and
[Ensembl REST](https://rest.ensembl.org), named and linked under each panel.

Two honest limits are stated in the app rather than papered over. The Atlas
reports only the tissues a gene is enriched or enhanced in, so for a gene
expressed evenly everywhere those lists come back empty — which is the answer,
not a gap. And tissue-by-tissue mouse RNA is not fetched, because no free
source serves it to a browser directly; the mouse orthologue is resolved
through Ensembl and linked out to MGI and Bgee.

## Lessons

Six guided lessons, in Turkish and English, each a few steps worked on the
structure itself: reading a structure, reading one residue, a point mutation,
interfaces and ligands, choosing a fusion point, protease access to a cleavage
site, and how a mutation affects binding. Steps drive the app, and some hold Next shut until the reader
has done the thing, so a lesson is worked rather than watched.

## Running it

Open `index.html` in a browser, or serve the folder over HTTP. There is nothing
to build and no dependencies to install; 3Dmol.js is loaded from a CDN.

## Credits

Structures from [AlphaFold DB](https://alphafold.ebi.ac.uk/) (EMBL-EBI and
DeepMind) and the [RCSB PDB](https://www.rcsb.org/). 3D rendering by
[3Dmol.js](https://3dmol.csb.pitt.edu/).
