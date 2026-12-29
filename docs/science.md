# From SMILES to properties

## What are molecular features?

A **molecular feature**, also called a descriptor, is a number that describes part of a molecule's structure. Some descriptors answer simple questions. How many atoms are in a ring? How many carbon atoms are bonded to an oxygen atom?

Consider **ethanol** and **dimethyl ether**. Both have the molecular formula C₂H₆O. The difference is where the oxygen sits. In ethanol it bonds to one carbon and one hydrogen. In dimethyl ether it connects two carbons.

| Feature calculated by molqm | Ethanol (`CCO`) | Dimethyl ether (`COC`) |
| --- | ---: | ---: |
| Carbon neighbors per oxygen | 1 | 2 |
| Hydrogens attached per oxygen | 1 | 0 |
| Fraction of oxygen atoms in a hydroxyl group | 1 | 0 |
| Fraction of oxygen atoms in an ether group | 0 | 1 |

These values let a model distinguish structures that share a molecular formula. They are **inputs** to the models. The energies, dipole moment and charges below are the **outputs**.

### How molqm turns a structure into numbers

molqm uses [molfp](https://pypi.org/project/molfp/) to represent a molecule as a graph. Atoms form the nodes and bonds connect them. The `graph_standard_enriched` representation describes each atom and bond, then summarizes those values across the molecule.

| Feature family | What it captures |
| --- | --- |
| Atom properties | Element, number of connections, formal charge, attached hydrogens, hybridization, aromaticity and ring membership |
| Local environments | Morgan fingerprint bits describing an atom and its surroundings up to one or two bonds away. Different environments can map to the same bit. |
| Functional groups | Whether an atom belongs to one of 20 recognized patterns, including hydroxyl, carbonyl, amide and ether groups |
| Neighbor counts | Nearby atom types, aromatic and ring neighbors, and counts of single and double bonds |
| Bond properties | Bond type, conjugation, ring membership and stereochemistry |
| Graph topology | Whole-molecule characteristics such as atom count, graph density and the fraction of atoms in rings |

Molecules vary in size, so molqm converts these measurements into a fixed-length row. For example, it averages the number of carbon neighbors across all oxygen atoms to produce the first row of the comparison above. If a molecule has no oxygen atoms, the oxygen-specific averages are recorded as zero.

The representation combines 12 summaries of 432 atom features, four summaries of 12 bond features and 10 graph descriptors. That gives **5,242 raw descriptors** per molecule. The models use the **4,279 columns** retained after removing features that were constant in the training pool.

## Which properties does molqm predict?

Electrons occupy molecular orbitals. Two orbitals of particular interest are the highest-energy occupied orbital (HOMO) and the lowest-energy unoccupied orbital (LUMO). Their energy difference is called the HOMO–LUMO gap. The remaining predictions describe relative energy and how electric charge is distributed across the molecule.

| Property key | Meaning | Unit |
| --- | --- | --- |
| `homo_ev` | Energy of the highest occupied molecular orbital | eV |
| `lumo_ev` | Energy of the lowest unoccupied molecular orbital | eV |
| `gap_ev` | Independently predicted HOMO–LUMO energy gap | eV |
| `rel_energy_ev` | Total electronic energy after subtracting element-specific atomic reference energies | eV |
| `dipole_debye` | Magnitude of the molecular dipole moment, a measure of charge separation | Debye |
| `min_mulliken` | Lowest estimated Mulliken partial charge among the atoms | Elementary charge (e) |
| `max_mulliken` | Highest estimated Mulliken partial charge among the atoms | Elementary charge (e) |

Pass any combination of these keys to `properties`, or omit it to predict all seven. Each property has its own model, so `gap_ev` may differ from `lumo_ev - homo_ev`. Request all three with `assess()` to see the difference in `gap_discrepancy_ev`.

## Data source

Derived from Maho Nakata and Toshiyuki Maeda, [PubChemQC B3LYP/6-31G*//PM6](https://doi.org/10.1021/acs.jcim.3c00899) (2023), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include filtering, feature calculation, energy referencing, model fitting and fingerprint indexing. No endorsement is implied.
