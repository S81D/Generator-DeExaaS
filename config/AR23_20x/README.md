# AR23_20k with MARLEY de-excitation of the INCL++ remnant

**Temporary name** (work in progress on branch `incl-pr596-marley`): the final build gets a name of
its own. In GENIE's convention the last letter of the CMC names the FSI model (i hA2018, j hN2018,
k INCL++, l Geant4 Bertini, m hA2025); x marks INCL++ with MARLEY de-excitation here.

AR23_20x is AR23_20k (`config/AR23_20k/README.md`) with the nuclear remnant of the INCL++ cascade
de-excited by MARLEY (`genie::MarleyDeExcitation`) instead of the INCLXXDeEx codes
(`genie::NuclearDeExciter`, ABLA++ by default).

## What differs from AR23_20k

 - `EventGenerator.xml`: `genie::MarleyDeExcitation/Default` in place of
   `genie::NuclearDeExciter/Default` in every thread (35 entries). Nothing else.
 - `CommonParam.xml`, `MECInteractionListGenerator.xml`, `ModelConfiguration.xml` and
   `TuneGeneratorList.xml` are copies of AR23_20k's, so the cross sections are those of AR23_20k,
   that is of AR23_20i. A spline file made for either has to carry the AR23_20x name in its
   `<genie_tune name="...">` line before this tune accepts it.

## The de-excitation step

`config/MarleyDeExcitation.xml`. Every remnant goes to MARLEY, as in the DeExaaS interface: MARLEY
gets the remnant with its 4-momentum, takes E* from its invariant mass and samples its spin-parity
from its level density. Every particle of the decay tree is recorded: intermediate nuclei with
status `kIStIntermediateDeExNuclearRemnant` (21), final particles with `kIStStableFinalState`.
A MARLEY error makes GENIE generate the event again. Strange remnants (MARLEY has no hypernuclei)
are left as the cascade left them, outside the final state, with a warning.

MARLEY is seeded from the GENIE seed. It needs `MARLEY_SEARCH_PATH` to point to its `data/`.
