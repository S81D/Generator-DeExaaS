# AR23_20x with MARLEY starting from INCL++'s remnant spin

**Temporary name** (work in progress on branch `incl-pr596-marley-jpi`), like AR23_20x: y marks INCL++
with MARLEY de-excitation that starts from the remnant spin INCL++ computes.

AR23_20y is AR23_20x (`config/AR23_20x/README.md`) with `genie::MarleyDeExcitation/INCLSpin` in place
of `genie::MarleyDeExcitation/Default`.

## What differs from AR23_20x

 - `EventGenerator.xml`: `genie::MarleyDeExcitation/INCLSpin` in place of
   `genie::MarleyDeExcitation/Default` in every thread (35 entries). Nothing else.
 - `CommonParam.xml`, `MECInteractionListGenerator.xml`, `ModelConfiguration.xml` and
   `TuneGeneratorList.xml` are copies of AR23_20x's (that is, AR23_20k's), so the cross sections are
   those of AR23_20k. A spline file made for any of them has to carry the AR23_20y name in its
   `<genie_tune name="...">` line before this tune accepts it.

With the same seed, AR23_20x and AR23_20y give the same events up to the de-excitation: MARLEY has
its own random generator, seeded from the GENIE seed, and never draws from GENIE's.

## The de-excitation step

`config/MarleyDeExcitation.xml`, parameter set `INCLSpin`:

 - INCL++ gives only the size of the remnant's orbital angular momentum, |L| (in hbar).
 - |L| is read as MARLEY reads angular momentum: J(J+1) = |L|^2, then the nearest J allowed for the
   remnant's mass number (`SpinMapping` Quantum).
 - If MARLEY has no state of that J at or below E* (discrete levels, then its level density), J is
   lowered to the highest J it has (`SpinCeiling` Levels).
 - MARLEY decides the rest as it does by itself: the parity is drawn from its level density at
   (E*, J), and E* comes from the remnant's mass.
 - Each job writes `marley_spin_record.txt` in its working directory: one line per remnant with
   INCL++'s spin vector and E*, and the 2J and parity given to MARLEY. GHEP has no field for them.

The parameter sets `INCLSpinRounding`, `INCLSpinNoCeiling` and `INCLSpinRigidSphere` change one of
these choices each.

AR23_20y needs a MARLEY that reads the residue attributes "twoJ" and "parity" (S81D/marley ec196fc
or later); an older MARLEY ignores them, and the result is then AR23_20x.
