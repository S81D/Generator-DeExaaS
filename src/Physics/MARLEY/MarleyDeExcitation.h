#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_MARLEY_ENABLED__

//____________________________________________________________________________
/*!

\class    genie::MarleyDeExcitation

\brief    De-excites the nuclear remnant of the INCL++ cascade with MARLEY.

          Takes the place of genie::NuclearDeExciter, right after
          genie::HadronTransporter in an event generation thread. Every
          remnant goes to MARLEY: no other de-excitation code is used.

          As in the DeExaaS interface, MARLEY gets the remnant with its own
          4-momentum and the NuHepMC status of an undecayed residue. Its
          NucleusDecayer treats it as made by an external code: it takes
          E* = M - M_gs(MARLEY) from the invariant mass, samples J^pi from
          its level density and runs its Hauser-Feshbach and discrete
          gamma-ray cascade. GENIE PR #596 has no HepMC3 conversion of the
          event, so the HepMC3 event holds the remnant alone; its A and Z come
          from the cascade result (INCLNucleus::CascadeResult), since the
          record has kPdgHadronicBlob for a nucleus missing from GENIE's PDG
          table.

          As in DeExaaS, every particle of MARLEY's decay tree goes in the
          record: intermediate nuclei with kIStIntermediateDeExNuclearRemnant,
          final particles with kIStStableFinalState, each a daughter of the
          nucleus that emitted it, at its position. Two changes from DeExaaS:
          a nucleus that did not decay further is final state even when
          MARLEY leaves it with the intermediate status (the end of a cascade
          in the continuum), and a remnant MARLEY emits nothing from, or that
          is at its ground state, goes to the final state as it is.

          Starting spin (option InitialSpin, December 2026). LevelDensity:
          MARLEY samples J^pi from its level density at E* (the behaviour
          above). INCL: MARLEY starts from INCL++'s spin of the remnant
          (EventInfo jx/jy/jzRem, purely orbital, semiclassical), mapped to
          2J by SpinMapping (INCL: INCL++'s own JRem rounding, as ABLA gets
          it; Quantum: J(J+1) = |L|^2), lowered to a ceiling (SpinCeiling:
          Levels, the largest J with a level of the nucleus at or below E*
          in MARLEY's own description, discrete levels or level density;
          RigidSphere, ABLA's rotational energy <= E*; None), with the
          parity sampled from MARLEY's level density at (E*, J). Needs a
          MARLEY that reads the residue attributes "twoJ" and "parity"
          (S81D/marley ec196fc). SpinRecordFile (optional) writes one text
          line per remnant with INCL++'s spin and what MARLEY was given.

          A MARLEY error makes GENIE generate the event again, as in DeExaaS.
          Remnants MARLEY cannot take (strange ones, a cascade result with
          more than one remnant or without a nucleus) are left as the cascade
          left them, outside the final state, with a warning.

\author   Steven Gardiner <gardiner \at fnal.gov> (MARLEY interface, DeExaaS)
          Steven Doran <doran \at fnal.gov>: port to the INCL++ remnant
          hand-over of GENIE PR #596, December 2026

\created  April 27, 2026

\cpright  Copyright (c) 2003-2026, The GENIE Collaboration
          For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#ifndef _MARLEY_DEEXCITATION_H
#define _MARLEY_DEEXCITATION_H

#include <fstream>
#include <string>

#include <TLorentzVector.h>

#include "Framework/EventGen/EventRecordVisitorI.h"

namespace genie {

class MarleyInterface;

class MarleyDeExcitation : public EventRecordVisitorI {

public :

  MarleyDeExcitation();
  MarleyDeExcitation(string config);
  ~MarleyDeExcitation();

  // Implement the EventRecordVisitorI interface
  void ProcessEventRecord(GHepRecord* event) const;

  // Overload the Algorithm::Configure() methods to load private data
  // members from configuration options
  void Configure(const Registry& config);
  void Configure(string config);

private:

  void LoadConfig(void);

  /// INCL++'s view of the remnant, copied from the cascade result before it
  /// is cleared
  struct RemnantSpin {
    double J_rem = 0.; ///< JRem: |J| rounded by INCL++ (ħ)
    double jx = 0., jy = 0., jz = 0.; ///< spin vector, not rounded (ħ)
    double estar = 0.; ///< EStarRem (MeV)
  };

  /// De-excite the remnant at record entry remnant_index with MARLEY.
  /// Returns false if the remnant was left as the cascade left it.
  bool DeExciteRemnant(GHepRecord* event, int remnant_index, int n_remnants,
    int A, int Z, int S, const RemnantSpin& spin) const;

  /// 2J of INCL++'s spin with the mapping fSpinMapping (2J odd for odd A)
  int MapSpin(const RemnantSpin& spin, int A) const;

  /// Largest 2J <= twoJ, of the same parity class, for which the nucleus has
  /// a level at or below Ex: a discrete level of MARLEY's decay scheme, or at
  /// least one level expected from its level density between the top
  /// discrete level and Ex
  int TwoJCeilingLevels(int pdg, double Ex, int twoJ) const;

  /// Largest 2J of the class of A with E_rot = hbar^2 J^2 / 2I <= Ex, I the
  /// rigid-sphere moment of inertia of ABLA++ (G4Abla.cc, without deformation)
  int TwoJCeilingRigidSphere(int A, double Ex) const;

  /// One line of the per-remnant spin record (if fSpinRecordFile is set)
  void RecordSpin(const GHepRecord* event, const TLorentzVector& p4_rem,
    int A, int Z, int status, double Ex, const RemnantSpin& spin,
    int twoJ_mapped, int twoJ_levels, int twoJ_rigid, int twoJ_given,
    int parity_given) const;

  /// Add a nucleus missing from GENIE's PDG table, with the mass of MARLEY's
  /// mass table; any other particle must be in the table already
  void AddToPdgLibrary(int pdg) const;

  /// Same check as genie::NuclearDeExciter::BaryonNumberConservation
  bool BaryonNumberConservation(GHepRecord* event) const;

  const genie::MarleyInterface* fMARLEY;       ///< owns the marley::Generator

  std::string fInitialSpin;    ///< "LevelDensity" (MARLEY samples J^pi) or "INCL"
  std::string fSpinMapping;    ///< "INCL" (JRem) or "Quantum" (J(J+1) = |L|^2)
  std::string fSpinCeiling;    ///< "Levels", "RigidSphere" or "None"
  std::string fSpinRecordFile; ///< per-remnant text record; empty: none
  mutable std::ofstream fSpinRecord; //! transient: not for ROOT I/O
};

}      // genie namespace
#endif // _MARLEY_DEEXCITATION_H
#endif // __GENIE_MARLEY_ENABLED__
